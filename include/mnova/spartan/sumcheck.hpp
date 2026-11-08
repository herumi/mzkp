#pragma once
/**
	@file
	@brief sum-check protocol (the prover for the outer / inner / batch-evaluation sum-checks of Spartan, and the verifier)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	Each round the prover sends the univariate polynomial s(X) of the current variable in the compressed form (without the linear coefficient,
	which the verifier recovers from s(0) + s(1) = claim), absorbs it with the label "p" and squeezes the challenge with the label "c".
*/
#include <mnova/transcript.hpp>
#include <mnova/spartan/poly.hpp>

namespace mnova {

/*
	an instance of the batched sum-check (all instances have the same size 2^numRounds)
	evalPoints gives, for each claim k of the instance, p_k(0), the cubic coefficient of p_k and p_k(-1) of the round polynomial
	(the cubic coefficient is 0 for claims of degree <= 2).
*/
namespace local {

// three accumulators for the parallel reductions of the sum-check rounds
template<class F>
struct Sum3 {
	F v[3];
	Sum3() { v[0].clear(); v[1].clear(); v[2].clear(); }
	Sum3& operator+=(const Sum3& rhs)
	{
		v[0] += rhs.v[0];
		v[1] += rhs.v[1];
		v[2] += rhs.v[2];
		return *this;
	}
};

} // mnova::local

template<class F>
struct SumcheckInstance {
	virtual ~SumcheckInstance() {}
	virtual size_t numClaims() const = 0;
	virtual void evalPoints(F *p0, F *c3, F *pm1) const = 0;
	virtual void bind(const F& r) = 0;
};

template<class F>
struct SumcheckProof {
	typedef MultilinearPoly<F> MP;
	std::vector<std::vector<F> > polys; // the compressed round polynomials

	size_t numRounds() const { return polys.size(); }
	void save(local::Writer& w) const
	{
		w.writeU64(polys.size());
		for (size_t i = 0; i < polys.size(); i++) w.writeVec(polys[i]);
	}
	void load(local::Reader& r)
	{
		size_t n = r.readLen(1);
		if (!r.ok || n > 64) {
			r.fail();
			return;
		}
		polys.resize(n);
		for (size_t i = 0; i < n; i++) r.readVec(polys[i]);
	}

	/*
		verifier : check the rounds and return the final claim e and the challenges r
		return false if the number of rounds or a degree is wrong
	*/
	bool verify(F& e, std::vector<F>& r, const F& claim, size_t numRounds_, size_t degreeBound, Transcript<F>& T) const
	{
		if (polys.size() != numRounds_) return false;
		e = claim;
		r.resize(numRounds_);
		for (size_t j = 0; j < numRounds_; j++) {
			UniPoly<F> p = UniPoly<F>::decompress(polys[j], e);
			if (p.degree() > degreeBound) return false;
			T.absorb("p", polys[j]);
			T.squeeze("c", r[j]);
			e = p.evaluate(r[j]);
		}
		return true;
	}
	/*
		verifier of the batched sum-check : claim = sum_i coeffs[i] 2^(n - numRounds[i]) claims[i], n = max numRounds[i]
	*/
	bool verifyBatch(F& e, std::vector<F>& r, const std::vector<F>& claims, const std::vector<size_t>& numRounds_, const std::vector<F>& coeffs, size_t degreeBound, Transcript<F>& T) const
	{
		size_t n = 0;
		for (size_t i = 0; i < numRounds_.size(); i++) n = std::max(n, numRounds_[i]);
		F claim;
		claim.clear();
		for (size_t i = 0; i < claims.size(); i++) {
			F t = claims[i] * coeffs[i];
			for (size_t k = numRounds_[i]; k < n; k++) t += t;
			claim += t;
		}
		return verify(e, r, claim, n, degreeBound, T);
	}
private:
	// one round : absorb the polynomial, squeeze the challenge, update the claim
	void round(F& claim, F& rj, const UniPoly<F>& p, Transcript<F>& T)
	{
		std::vector<F> comp;
		p.compress(comp);
		T.absorb("p", comp);
		T.squeeze("c", rj);
		claim = p.evaluate(rj);
		polys.push_back(comp);
	}
public:
	/*
		outer sum-check of Spartan : sum_x eq~(tau, x) (A(x) B(x) - C(x)) = claim (degree 3)
		A, B, C are consumed (bound to r). evals = (A(r), B(r), C(r)).
	*/
	bool proveCubicWithEq(std::vector<F>& r, F evals[3], const F& claim, const std::vector<F>& tau, MP& A, MP& B, MP& C, Transcript<F>& T)
	{
		const size_t n = tau.size();
		if (A.size() != (size_t(1) << n) || B.size() != A.size() || C.size() != A.size()) return false;
		polys.clear();
		std::vector<F> eqZ;
		EqPoly<F>::evals(eqZ, tau);
		MP Eq(eqZ);
		F cur = claim;
		r.resize(n);
		for (size_t j = 0; j < n; j++) {
			const size_t half = A.size() / 2;
			// s(0), s(-1) and the leading coefficient ; s(1) = cur - s(0)
			local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
				F t, dA, dB, dC, dE, am, bm, cm, em;
				for (size_t i = begin; i < end; i++) {
					// at X = 0
					F::mul(t, A.Z[i], B.Z[i]);
					t -= C.Z[i];
					t *= Eq.Z[i];
					s.v[0] += t;
					// differences
					F::sub(dA, A.Z[half + i], A.Z[i]);
					F::sub(dB, B.Z[half + i], B.Z[i]);
					F::sub(dC, C.Z[half + i], C.Z[i]);
					F::sub(dE, Eq.Z[half + i], Eq.Z[i]);
					// at X = -1 : v(-1) = v(0) - d
					F::sub(am, A.Z[i], dA);
					F::sub(bm, B.Z[i], dB);
					F::sub(cm, C.Z[i], dC);
					F::sub(em, Eq.Z[i], dE);
					F::mul(t, am, bm);
					t -= cm;
					t *= em;
					s.v[1] += t;
					// leading coefficient : dE dA dB
					F::mul(t, dE, dA);
					t *= dB;
					s.v[2] += t;
				}
			});
			const F& e0 = acc.v[0];
			const F& em1 = acc.v[1];
			const F& a3 = acc.v[2];
			F e1;
			F::sub(e1, cur, e0);
			UniPoly<F> p = UniPoly<F>::fromEvalsDeg3(e0, e1, a3, em1);
			round(cur, r[j], p, T);
			A.bindTop(r[j]);
			B.bindTop(r[j]);
			C.bindTop(r[j]);
			Eq.bindTop(r[j]);
		}
		evals[0] = A.Z[0];
		evals[1] = B.Z[0];
		evals[2] = C.Z[0];
		return true;
	}
	/*
		inner sum-check : sum_y A(y) B(y) = claim (degree 2). evals = (A(r), B(r))
	*/
	bool proveQuadProd(std::vector<F>& r, F evals[2], const F& claim, MP& A, MP& B, Transcript<F>& T)
	{
		if (A.size() != B.size() || A.size() == 0) return false;
		const size_t n = A.numVars();
		polys.clear();
		F cur = claim;
		r.resize(n);
		for (size_t j = 0; j < n; j++) {
			const size_t half = A.size() / 2;
			local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
				F t, dA, dB;
				for (size_t i = begin; i < end; i++) {
					F::mul(t, A.Z[i], B.Z[i]);
					s.v[0] += t;
					F::sub(dA, A.Z[half + i], A.Z[i]);
					F::sub(dB, B.Z[half + i], B.Z[i]);
					F::mul(t, dA, dB);
					s.v[1] += t;
				}
			});
			const F& e0 = acc.v[0];
			const F& a2 = acc.v[1];
			F e1;
			F::sub(e1, cur, e0);
			UniPoly<F> p = UniPoly<F>::fromEvalsDeg2(e0, e1, a2);
			round(cur, r[j], p, T);
			A.bindTop(r[j]);
			B.bindTop(r[j]);
		}
		evals[0] = A.Z[0];
		evals[1] = B.Z[0];
		return true;
	}
	/*
		batched sum-check over the claims of several instances of the same size : sum_k coeffs[k] claim_k (degree 3, numRounds rounds)
		The order of the claims is the order of the instances and of their claims.
	*/
	bool proveBatched(std::vector<F>& r, size_t numRounds, const std::vector<F>& claims, const std::vector<F>& coeffs, std::vector<SumcheckInstance<F>*>& insts, Transcript<F>& T)
	{
		size_t total = 0;
		for (size_t i = 0; i < insts.size(); i++) total += insts[i]->numClaims();
		if (total != claims.size() || total != coeffs.size()) return false;
		polys.clear();
		F cur;
		cur.clear();
		for (size_t k = 0; k < total; k++) cur += claims[k] * coeffs[k];
		std::vector<F> p0(total), c3(total), pm1(total);
		r.resize(numRounds);
		for (size_t j = 0; j < numRounds; j++) {
			size_t pos = 0;
			for (size_t i = 0; i < insts.size(); i++) {
				insts[i]->evalPoints(&p0[pos], &c3[pos], &pm1[pos]);
				pos += insts[i]->numClaims();
			}
			F e0, a3, em1;
			e0.clear();
			a3.clear();
			em1.clear();
			for (size_t k = 0; k < total; k++) {
				e0 += p0[k] * coeffs[k];
				a3 += c3[k] * coeffs[k];
				em1 += pm1[k] * coeffs[k];
			}
			F e1;
			F::sub(e1, cur, e0);
			UniPoly<F> p = UniPoly<F>::fromEvalsDeg3(e0, e1, a3, em1);
			round(cur, r[j], p, T);
			for (size_t i = 0; i < insts.size(); i++) insts[i]->bind(r[j]);
		}
		return true;
	}
	/*
		batched evaluation sum-check : for instances i with polynomials P_i (n_i variables), points x_i and claimed evaluations e_i,
		prove sum_i coeffs[i] 2^(n - n_i) e_i = sum over the n-cube of sum_i coeffs[i] eq~(x_i, y_low) P_i(y_low) (degree 2), n = max n_i.
		An instance with n_i < n is constant in the first n - n_i rounds and joins the last n_i rounds.
		evals[i] = P_i(r[n - n_i ..]).
	*/
	bool proveBatchEval(std::vector<F>& r, std::vector<F>& evals, const std::vector<F>& claims, std::vector<MP>& P, const std::vector<std::vector<F> >& points, const std::vector<F>& coeffs, Transcript<F>& T)
	{
		const size_t m = P.size();
		if (claims.size() != m || points.size() != m || coeffs.size() != m) return false;
		size_t n = 0;
		std::vector<MP> Eq(m);
		std::vector<size_t> nv(m);
		for (size_t i = 0; i < m; i++) {
			nv[i] = P[i].numVars();
			if (points[i].size() != nv[i]) return false;
			n = std::max(n, nv[i]);
			std::vector<F> ez;
			EqPoly<F>::evals(ez, points[i]);
			Eq[i].Z = ez;
		}
		polys.clear();
		F cur;
		cur.clear();
		for (size_t i = 0; i < m; i++) {
			F t = claims[i] * coeffs[i];
			for (size_t k = nv[i]; k < n; k++) t += t;
			cur += t;
		}
		r.resize(n);
		for (size_t j = 0; j < n; j++) {
			F e0, a2, t, dA, dB;
			e0.clear();
			a2.clear();
			for (size_t i = 0; i < m; i++) {
				const size_t remain = n - j; // variables not yet bound
				if (remain > nv[i]) {
					// inactive : constant 2^(remain - 1 - nv[i]) e_i
					t = claims[i] * coeffs[i];
					for (size_t k = nv[i] + 1; k < remain; k++) t += t;
					e0 += t;
					// s(1) gets the same constant : handled by e1 = cur - e0, and a2 += 0
				} else {
					const size_t half = P[i].size() / 2;
					const F *pz = P[i].Z.data();
					const F *ez = Eq[i].Z.data();
					local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
						F t2, dA2, dB2;
						for (size_t k = begin; k < end; k++) {
							F::mul(t2, pz[k], ez[k]);
							s.v[0] += t2;
							F::sub(dA2, pz[half + k], pz[k]);
							F::sub(dB2, ez[half + k], ez[k]);
							F::mul(t2, dA2, dB2);
							s.v[1] += t2;
						}
					});
					F s0 = acc.v[0], sa = acc.v[1];
					s0 *= coeffs[i];
					sa *= coeffs[i];
					e0 += s0;
					a2 += sa;
				}
			}
			F e1;
			F::sub(e1, cur, e0);
			UniPoly<F> p = UniPoly<F>::fromEvalsDeg2(e0, e1, a2);
			round(cur, r[j], p, T);
			for (size_t i = 0; i < m; i++) {
				if (n - j <= nv[i]) {
					P[i].bindTop(r[j]);
					Eq[i].bindTop(r[j]);
				}
			}
		}
		evals.resize(m);
		for (size_t i = 0; i < m; i++) evals[i] = P[i].Z[0];
		return true;
	}
};

} // mnova
