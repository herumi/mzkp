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
#include <mzkp/transcript.hpp>
#include <mzkp/spartan/poly.hpp>

namespace mzkp {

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

/*
	the minimum chunk of the parallel loops of the rounds
	An element costs 50 to 150 nsec (several multiplications), so this is smaller than PAR_MIN_CHUNK:
	the rounds of half < 4096 * numThreads get more chunks (128k constraints, 64 threads: the three sum-checks of Spartan 25 -> 10 msec with the one-pass binding).
*/
static const size_t SC_MIN_CHUNK = 256;

/*
	bind the top variable of a table z of size 4 h to r, only for the entries i and h + i (i < h):
	z[k] <- z[k] + r (z[2 h + k] - z[k]) for k = i, h + i
	The loop of a round calls this for all i < h and then reads z[i] and z[h + i] of the bound table (size 2 h),
	so that the binding of the previous round and the sums of the current round are done by one pass.
*/
template<class F>
inline void bindPair(F *z, size_t i, size_t h, const F& r)
{
	F t;
	F::sub(t, z[2 * h + i], z[i]);
	t *= r;
	z[i] += t;
	F::sub(t, z[3 * h + i], z[h + i]);
	t *= r;
	z[h + i] += t;
}

} // mzkp::local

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
		verifier: check the rounds and return the final claim e and the challenges r
		return false if the number of rounds or a degree is wrong
		A round polynomial must not be empty: decompress recovers the linear coefficient from p(0) + p(1) = e,
		but it returns the zero polynomial for the empty one, which would replace the claim by 0 without this check.
	*/
	bool verify(F& e, std::vector<F>& r, const F& claim, size_t numRounds_, size_t degreeBound, Transcript<F>& T) const
	{
		if (polys.size() != numRounds_) return false;
		e = claim;
		r.resize(numRounds_);
		for (size_t j = 0; j < numRounds_; j++) {
			// the degree is the size of the compressed polynomial (checked before decompress, which costs the size)
			if (polys[j].empty() || polys[j].size() > degreeBound) return false;
			UniPoly<F> p = UniPoly<F>::decompress(polys[j], e);
			T.absorb("p", polys[j]);
			T.squeeze("c", r[j]);
			e = p.evaluate(r[j]);
		}
		return true;
	}
	/*
		verifier of the batched sum-check: claim = sum_i coeffs[i] 2^(n - numRounds[i]) claims[i], n = max numRounds[i]
		return false if the sizes of claims, numRounds_ and coeffs are not the same
	*/
	bool verifyBatch(F& e, std::vector<F>& r, const std::vector<F>& claims, const std::vector<size_t>& numRounds_, const std::vector<F>& coeffs, size_t degreeBound, Transcript<F>& T) const
	{
		if (claims.size() != numRounds_.size() || claims.size() != coeffs.size()) return false;
		size_t n = 0;
		for (size_t i = 0; i < numRounds_.size(); i++) n = (std::max)(n, numRounds_[i]);
		// check the number of rounds before the doublings below (they cost n - numRounds_[i])
		if (polys.size() != n) return false;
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
	// one round: absorb the polynomial, squeeze the challenge, update the claim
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
		a layer of the fractional sum-check (the GKR of LogUp, spartan/logup.hpp):
		sum_x eq~(tau, x) (p0(x) q1(x) + p1(x) q0(x) + lambda q0(x) q1(x)) = claim (degree 3)
		p = (p0 | p1) and q = (q0 | q1) are tables of size 2^(n + 1) for n = tau.size() >= 1, and they are consumed.
		evals = (p0(r), p1(r), q0(r), q1(r)).
	*/
	bool proveFracLayer(std::vector<F>& r, F evals[4], const F& claim, const std::vector<F>& tau, const F& lambda, F *p, F *q, Transcript<F>& T)
	{
		const size_t n = tau.size();
		if (n == 0) return false;
		const size_t N = size_t(1) << n;
		polys.clear();
		std::vector<F> eqZ;
		local::PoolGuard<F> gEq(eqZ);
		EqPoly<F>::evals(eqZ, tau);
		F *p0 = p;
		F *p1 = p + N;
		F *q0 = q;
		F *q1 = q + N;
		F *ez = eqZ.data();
		F cur = claim;
		r.resize(n);
		// the tables are bound to r[j - 1] by the loop of the round j as proveCubicWithEq
		for (size_t j = 0; j < n; j++) {
			const size_t half = size_t(1) << (n - 1 - j);
			const bool bind = j > 0;
			const F *rPrev = bind ? &r[j - 1] : 0;
			local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
				F t, u, dP0, dP1, dQ0, dQ1, dE, a0, a1, b0, b1, em;
				for (size_t i = begin; i < end; i++) {
					if (bind) {
						local::bindPair(p0, i, half, *rPrev);
						local::bindPair(p1, i, half, *rPrev);
						local::bindPair(q0, i, half, *rPrev);
						local::bindPair(q1, i, half, *rPrev);
						local::bindPair(ez, i, half, *rPrev);
					}
					// g = p0 q1 + q0 (p1 + lambda q1) at X = 0
					F::mul(t, lambda, q1[i]);
					t += p1[i];
					t *= q0[i];
					F::mul(u, p0[i], q1[i]);
					t += u;
					t *= ez[i];
					s.v[0] += t;
					F::sub(dP0, p0[half + i], p0[i]);
					F::sub(dP1, p1[half + i], p1[i]);
					F::sub(dQ0, q0[half + i], q0[i]);
					F::sub(dQ1, q1[half + i], q1[i]);
					F::sub(dE, ez[half + i], ez[i]);
					// at X = -1: v(-1) = v(0) - d
					F::sub(a0, p0[i], dP0);
					F::sub(a1, p1[i], dP1);
					F::sub(b0, q0[i], dQ0);
					F::sub(b1, q1[i], dQ1);
					F::sub(em, ez[i], dE);
					F::mul(t, lambda, b1);
					t += a1;
					t *= b0;
					F::mul(u, a0, b1);
					t += u;
					t *= em;
					s.v[1] += t;
					// the leading coefficient
					F::mul(t, lambda, dQ1);
					t += dP1;
					t *= dQ0;
					F::mul(u, dP0, dQ1);
					t += u;
					t *= dE;
					s.v[2] += t;
				}
			});
			F e1;
			F::sub(e1, cur, acc.v[0]);
			UniPoly<F> up = UniPoly<F>::fromEvalsDeg3(acc.v[0], e1, acc.v[2], acc.v[1]);
			round(cur, r[j], up, T);
		}
		// the last binding: the tables of size 2
		F *tbl[4] = { p0, p1, q0, q1 };
		for (size_t k = 0; k < 4; k++) {
			F t;
			F::sub(t, tbl[k][1], tbl[k][0]);
			t *= r[n - 1];
			F::add(evals[k], tbl[k][0], t);
		}
		return true;
	}
	/*
		outer sum-check of Spartan: sum_x eq~(tau, x) (A(x) B(x) - C(x)) = claim (degree 3)
		A, B, C are consumed (bound to r). evals = (A(r), B(r), C(r)).
		zeroOnCube: the caller guarantees A(x) B(x) = C(x) for all x of the cube (a satisfied R1CS, then claim = 0).
		The sum of the first round at X = 0 is 0 then and it is not computed. The proof is the same with or without it for such tables.

		The table of eq~(tau, x) of size 2^n is not made (the split eq of Dao-Thaler / Bagad-Domb-Thaler, ePrint 2024/1210, 2025/1117):
		in the round j the round polynomial is
		  s(X) = scale l(X) t(X), scale = prod_{k<j} eq~(tau_k, r_k), l(X) = eq~(tau_j, X),
		  t(X) = sum_{x1, x2} e1[x1] e2[x2] (A B - C)(X, x1, x2),
		where e1 and e2 are the tables of eq~ of the remaining variables split into the top part and the low part (about sqrt(2^n) each).
		t is of degree 2, so only t(0) and its leading coefficient are summed, and t(1) is recovered from s(0) + s(1) = claim.
		An element of the inner loop costs one multiplication by e2 per sum, and e1 is multiplied once per x1.
	*/
	bool proveCubicWithEq(std::vector<F>& r, F evals[3], const F& claim, const std::vector<F>& tau, MP& A, MP& B, MP& C, Transcript<F>& T, bool zeroOnCube = false)
	{
		const size_t n = tau.size();
		if (A.size() != (size_t(1) << n) || B.size() != A.size() || C.size() != A.size()) return false;
		polys.clear();
		r.resize(n);
		if (n == 0) {
			evals[0] = A.Z[0];
			evals[1] = B.Z[0];
			evals[2] = C.Z[0];
			return true;
		}
		/*
			e1 = eq~(tau[j + 1..n1), .) and e2 = eq~(tau[n1..n), .) in the round j < n1;
			after e1 becomes one element, e2 = eq~(tau[j + 1..n), .).
			The table of tau[k + 1..) is the sum of the two halves of the table of tau[k..) (the bits are MSB first).
		*/
		const size_t n1 = n / 2 > 0 ? n / 2 : 1;
		std::vector<F> e1, e2;
		local::PoolGuard<F> g1(e1), g2(e2);
		EqPoly<F>::evals(e1, tau.data() + 1, n1 - 1);
		EqPoly<F>::evals(e2, tau.data() + n1, n - n1);
		F cur = claim;
		F scale = 1;
		/*
			The tables are bound to r[j - 1] by the loop of the round j (see local::bindPair), not at the end of the round j - 1:
			one parallel loop for a round instead of four.
		*/
		for (size_t j = 0; j < n; j++) {
			const size_t half = size_t(1) << (n - 1 - j);
			const bool bind = j > 0;
			const bool skip0 = zeroOnCube && j == 0;
			const F *rPrev = bind ? &r[j - 1] : 0;
			F *az = A.Z.data();
			F *bz = B.Z.data();
			F *cz = C.Z.data();
			const F *p1 = e1.data();
			const F *p2 = e2.data();
			const size_t L2 = e2.size();
			assert(e1.size() * L2 == half);
			// v[0] = t(0), v[1] = the leading coefficient of t
			local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
				F t, dA, dB, u0, u2;
				size_t i = begin;
				while (i < end) {
					const size_t x1 = i / L2;
					const size_t segEnd = (std::min)(end, (x1 + 1) * L2);
					const F *q = p2 + i - x1 * L2; // q[k] = e2[x2] for the k-th element of the segment
					const size_t i0 = i;
					u0.clear();
					u2.clear();
					for (; i < segEnd; i++) {
						if (bind) {
							local::bindPair(az, i, half, *rPrev);
							local::bindPair(bz, i, half, *rPrev);
							local::bindPair(cz, i, half, *rPrev);
						}
						if (!skip0) {
							F::mul(t, az[i], bz[i]);
							t -= cz[i];
							t *= q[i - i0];
							u0 += t;
						}
						F::sub(dA, az[half + i], az[i]);
						F::sub(dB, bz[half + i], bz[i]);
						F::mul(t, dA, dB);
						t *= q[i - i0];
						u2 += t;
					}
					if (!skip0) {
						u0 *= p1[x1];
						s.v[0] += u0;
					}
					u2 *= p1[x1];
					s.v[1] += u2;
				}
			});
			if (bind) {
				A.Z.resize(2 * half);
				B.Z.resize(2 * half);
				C.Z.resize(2 * half);
			}
			const F& t0 = acc.v[0];
			const F& tInf = acc.v[1];
			// l(X) = l0 + m X
			F l0, m, s0, d, t1;
			l0 = 1;
			l0 -= tau[j];
			F::sub(m, tau[j], l0);
			F::mul(s0, scale, l0);
			s0 *= t0;
			F::mul(d, scale, tau[j]); // s(1) = d t(1)
			if (!d.isZero()) {
				F::sub(t1, cur, s0);
				t1 /= d;
			} else {
				// s(1) does not give t(1) (the probability is negligible for the random tau and r): sum it
				t1.clear();
				for (size_t i = 0; i < half; i++) {
					F t;
					F::mul(t, az[half + i], bz[half + i]);
					t -= cz[half + i];
					t *= p2[i % L2];
					t *= p1[i / L2];
					t1 += t;
				}
			}
			// t(X) = t0 + b X + tInf X^2, s = scale (l0 + m X) t(X)
			F b;
			F::sub(b, t1, t0);
			b -= tInf;
			UniPoly<F> p;
			p.c.resize(4);
			p.c[0] = s0;
			p.c[1] = (l0 * b + m * t0) * scale;
			p.c[2] = (l0 * tInf + m * b) * scale;
			p.c[3] = m * tInf * scale;
			round(cur, r[j], p, T);
			// scale *= l(r_j)
			F::mul(d, m, r[j]);
			d += l0;
			scale *= d;
			std::vector<F>& e = e1.size() > 1 ? e1 : e2;
			const size_t h = e.size() / 2;
			for (size_t i = 0; i < h; i++) e[i] += e[h + i];
			if (h > 0) e.resize(h);
		}
		A.bindTop(r[n - 1]);
		B.bindTop(r[n - 1]);
		C.bindTop(r[n - 1]);
		evals[0] = A.Z[0];
		evals[1] = B.Z[0];
		evals[2] = C.Z[0];
		return true;
	}
	/*
		inner sum-check: sum_y A(y) B(y) = claim (degree 2). evals = (A(r), B(r))
		loLen, hiLen (optional): the caller guarantees that both tables are zero outside of the two prefixes,
		A.Z[i] = B.Z[i] = 0 for loLen <= i < h and for h + hiLen <= i < 2 h, where h is the half of the size.
		(z = (W, u, X) of Spartan: loLen = the number of the variables before the padding, hiLen = 1 + numIO.)
		The zeros are not read: the loops run over the nonzero prefix, a pair with the zero upper element needs one multiplication
		for the two sums (the product of the differences is the product of the lower elements) and one for the binding.
		The proof is the same as that without the lengths.
	*/
	bool proveQuadProd(std::vector<F>& r, F evals[2], const F& claim, MP& A, MP& B, Transcript<F>& T, size_t loLen = size_t(-1), size_t hiLen = size_t(-1))
	{
		if (A.size() != B.size() || A.size() == 0) return false;
		const size_t n = A.numVars();
		polys.clear();
		F cur = claim;
		r.resize(n);
		if (A.size() != (size_t(1) << n)) return false;
		// the nonzero prefixes of the lower / upper half of the current tables (LO, HI) and of the tables before the last binding (pLO, pHI)
		size_t LO = (std::min)(loLen, A.size() / 2);
		size_t HI = (std::min)(hiLen, A.size() / 2);
		size_t pLO = 0, pHI = 0;
#ifndef NDEBUG
		for (size_t i = 0; i < A.size() / 2; i++) {
			if (i >= LO) assert(A.Z[i].isZero() && B.Z[i].isZero());
			if (i >= HI) assert(A.Z[A.size() / 2 + i].isZero() && B.Z[A.size() / 2 + i].isZero());
		}
#endif
		// the tables are bound to r[j - 1] by the loop of the round j as proveCubicWithEq
		for (size_t j = 0; j < n; j++) {
			const size_t half = size_t(1) << (n - 1 - j);
			const bool bind = j > 0;
			const F *rPrev = bind ? &r[j - 1] : 0;
			F omr; // 1 - r[j - 1]
			if (bind) {
				// the bound table has max(pLO, pHI) nonzeros
				pLO = LO;
				pHI = HI;
				const size_t len = (std::max)(pLO, pHI);
				LO = (std::min)(len, half);
				HI = len > half ? len - half : 0;
				omr = 1;
				omr -= *rPrev;
			}
			F *az = A.Z.data();
			F *bz = B.Z.data();
			/*
				bind the element e of the new table (size 2 half): z[e] <- z[e] + r (z[2 half + e] - z[e])
				z[2 half + e] = 0 if e >= pHI and z[e] = 0 if e >= pLO
			*/
			auto bindOne = [&](F *z, size_t e) {
				F t;
				if (e < pHI) {
					if (e < pLO) {
						F::sub(t, z[2 * half + e], z[e]);
						t *= *rPrev;
						z[e] += t;
					} else {
						F::mul(z[e], z[2 * half + e], *rPrev);
					}
				} else if (e < pLO) {
					z[e] *= omr;
				}
			};
			local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), (std::max)(LO, HI), local::SC_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
				F t, dA, dB;
				for (size_t i = begin; i < end; i++) {
					if (bind) {
						bindOne(az, i);
						bindOne(bz, i);
						if (i < HI) {
							bindOne(az, half + i);
							bindOne(bz, half + i);
						}
					}
					if (i < HI) {
						if (i < LO) {
							F::mul(t, az[i], bz[i]);
							s.v[0] += t;
							F::sub(dA, az[half + i], az[i]);
							F::sub(dB, bz[half + i], bz[i]);
							F::mul(t, dA, dB);
							s.v[1] += t;
						} else {
							// the lower elements are zero
							F::mul(t, az[half + i], bz[half + i]);
							s.v[1] += t;
						}
					} else {
						// the upper elements are zero: (-a)(-b) = a b
						F::mul(t, az[i], bz[i]);
						s.v[0] += t;
						s.v[1] += t;
					}
				}
			});
			const F& e0 = acc.v[0];
			const F& a2 = acc.v[1];
			F e1;
			F::sub(e1, cur, e0);
			UniPoly<F> p = UniPoly<F>::fromEvalsDeg2(e0, e1, a2);
			if (bind) {
				A.Z.resize(2 * half);
				B.Z.resize(2 * half);
			}
			round(cur, r[j], p, T);
		}
		if (n > 0) {
			A.bindTop(r[n - 1]);
			B.bindTop(r[n - 1]);
		}
		evals[0] = A.Z[0];
		evals[1] = B.Z[0];
		return true;
	}
	/*
		sum_i sum_x A_i(x) B_i(x) = sum_i claims[i] (degree 2) for the pairs of the different sizes, n = max n_i rounds.
		A pair with n_i < n is extended to n variables by the top variables y: A_i(y, x) = A_i(x) and B_i(y, x) = B_i(x) if y = 0, 0 otherwise,
		so B_i is the table padded by zeros. claims[i] = sum_x A_i(x) B_i(x).
		evA[i] = A_i(the last n_i elements of r), evB[i] = the padded B_i at r = prod_{k < n - n_i} (1 - r[k]) B_i(the last n_i elements of r).
		The verifier checks e = sum_i evA[i] evB[i] for e of verify with degreeBound = 2. A and B are consumed.
	*/
	bool proveQuadProdPadded(std::vector<F>& r, std::vector<F>& evA, std::vector<F>& evB, const std::vector<F>& claims, std::vector<MP>& A, std::vector<MP>& B, Transcript<F>& T)
	{
		const size_t m = A.size();
		if (m == 0 || B.size() != m || claims.size() != m) return false;
		size_t n = 0;
		std::vector<size_t> nv(m);
		for (size_t i = 0; i < m; i++) {
			nv[i] = A[i].numVars();
			if (A[i].size() != (size_t(1) << nv[i]) || B[i].size() != A[i].size()) return false;
			n = (std::max)(n, nv[i]);
		}
		polys.clear();
		F cur;
		cur.clear();
		for (size_t i = 0; i < m; i++) cur += claims[i];
		std::vector<F> wt(m); // prod_k (1 - r[k]) for the rounds before the pair joins
		for (size_t i = 0; i < m; i++) wt[i] = 1;
		r.resize(n);
		for (size_t j = 0; j < n; j++) {
			const size_t remain = n - j; // variables not yet bound
			F e0, a2;
			e0.clear();
			a2.clear();
			for (size_t i = 0; i < m; i++) {
				if (remain > nv[i]) {
					// not joined: (1 - X) wt claims[i]
					e0 += wt[i] * claims[i];
					continue;
				}
				// after the pair joined, its tables are bound to r[j - 1] by this loop as proveCubicWithEq
				const size_t half = size_t(1) << (remain - 1);
				const bool bind = remain < nv[i];
				const F *rPrev = bind ? &r[j - 1] : 0;
				F *az = A[i].Z.data();
				F *bz = B[i].Z.data();
				local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
					F t, dA, dB;
					for (size_t k = begin; k < end; k++) {
						if (bind) {
							local::bindPair(az, k, half, *rPrev);
							local::bindPair(bz, k, half, *rPrev);
						}
						F::mul(t, az[k], bz[k]);
						s.v[0] += t;
						F::sub(dA, az[half + k], az[k]);
						F::sub(dB, bz[half + k], bz[k]);
						F::mul(t, dA, dB);
						s.v[1] += t;
					}
				});
				if (bind) {
					A[i].Z.resize(2 * half);
					B[i].Z.resize(2 * half);
				}
				e0 += acc.v[0] * wt[i];
				a2 += acc.v[1] * wt[i];
			}
			F e1;
			F::sub(e1, cur, e0);
			UniPoly<F> p = UniPoly<F>::fromEvalsDeg2(e0, e1, a2);
			round(cur, r[j], p, T);
			for (size_t i = 0; i < m; i++) {
				if (remain > nv[i]) wt[i] *= F(1) - r[j];
			}
		}
		evA.resize(m);
		evB.resize(m);
		for (size_t i = 0; i < m; i++) {
			if (nv[i] > 0) {
				A[i].bindTop(r[n - 1]);
				B[i].bindTop(r[n - 1]);
			}
			evA[i] = A[i].Z[0];
			evB[i] = B[i].Z[0] * wt[i];
		}
		return true;
	}
	/*
		sum_x eq~(tau, x) prod_k D[k](x) = claim (degree D.size() + 1, D.size() <= MaxProd)
		D[k] are tables of size 2^tau.size() and they are consumed. evals[k] = D[k](r).
		The verifier checks e = eq~(tau, r) prod_k evals[k] for e of verify with degreeBound = D.size() + 1.
	*/
	static constexpr size_t MaxProd = 6;
	bool proveProdWithEq(std::vector<F>& r, std::vector<F>& evals, const F& claim, const std::vector<F>& tau, std::vector<std::vector<F> >& D, Transcript<F>& T)
	{
		const size_t n = tau.size();
		const size_t K = D.size();
		if (n == 0 || K == 0 || K > MaxProd) return false;
		for (size_t k = 0; k < K; k++) {
			if (D[k].size() != (size_t(1) << n)) return false;
		}
		polys.clear();
		std::vector<F> eqZ;
		local::PoolGuard<F> gEq(eqZ);
		EqPoly<F>::evals(eqZ, tau);
		// the tables: eq and D[k]
		F *tbl[MaxProd + 1];
		tbl[0] = eqZ.data();
		for (size_t k = 0; k < K; k++) tbl[k + 1] = D[k].data();
		const size_t np = K + 2; // the round polynomial at 0, 1, ..., K + 1
		struct Acc {
			F v[MaxProd + 2];
			Acc() { for (size_t i = 0; i < MaxProd + 2; i++) v[i].clear(); }
			Acc& operator+=(const Acc& rhs)
			{
				for (size_t i = 0; i < MaxProd + 2; i++) v[i] += rhs.v[i];
				return *this;
			}
		};
		F cur = claim;
		r.resize(n);
		for (size_t j = 0; j < n; j++) {
			const size_t half = size_t(1) << (n - 1 - j);
			Acc acc = parallelSum<Acc>(Acc(), half, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, Acc& s) {
				F v[MaxProd + 1], d[MaxProd + 1], p;
				for (size_t i = begin; i < end; i++) {
					for (size_t k = 0; k <= K; k++) {
						v[k] = tbl[k][i];
						F::sub(d[k], tbl[k][half + i], v[k]);
					}
					for (size_t t = 0; t < np; t++) {
						p = v[0];
						for (size_t k = 1; k <= K; k++) p *= v[k];
						s.v[t] += p;
						for (size_t k = 0; k <= K; k++) v[k] += d[k];
					}
				}
			});
			UniPoly<F> up = UniPoly<F>::fromEvals(acc.v, np);
			round(cur, r[j], up, T);
			const F& rj = r[j];
			parallelFor(half, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = begin; i < end; i++) {
					for (size_t k = 0; k <= K; k++) {
						F::sub(t, tbl[k][half + i], tbl[k][i]);
						t *= rj;
						tbl[k][i] += t;
					}
				}
			});
		}
		evals.resize(K);
		for (size_t k = 0; k < K; k++) evals[k] = D[k][0];
		return true;
	}
	/*
		batched sum-check over the claims of several instances of the same size: sum_k coeffs[k] claim_k (degree 3, numRounds rounds)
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
		batched evaluation sum-check: for instances i with polynomials P_i (n_i variables), points x_i and claimed evaluations e_i,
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
			if (points[i].size() != nv[i] || P[i].size() != (size_t(1) << nv[i])) return false;
			n = (std::max)(n, nv[i]);
			EqPoly<F>::evals(Eq[i].Z, points[i]);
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
					// inactive: constant 2^(remain - 1 - nv[i]) e_i
					t = claims[i] * coeffs[i];
					for (size_t k = nv[i] + 1; k < remain; k++) t += t;
					e0 += t;
					// s(1) gets the same constant: handled by e1 = cur - e0, and a2 += 0
				} else {
					// the instance joined at the round n - nv[i]; after that its tables are bound to r[j - 1] by this loop as proveCubicWithEq
					const size_t half = size_t(1) << (remain - 1);
					const bool bind = remain < nv[i];
					const F *rPrev = bind ? &r[j - 1] : 0;
					F *pz = P[i].Z.data();
					F *ez = Eq[i].Z.data();
					local::Sum3<F> acc = parallelSum<local::Sum3<F> >(local::Sum3<F>(), half, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, local::Sum3<F>& s) {
						F t2, dA2, dB2;
						for (size_t k = begin; k < end; k++) {
							if (bind) {
								local::bindPair(pz, k, half, *rPrev);
								local::bindPair(ez, k, half, *rPrev);
							}
							F::mul(t2, pz[k], ez[k]);
							s.v[0] += t2;
							F::sub(dA2, pz[half + k], pz[k]);
							F::sub(dB2, ez[half + k], ez[k]);
							F::mul(t2, dA2, dB2);
							s.v[1] += t2;
						}
					});
					if (bind) {
						P[i].Z.resize(2 * half);
						Eq[i].Z.resize(2 * half);
					}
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
		}
		for (size_t i = 0; i < m; i++) {
			if (nv[i] > 0) P[i].bindTop(r[n - 1]);
		}
		evals.resize(m);
		for (size_t i = 0; i < m; i++) evals[i] = P[i].Z[0];
		return true;
	}
};

} // mzkp
