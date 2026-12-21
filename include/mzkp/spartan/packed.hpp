#pragma once
/**
	@file
	@brief several multilinear polynomials packed into one, and the reduction of their claims to one claim
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The slot i is a table of 2^vars[i] elements at offset[i] of the packed table, where offset[i] is a multiple of 2^vars[i].
	Then slot_i~(r) = packed~(the bits of offset[i] >> vars[i], r), so a claim of a slot is a claim of the packed polynomial
	(the first variable is the most significant bit of the index, spartan/poly.hpp).
	The claims packed~(p_i) = v_i for several points are reduced to one claim by the sum-check of degree 2 for
	  sum_x (sum_i c^i eq~(p_i, x)) packed(x) = sum_i c^i v_i,
	where eq~(p_i, x) is zero out of the slot, so the table of the first factor costs the size of the slots.
	One commitment and one opening are enough for all the slots.
*/
#include <mzkp/spartan/sumcheck.hpp>
#include <mzkp/spartan/ipa.hpp>
#include <algorithm>
#include <numeric>

namespace mzkp {

struct PackedLayout {
	std::vector<size_t> vars;
	std::vector<size_t> offset;
	size_t numVars;
	PackedLayout() : numVars(0) {}
	// return the index of the slot of 2^k elements
	size_t add(size_t k)
	{
		vars.push_back(k);
		return vars.size() - 1;
	}
	// place the slots in the descending order of the sizes, so that the offsets are aligned
	bool finalize()
	{
		const size_t n = vars.size();
		if (n == 0) return false;
		std::vector<size_t> idx(n);
		std::iota(idx.begin(), idx.end(), size_t(0));
		std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return vars[a] > vars[b]; });
		offset.resize(n);
		size_t pos = 0;
		for (size_t i = 0; i < n; i++) {
			const size_t k = vars[idx[i]];
			if (k >= 48) return false;
			offset[idx[i]] = pos;
			pos += size_t(1) << k;
		}
		numVars = (std::max<size_t>)(1, log2ceil(pos));
		return true;
	}
	size_t size() const { return size_t(1) << numVars; }
	// the slot is a block of 2^vars[slot] elements in the table: aligned and not beyond the end
	bool isValidSlot(size_t slot) const
	{
		if (offset.size() != vars.size() || slot >= vars.size()) return false;
		if (numVars >= sizeof(size_t) * 8) return false;
		const size_t k = vars[slot];
		if (k > numVars) return false;
		const size_t n = size_t(1) << k;
		return (offset[slot] & (n - 1)) == 0 && offset[slot] <= size() - n;
	}
	/*
		the weight of the slot at rho (numVars elements): eq~(the bits of offset >> vars, the first numVars - vars elements of rho).
		packed~(rho) = sum_slot prefixWeight(slot, rho) slot~(the last vars[slot] elements of rho)
	*/
	template<class F>
	F prefixWeight(size_t slot, const std::vector<F>& rho) const
	{
		assert(rho.size() == numVars);
		const size_t hi = numVars - vars[slot];
		const size_t prefix = offset[slot] >> vars[slot];
		F t = 1;
		for (size_t j = 0; j < hi; j++) {
			if ((prefix >> (hi - 1 - j)) & 1) {
				t *= rho[j];
			} else {
				t *= F(1) - rho[j];
			}
		}
		return t;
	}
	// copy v (at most 2^vars[slot] elements) to the slot of the table which was cleared
	template<class F>
	void set(std::vector<F>& table, size_t slot, const F *v, size_t n) const
	{
		assert(table.size() == size() && n <= (size_t(1) << vars[slot]));
		F *p = &table[offset[slot]];
		for (size_t i = 0; i < n; i++) p[i] = v[i];
	}
};

template<class F>
struct PackedClaim {
	size_t slot;
	std::vector<F> point;
	F value;
	PackedClaim() : slot(0) {}
	PackedClaim(size_t slot, const std::vector<F>& point, const F& value) : slot(slot), point(point), value(value) {}
};

/*
	The reductions of this file (PackedOpenProof, PackedOpenMulti) take the batching challenge without absorbing the claims.
	The caller must fix the following by the transcript before prove / verify:
	- the commitment of each packed polynomial and the layout,
	- the slot, the point and the value of each claim, and the order of the claims.
	The values are not enough: if a prover can choose the points after the challenge c, then false claims cancel each other,
	e.g. P(t) = t with the claims P(-c) = 0 and P(1) = 0 gives P(-c) + c P(1) = 0.
	It is enough that they are derived from the data which are already in the transcript (the challenges, the parameters of the verifier).
*/

/*
	the reduction of the claims of the slots to packed~(rho) = eval, which the caller checks by the commitment.
	The claims must be fixed by the transcript before prove / verify (see above).
*/
template<class F>
struct PackedOpenProof {
	typedef std::vector<PackedClaim<F> > Claims;
	SumcheckProof<F> sc;
	F eval;

	void save(local::Writer& w) const
	{
		sc.save(w);
		w.writeElem(eval);
	}
	void load(local::Reader& r)
	{
		sc.load(r);
		r.readElem(eval);
	}
private:
	static bool isValidClaims(const PackedLayout& lay, const Claims& claims)
	{
		if (claims.empty()) return false;
		for (size_t i = 0; i < claims.size(); i++) {
			if (!lay.isValidSlot(claims[i].slot) || claims[i].point.size() != lay.vars[claims[i].slot]) return false;
		}
		return true;
	}
	// c and total = sum_i c^i v_i
	static void start(F& c, F& total, const Claims& claims, Transcript<F>& T)
	{
		T.squeeze("pc", c);
		total.clear();
		for (size_t i = claims.size(); i > 0; i--) {
			total *= c;
			total += claims[i - 1].value;
		}
	}
public:
	// poly: the packed table (2^numVars elements)
	bool prove(std::vector<F>& rho, const PackedLayout& lay, const Claims& claims, const std::vector<F>& poly, Transcript<F>& T)
	{
		if (!isValidClaims(lay, claims) || poly.size() != lay.size()) return false;
		F c, total;
		start(c, total, claims, T);
		std::vector<F> a;
		local::poolTake(a, lay.size());
		{
			F *pa = a.data();
			parallelFor(a.size(), local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) pa[i].clear();
			});
			std::vector<F> e;
			local::PoolGuard<F> ge(e);
			F pw = 1;
			for (size_t i = 0; i < claims.size(); i++) {
				EqPoly<F>::evals(e, claims[i].point);
				F *dst = pa + lay.offset[claims[i].slot];
				const F *pe = e.data();
				parallelFor(e.size(), local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
					F t;
					for (size_t x = begin; x < end; x++) {
						F::mul(t, pe[x], pw);
						dst[x] += t;
					}
				});
				pw *= c;
			}
		}
		MultilinearPoly<F> A(std::move(a)), B(poly);
		F ev[2];
		if (!sc.proveQuadProd(rho, ev, total, A, B, T)) return false;
		eval = ev[1];
		T.absorb("pe", eval);
		return true;
	}
	bool verify(std::vector<F>& rho, const PackedLayout& lay, const Claims& claims, Transcript<F>& T) const
	{
		if (!isValidClaims(lay, claims)) return false;
		F c, total;
		start(c, total, claims, T);
		F e;
		if (!sc.verify(e, rho, total, lay.numVars, 2, T)) return false;
		// sum_i c^i eq~(p_i, rho)
		F s, pw = 1;
		s.clear();
		for (size_t i = 0; i < claims.size(); i++) {
			const size_t k = lay.vars[claims[i].slot];
			const size_t hi = lay.numVars - k;
			F t;
			EqPoly<F>::evaluate(t, claims[i].point.data(), rho.data() + hi, k);
			t *= lay.prefixWeight(claims[i].slot, rho);
			s += t * pw;
			pw *= c;
		}
		if (e != s * eval) return false;
		T.absorb("pe", eval);
		return true;
	}
};

/*
	the reduction of the claims of the slots of several packed polynomials to their evaluations at one point rho,
	so that one opening of a random linear combination is enough (PackedOpening).
	The polynomial i has lay[i]->numVars variables, and rho has n = max of them elements.
	evals[i] is the evaluation at rho of the table of the polynomial i padded by zeros to 2^n elements,
	whose commitment is the same as that of the polynomial.
	The claims must be fixed by the transcript before prove / verify (see the comment before PackedOpenProof).
*/
template<class F>
struct PackedOpenMulti {
	typedef std::vector<PackedClaim<F> > Claims;
	SumcheckProof<F> sc;
	std::vector<F> evals;

	void save(local::Writer& w) const
	{
		sc.save(w);
		w.writeVec(evals);
	}
	void load(local::Reader& r)
	{
		sc.load(r);
		r.readVec(evals);
	}
private:
	static bool isValidClaims(const PackedLayout& lay, const Claims& claims)
	{
		if (claims.empty()) return false;
		for (size_t i = 0; i < claims.size(); i++) {
			if (!lay.isValidSlot(claims[i].slot) || claims[i].point.size() != lay.vars[claims[i].slot]) return false;
		}
		return true;
	}
	static bool isValid(size_t& n, const std::vector<const PackedLayout*>& lay, const std::vector<Claims>& claims)
	{
		if (lay.empty() || lay.size() != claims.size()) return false;
		n = 0;
		for (size_t i = 0; i < lay.size(); i++) {
			if (!isValidClaims(*lay[i], claims[i])) return false;
			n = (std::max)(n, lay[i]->numVars);
		}
		return true;
	}
	// total[i] = sum_k pw_k v_k for the claims of the polynomial i, where pw is the powers of c through all the claims
	static void start(F& c, std::vector<F>& total, const std::vector<Claims>& claims, Transcript<F>& T)
	{
		T.squeeze("pc", c);
		total.resize(claims.size());
		F pw = 1;
		for (size_t i = 0; i < claims.size(); i++) {
			total[i].clear();
			for (size_t k = 0; k < claims[i].size(); k++) {
				total[i] += claims[i][k].value * pw;
				pw *= c;
			}
		}
	}
public:
	// poly[i]: the packed table of lay[i] (2^numVars elements)
	bool prove(std::vector<F>& rho, const std::vector<const PackedLayout*>& lay, const std::vector<Claims>& claims, const std::vector<const std::vector<F>*>& poly, Transcript<F>& T)
	{
		size_t n;
		if (!isValid(n, lay, claims) || poly.size() != lay.size()) return false;
		const size_t m = lay.size();
		for (size_t i = 0; i < m; i++) {
			if (poly[i]->size() != lay[i]->size()) return false;
		}
		F c;
		std::vector<F> total;
		start(c, total, claims, T);
		std::vector<MultilinearPoly<F> > A(m), B(m);
		F pw = 1;
		for (size_t i = 0; i < m; i++) {
			std::vector<F> a;
			local::poolTake(a, lay[i]->size());
			F *pa = a.data();
			parallelFor(a.size(), local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t x = begin; x < end; x++) pa[x].clear();
			});
			std::vector<F> e;
			local::PoolGuard<F> ge(e);
			for (size_t k = 0; k < claims[i].size(); k++) {
				EqPoly<F>::evals(e, claims[i][k].point);
				F *dst = pa + lay[i]->offset[claims[i][k].slot];
				const F *pe = e.data();
				parallelFor(e.size(), local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
					F t;
					for (size_t x = begin; x < end; x++) {
						F::mul(t, pe[x], pw);
						dst[x] += t;
					}
				});
				pw *= c;
			}
			A[i].Z = std::move(a);
			local::poolCopy(B[i].Z, *poly[i]);
		}
		std::vector<F> evA;
		if (!sc.proveQuadProdPadded(rho, evA, evals, total, A, B, T)) return false;
		T.absorb("pe", evals);
		return true;
	}
	bool verify(std::vector<F>& rho, const std::vector<const PackedLayout*>& lay, const std::vector<Claims>& claims, Transcript<F>& T) const
	{
		size_t n;
		if (!isValid(n, lay, claims) || evals.size() != lay.size()) return false;
		F c;
		std::vector<F> total;
		start(c, total, claims, T);
		F sum;
		sum.clear();
		for (size_t i = 0; i < total.size(); i++) sum += total[i];
		F e;
		if (!sc.verify(e, rho, sum, n, 2, T)) return false;
		// sum_i (sum_k pw_k eq~(p_k, the last elements of rho)) evals[i]
		F s, pw = 1;
		s.clear();
		for (size_t i = 0; i < lay.size(); i++) {
			const PackedLayout& L = *lay[i];
			const std::vector<F> low(rho.end() - L.numVars, rho.end());
			F a;
			a.clear();
			for (size_t k = 0; k < claims[i].size(); k++) {
				const size_t v = L.vars[claims[i][k].slot];
				F t;
				EqPoly<F>::evaluate(t, claims[i][k].point.data(), low.data() + (L.numVars - v), v);
				t *= L.prefixWeight(claims[i][k].slot, low);
				a += t * pw;
				pw *= c;
			}
			s += a * evals[i];
		}
		if (e != s) return false;
		T.absorb("pe", evals);
		return true;
	}
};

/*
	one opening for several commitments after PackedOpenMulti: the evaluation argument for sum_i g^i poly_i at rho,
	where evals[i] is the evaluation of poly_i (padded by zeros to 2^rho.size() elements) at rho.
	EE: the evaluation argument (IPA<G> or HyperKZG<E>). The size of the key must be >= 2^rho.size().
	The commitments, the evaluations and rho are absorbed into the transcript before the challenge g, so the caller need not bind them in advance.
	(If a prover can choose the commitments after g, then false evaluations cancel each other: poly0 = (-g, 0) and poly1 = (1, 0) give poly0 + g poly1 = 0.)
*/
template<class F, class G, class EE>
struct PackedOpening {
	// C = sum_i g^i comm[i], eval = sum_i g^i evals[i]
	// g is taken after the statement is absorbed
	static void start(F& g, const std::vector<G>& comm, const std::vector<F>& evals, const std::vector<F>& rho, Transcript<F>& T)
	{
		for (size_t i = 0; i < comm.size(); i++) T.absorbPoint("oc", comm[i]);
		T.absorb("oe", evals);
		T.absorb("or", rho);
		T.squeeze("og", g);
	}
	static void combine(G& C, F& eval, const std::vector<G>& comm, const std::vector<F>& evals, const F& g)
	{
		const size_t n = comm.size();
		if (n == 0) {
			C.clear();
			eval.clear();
			return;
		}
		// Horner from the last element
		C = comm[n - 1];
		eval = evals[n - 1];
		for (size_t i = n - 1; i > 0; i--) {
			G::mul(C, C, g);
			C += comm[i - 1];
			eval *= g;
			eval += evals[i - 1];
		}
	}
	// p = sum_i g^i poly[i] (2^n elements)
	static void combinePoly(std::vector<F>& p, size_t n, const std::vector<const std::vector<F>*>& poly, const F& g)
	{
		const size_t N = size_t(1) << n;
		local::poolTake(p, N);
		F *pp = p.data();
		parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t x = begin; x < end; x++) {
				// Horner
				pp[x].clear();
				for (size_t i = poly.size(); i > 0; i--) {
					pp[x] *= g;
					if (x < poly[i - 1]->size()) pp[x] += (*poly[i - 1])[x];
				}
			}
		});
	}
	static bool prove(typename EE::Proof& ee, const CommitmentKey<G>& ck, const typename EE::ProverKey& pk, const std::vector<F>& rho, const std::vector<F>& evals, const std::vector<const std::vector<F>*>& poly, const std::vector<G>& comm, Transcript<F>& T)
	{
		if (comm.size() != poly.size() || evals.size() != poly.size()) return false;
		F g;
		start(g, comm, evals, rho, T);
		std::vector<F> p;
		local::PoolGuard<F> gp(p);
		combinePoly(p, rho.size(), poly, g);
		G C;
		F eval;
		combine(C, eval, comm, evals, g);
		return EE::prove(ee, ck, pk, T, C, p, rho, eval);
	}
	static bool verify(const typename EE::Proof& ee, const typename EE::VerifierKey& vk, const CommitmentKey<G>& ck, const std::vector<F>& rho, const std::vector<F>& evals, const std::vector<G>& comm, Transcript<F>& T)
	{
		if (comm.size() != evals.size()) return false;
		F g;
		start(g, comm, evals, rho, T);
		G C;
		F eval;
		combine(C, eval, comm, evals, g);
		return EE::verify(vk, ck, T, C, rho, eval, ee);
	}
};

} // mzkp
