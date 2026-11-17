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
#include <mnova/spartan/sumcheck.hpp>
#include <algorithm>
#include <numeric>

namespace mnova {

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
		numVars = std::max<size_t>(1, log2ceil(pos));
		return true;
	}
	size_t size() const { return size_t(1) << numVars; }
	/*
		the weight of the slot at rho (numVars elements) : eq~(the bits of offset >> vars, the first numVars - vars elements of rho).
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
	the reduction of the claims of the slots to packed~(rho) = eval, which the caller checks by the commitment.
	The values of the claims must be fixed by the transcript before prove / verify.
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
		if (claims.empty() || lay.offset.size() != lay.vars.size()) return false;
		for (size_t i = 0; i < claims.size(); i++) {
			if (claims[i].slot >= lay.vars.size() || claims[i].point.size() != lay.vars[claims[i].slot]) return false;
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
	// poly : the packed table (2^numVars elements)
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

} // mnova
