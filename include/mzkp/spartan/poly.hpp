#pragma once
/**
	@file
	@brief multilinear, eq, sparse and univariate polynomials for the sum-check protocol
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The variables are ordered from the most significant bit: r[0] binds the top half of the evaluation table (as in microsoft/Nova).
*/
#include <mzkp/r1cs.hpp>
#include <mzkp/parallel.hpp>
#include <algorithm>
#include <vector>

namespace mzkp {

// the minimum k such that n <= 2^k (the bit size of size_t if n > 2^(the bit size - 1): 2^k is not representable)
inline size_t log2ceil(size_t n)
{
	if (n <= 1) return 0;
	size_t k = 0;
	for (size_t t = n - 1; t != 0; t >>= 1) k++;
	return k;
}

/*
	eq~(r, x) = prod_i (r_i x_i + (1 - r_i)(1 - x_i))
*/
namespace local {

static const size_t PAR_MIN_CHUNK = 4096; // the minimum size of a chunk of the linear passes
/*
	the minimum size of a chunk of EqPoly::evals (parallel if the size is 2 EQ_PAR_MIN_CHUNK or more).
	An element costs only about 15 nsec, and waking a sleeping worker costs 0.2 msec or more,
	so the small ones are faster on the caller.
*/
#ifndef MZKP_EQ_PAR_MIN_CHUNK
	#define MZKP_EQ_PAR_MIN_CHUNK 32768
#endif
static const size_t EQ_PAR_MIN_CHUNK = MZKP_EQ_PAR_MIN_CHUNK;

// sum_{i<n} a[i] b[i] (parallel)
template<class F>
inline F innerProduct(const F *a, const F *b, size_t n)
{
	F zero;
	zero.clear();
	return parallelSum<F>(zero, n, PAR_MIN_CHUNK, [&](size_t begin, size_t end, F& s) {
		F t;
		for (size_t i = begin; i < end; i++) {
			F::mul(t, a[i], b[i]);
			s += t;
		}
	});
}
template<class F>
inline F innerProduct(const std::vector<F>& a, const F *b, size_t n) { return innerProduct(a.data(), b, n); }

} // mzkp::local

template<class F>
struct EqPoly {
	// p[i] = p[0] eq~(r, bits(i)) for i < 2^n, bits MSB first (in place, p[0] is the input)
	static void expand(F *p, const F *r, size_t n)
	{
		size_t len = 1;
		for (size_t j = 0; j < n; j++) {
			// double: p[2i] = p[i] (1 - r_j), p[2i+1] = p[i] r_j
			for (size_t i = len; i > 0; ) {
				i--;
				F t;
				F::mul(t, p[i], r[j]);
				p[2 * i + 1] = t;
				F::sub(p[2 * i], p[i], t);
			}
			len *= 2;
		}
	}
	/*
		evals[i] = eq~(r, bits(i)) for i < 2^n, bits MSB first
		parallel: eq~(r, (hi, lo)) = eq~(r[0..a), hi) eq~(r[a..n), lo), so the 2^a values of the top a bits are computed first
		and each block of 2^(n-a) is expanded in place from its top value by one parallelFor
		(doubling step by step in parallel was slower than the serial code: a wake-up of the workers and a copy per step)
	*/
	static void evals(std::vector<F>& out, const F *r, size_t n)
	{
		const size_t N = size_t(1) << n;
		local::poolTake(out, N);
		const size_t numChunks = local::numChunks(N, local::EQ_PAR_MIN_CHUNK);
		size_t a = 0;
		while ((size_t(1) << a) < numChunks) a++;
		if (a == 0) {
			out[0] = 1;
			expand(out.data(), r, n);
			return;
		}
		const size_t m = n - a;
		std::vector<F> head(size_t(1) << a);
		head[0] = 1;
		expand(head.data(), r, a);
		F *dst = out.data();
		parallelFor(head.size(), 1, [&](size_t begin, size_t end, size_t) {
			for (size_t hi = begin; hi < end; hi++) {
				F *p = dst + (hi << m);
				p[0] = head[hi];
				expand(p, r + a, m);
			}
		});
	}
	static void evals(std::vector<F>& out, const std::vector<F>& r) { evals(out, r.data(), r.size()); }
	static void evaluate(F& out, const F *r, const F *x, size_t n)
	{
		out = 1;
		for (size_t i = 0; i < n; i++) {
			// r x + (1 - r)(1 - x) = 1 - r - x + 2 r x
			F t;
			F::mul(t, r[i], x[i]);
			t += t;
			t -= r[i];
			t -= x[i];
			t += 1;
			out *= t;
		}
	}
	static F evaluate(const std::vector<F>& r, const std::vector<F>& x)
	{
		assert(r.size() == x.size());
		F out;
		evaluate(out, r.data(), x.data(), r.size());
		return out;
	}
};

/*
	a multilinear polynomial given by its evaluations on {0,1}^n (the size of Z is 2^n)
*/
template<class F>
struct MultilinearPoly {
	std::vector<F> Z;
	MultilinearPoly() {}
	explicit MultilinearPoly(const std::vector<F>& _Z) { local::poolCopy(Z, _Z); assert(local::nextPow2(Z.size()) == Z.size()); }
	explicit MultilinearPoly(std::vector<F>&& _Z) : Z(std::move(_Z)) { assert(local::nextPow2(Z.size()) == Z.size()); }
	// the buffer is returned to the pool (mzkp/pool.hpp) and the copy takes it from the pool
	~MultilinearPoly() { local::poolGive(Z); }
	MultilinearPoly(const MultilinearPoly& rhs) { local::poolCopy(Z, rhs.Z); }
	MultilinearPoly(MultilinearPoly&&) = default;
	MultilinearPoly& operator=(const MultilinearPoly& rhs)
	{
		local::poolCopy(Z, rhs.Z);
		return *this;
	}
	MultilinearPoly& operator=(MultilinearPoly&& rhs)
	{
		if (this != &rhs) {
			local::poolGive(Z);
			Z.swap(rhs.Z);
		}
		return *this;
	}
	size_t size() const { return Z.size(); }
	size_t numVars() const { return log2ceil(Z.size()); }
	// bind the top variable to r: Z[i] <- Z[i] + r (Z[n + i] - Z[i]) for i < n = size / 2
	void bindTop(const F& r)
	{
		const size_t n = Z.size() / 2;
		F *z = Z.data();
		parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				F t;
				F::sub(t, z[n + i], z[i]);
				t *= r;
				z[i] += t;
			}
		});
		Z.resize(n);
	}
	/*
		sum_i Z[i] eq~(r, bits(i))
		eq~(r, (hi, lo)) = eq~(rHi, hi) eq~(rLo, lo): only the two tables of about sqrt(n) elements are made and
		out = sum_hi eq~(rHi, hi) (sum_lo Z[hi, lo] eq~(rLo, lo)), which halves the multiplications of the full table.
		Z[i] = 0 is skipped and Z[i] = 1 is added without the multiplication (most of the witness of the bit-oriented circuits).
	*/
	static void evaluateWith(F& out, const F *Z, size_t n, const F *r, size_t numVars)
	{
		assert(n == (size_t(1) << numVars));
		const size_t loBits = numVars / 2;
		const size_t hiBits = numVars - loBits;
		const size_t loN = size_t(1) << loBits;
		const size_t hiN = size_t(1) << hiBits;
		(void)n;
		std::vector<F> eHi, eLo;
		local::PoolGuard<F> gh(eHi), gl(eLo);
		EqPoly<F>::evals(eHi, r, hiBits);
		EqPoly<F>::evals(eLo, r + hiBits, loBits);
		const F *ph = eHi.data();
		const F *pl = eLo.data();
		F zero;
		zero.clear();
		const size_t minChunk = loN >= local::PAR_MIN_CHUNK ? 1 : local::PAR_MIN_CHUNK / loN;
		out = parallelSum<F>(zero, hiN, minChunk, [&](size_t begin, size_t end, F& s) {
			F t, u;
			for (size_t hi = begin; hi < end; hi++) {
				const F *z = Z + hi * loN;
				bool any = false;
				t.clear();
				for (size_t lo = 0; lo < loN; lo++) {
					if (z[lo].isZero()) continue;
					any = true;
					if (z[lo].isOne()) {
						t += pl[lo];
					} else {
						F::mul(u, z[lo], pl[lo]);
						t += u;
					}
				}
				if (!any) continue;
				t *= ph[hi];
				s += t;
			}
		});
	}
	F evaluate(const F *r, size_t numVars) const
	{
		F out;
		evaluateWith(out, Z.data(), Z.size(), r, numVars);
		return out;
	}
	F evaluate(const std::vector<F>& r) const { return evaluate(r.data(), r.size()); }
};

/*
	a multilinear polynomial in numVars variables whose evaluations are nonzero only at the first Z.size() indices (used for (u, X))
*/
template<class F>
struct SparsePoly {
	static F evaluate(size_t numVars, const F *Z, size_t n, const F *r)
	{
		assert(n <= (size_t(1) << numVars));
		F out, t;
		out.clear();
		for (size_t i = 0; i < n; i++) {
			if (Z[i].isZero()) continue;
			// eq~(r, bits(i)) with bits MSB first
			F e = 1;
			for (size_t j = 0; j < numVars; j++) {
				bool bit = (i >> (numVars - 1 - j)) & 1;
				if (bit) {
					e *= r[j];
				} else {
					F::sub(t, F(1), r[j]);
					e *= t;
				}
			}
			F::mul(t, Z[i], e);
			out += t;
		}
		return out;
	}
};

/*
	the identity polynomial id(bits(i)) = i: id(r) = sum_i 2^(ell - 1 - i) r[i] (r[0] is the MSB)
*/
template<class F>
struct IdentityPoly {
	static F evaluate(size_t ell, const F *r)
	{
		F s;
		s.clear();
		F pw = 1;
		for (size_t i = ell; i > 0; ) {
			i--;
			F t;
			F::mul(t, r[i], pw);
			s += t;
			pw += pw;
		}
		return s;
	}
};

/*
	masked eq: eq~(r, y) with the first 2^m entries (the top n - m bits of y are zero) set to zero
	evaluate(x) = eq~(r, x) - prod_{i < n - m} (1 - r_i)(1 - x_i) eq~(r_lo, x_lo)
*/
template<class F>
struct MaskedEqPoly {
	// evals of eq~(r, .) with the first 2^m entries zeroed
	static void evals(std::vector<F>& out, const std::vector<F>& r, size_t m)
	{
		EqPoly<F>::evals(out, r);
		assert(m <= r.size());
		for (size_t i = 0; i < (size_t(1) << m); i++) out[i].clear();
	}
	static F evaluate(const std::vector<F>& r, size_t m, const std::vector<F>& x)
	{
		const size_t n = r.size();
		assert(x.size() == n && m <= n);
		F e = EqPoly<F>::evaluate(r, x);
		F mask = 1, t, u;
		for (size_t i = 0; i < n - m; i++) {
			F::sub(t, F(1), r[i]);
			F::sub(u, F(1), x[i]);
			mask *= t;
			mask *= u;
		}
		F lo;
		EqPoly<F>::evaluate(lo, r.data() + (n - m), x.data() + (n - m), m);
		mask *= lo;
		return e - mask;
	}
};

/*
	v[i] <- 1 / v[i] by Montgomery's trick. return false if some v[i] is zero (v is unchanged then)
*/
template<class F>
inline bool batchInverseRange(F *v, size_t n)
{
	if (n == 0) return true;
	std::vector<F> prefix(n);
	prefix[0] = v[0];
	for (size_t i = 1; i < n; i++) F::mul(prefix[i], prefix[i - 1], v[i]);
	if (prefix[n - 1].isZero()) return false;
	F inv;
	F::inv(inv, prefix[n - 1]);
	for (size_t i = n; i > 1; ) {
		i--;
		F t;
		F::mul(t, inv, prefix[i - 1]); // 1 / v[i]
		F::mul(inv, inv, v[i]); // 1 / (v[0] ... v[i-1])
		v[i] = t;
	}
	v[0] = inv;
	return true;
}
// the chunks are inverted independently (one inversion per chunk)
template<class F>
inline bool batchInverse(std::vector<F>& v)
{
	const size_t n = v.size();
	const size_t nt = local::numChunks(n, local::PAR_MIN_CHUNK);
	std::vector<int> ok(nt, 1);
	F *p = v.data();
	parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t tid) {
		if (!batchInverseRange(p + begin, end - begin)) ok[tid] = 0;
	});
	for (size_t i = 0; i < nt; i++) if (!ok[i]) return false;
	return true;
}

/*
	univariate polynomial by coefficients (little endian: c[0] + c[1] X + ...)
*/
template<class F>
struct UniPoly {
	std::vector<F> c;
	size_t degree() const { return c.empty() ? 0 : c.size() - 1; }
	F evalAtZero() const { return c.empty() ? F(0) : c[0]; }
	F evalAtOne() const
	{
		F s;
		s.clear();
		for (size_t i = 0; i < c.size(); i++) s += c[i];
		return s;
	}
	F evaluate(const F& r) const
	{
		F s;
		s.clear();
		for (size_t i = c.size(); i > 0; ) {
			i--;
			s *= r;
			s += c[i];
		}
		return s;
	}
	// degree 2 from p(0), p(1) and the leading coefficient a: p = e0 + (e1 - a - e0) X + a X^2
	static UniPoly fromEvalsDeg2(const F& e0, const F& e1, const F& a)
	{
		UniPoly p;
		p.c.resize(3);
		p.c[0] = e0;
		p.c[1] = e1 - a - e0;
		p.c[2] = a;
		return p;
	}
	// degree 3 from p(0), p(1), the leading coefficient a and p(-1)
	static UniPoly fromEvalsDeg3(const F& e0, const F& e1, const F& a, const F& em1)
	{
		UniPoly p;
		p.c.resize(4);
		const F& d = e0;
		F b = e1 + em1;
		F::divBy2(b, b);
		b -= d;
		F cc = e1 - a - d - b;
		p.c[0] = d;
		p.c[1] = cc;
		p.c[2] = b;
		p.c[3] = a;
		return p;
	}
	// degree n - 1 from p(0), p(1), ..., p(n - 1) (the Newton interpolation). n is small
	static UniPoly fromEvals(const F *e, size_t n)
	{
		UniPoly p;
		if (n == 0) return p;
		// d[k] = the k-th forward difference at 0
		std::vector<F> d(e, e + n);
		for (size_t k = 1; k < n; k++) {
			for (size_t i = n - 1; i >= k; i--) d[i] -= d[i - 1];
		}
		// p = sum_k (d[k] / k!) X (X - 1) ... (X - k + 1)
		p.c.resize(n);
		for (size_t i = 0; i < n; i++) p.c[i].clear();
		std::vector<F> b(n); // the basis polynomial
		for (size_t i = 0; i < n; i++) b[i].clear();
		b[0] = 1;
		F fact = 1;
		for (size_t k = 0; k < n; k++) {
			if (k > 0) {
				// b *= X - (k - 1)
				const F m = F(int64_t(k - 1));
				for (size_t i = k; i > 0; i--) b[i] = b[i - 1] - b[i] * m;
				b[0] *= -m;
				fact *= F(int64_t(k));
			}
			F t;
			F::inv(t, fact);
			t *= d[k];
			for (size_t i = 0; i <= k; i++) p.c[i] += b[i] * t;
		}
		return p;
	}
	// the coefficients except the linear one: [c0, c2, c3, ...] (c1 is recovered from p(0) + p(1))
	void compress(std::vector<F>& out) const
	{
		out.clear();
		if (c.empty()) return;
		out.push_back(c[0]);
		for (size_t i = 2; i < c.size(); i++) out.push_back(c[i]);
	}
	// hint = p(0) + p(1). comp must not be empty (the result is the zero polynomial, which does not satisfy p(0) + p(1) = hint)
	static UniPoly decompress(const std::vector<F>& comp, const F& hint)
	{
		UniPoly p;
		if (comp.empty()) return p;
		p.c.resize(comp.size() + 1);
		p.c[0] = comp[0];
		F c1 = hint - comp[0] - comp[0];
		for (size_t i = 1; i < comp.size(); i++) {
			p.c[i + 1] = comp[i];
			c1 -= comp[i];
		}
		p.c[1] = c1;
		return p;
	}
};

} // mzkp
