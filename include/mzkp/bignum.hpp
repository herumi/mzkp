#pragma once
/**
	@file
	@brief the gadget of multi-precision integers (the modular multiplication for a modulus which is not that of the field)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	An integer is limbs of w bits (little endian): x = sum_i x_i 2^(w i). Each limb is one variable (or a constant).
	"a b = q m + r" (assertMulMod) is shown as follows (q is the witness of the prover):
	1. c(X) = a(X) b(X) and d(X) = q(X) m(X) as polynomials of the limbs.
	   The coefficients are witnesses and the identity is checked at deg + 1 points (one constraint per point).
	   It is free if one of the two is a constant.
	2. t(X) = c(X) - d(X) - r(X) is zero at X = 2^w as an integer.
	   The coefficients are gathered by g (t_j' = sum_{i<g} t_{g j + i} 2^(w i)) and t_j' + carry_j = 2^(w g) carry_{j+1}
	   where the carries are signed small integers (range check). g is the largest one such that the values do not wrap around the field.
	The range checks of the limbs of q and r are the main cost:
	  about (the bits of q) + (the bits of r) + 2 (the number of the coefficients) + (the carries) constraints.
	e.g. 2048 bits (w = 32): about 5.3k constraints for a multiplication, RSA-2048 with e = 65537 (17 multiplications) is about 95k constraints.
	A smaller w makes fewer constraints and more nonzero elements of the matrices (w = 32 to 64 is a good choice).

	An integer has the bounds of the limbs and the value (limbMax, maxVal), so the sum of integers can be used without the reduction (add).
	The remainder r of mulMod is less than 2^(the bits of m), not less than m. Use assertLess for the canonical one.
*/
#include <mzkp/cs.hpp>
#include <vector>
#include <string>
#include <string_view>

namespace mzkp {

/*
	an unsigned integer of any size for the values of the witness and the bounds
	(BigUint of mcl is Vint of at most 2 MCL_FP_BIT bits when GMP is not used, which is too small for RSA)
	32-bit limbs, the schoolbook multiplication and the division of Knuth (Algorithm D)
*/
class BigUint {
	std::vector<uint32_t> v_; // little endian, the top is not zero
	void trim()
	{
		while (!v_.empty() && v_.back() == 0) v_.pop_back();
	}
public:
	BigUint() {}
	BigUint(uint64_t x)
	{
		if (x) v_.push_back(uint32_t(x));
		if (x >> 32) v_.push_back(uint32_t(x >> 32));
	}
	static BigUint pow2(size_t n)
	{
		BigUint x;
		x.v_.assign(n / 32 + 1, 0);
		x.v_.back() = uint32_t(1) << (n % 32);
		return x;
	}
	bool isZero() const { return v_.empty(); }
	size_t bitLen() const
	{
		if (v_.empty()) return 0;
		uint32_t t = v_.back();
		size_t n = 0;
		while (t) {
			n++;
			t >>= 1;
		}
		return (v_.size() - 1) * 32 + n;
	}
	bool testBit(size_t i) const
	{
		return i / 32 < v_.size() && ((v_[i / 32] >> (i % 32)) & 1);
	}
	// the lower n bits
	BigUint lowBits(size_t n) const
	{
		BigUint x;
		const size_t k = (n + 31) / 32;
		x.v_.assign(v_.begin(), v_.begin() + (k < v_.size() ? k : v_.size()));
		if (n % 32 && x.v_.size() == k) x.v_.back() &= (uint32_t(1) << (n % 32)) - 1;
		x.trim();
		return x;
	}
	static int cmp(const BigUint& a, const BigUint& b)
	{
		if (a.v_.size() != b.v_.size()) return a.v_.size() < b.v_.size() ? -1 : 1;
		for (size_t i = a.v_.size(); i > 0; i--) {
			if (a.v_[i - 1] != b.v_[i - 1]) return a.v_[i - 1] < b.v_[i - 1] ? -1 : 1;
		}
		return 0;
	}
	friend bool operator==(const BigUint& a, const BigUint& b) { return cmp(a, b) == 0; }
	friend bool operator!=(const BigUint& a, const BigUint& b) { return cmp(a, b) != 0; }
	friend bool operator<(const BigUint& a, const BigUint& b) { return cmp(a, b) < 0; }
	friend bool operator<=(const BigUint& a, const BigUint& b) { return cmp(a, b) <= 0; }
	friend bool operator>(const BigUint& a, const BigUint& b) { return cmp(a, b) > 0; }
	friend bool operator>=(const BigUint& a, const BigUint& b) { return cmp(a, b) >= 0; }
	friend BigUint operator+(const BigUint& a, const BigUint& b)
	{
		const BigUint& x = a.v_.size() >= b.v_.size() ? a : b;
		const BigUint& y = a.v_.size() >= b.v_.size() ? b : a;
		BigUint z;
		z.v_.resize(x.v_.size() + 1);
		uint64_t c = 0;
		for (size_t i = 0; i < x.v_.size(); i++) {
			c += uint64_t(x.v_[i]) + (i < y.v_.size() ? y.v_[i] : 0);
			z.v_[i] = uint32_t(c);
			c >>= 32;
		}
		z.v_[x.v_.size()] = uint32_t(c);
		z.trim();
		return z;
	}
	// a - b for a >= b (0 if a < b)
	friend BigUint operator-(const BigUint& a, const BigUint& b)
	{
		BigUint z;
		if (cmp(a, b) <= 0) return z;
		z.v_.resize(a.v_.size());
		uint64_t borrow = 0;
		for (size_t i = 0; i < a.v_.size(); i++) {
			const uint64_t t = uint64_t(a.v_[i]) - (i < b.v_.size() ? b.v_[i] : 0) - borrow;
			z.v_[i] = uint32_t(t);
			borrow = (t >> 32) & 1;
		}
		z.trim();
		return z;
	}
	friend BigUint operator*(const BigUint& a, const BigUint& b)
	{
		BigUint z;
		if (a.isZero() || b.isZero()) return z;
		z.v_.assign(a.v_.size() + b.v_.size(), 0);
		for (size_t i = 0; i < a.v_.size(); i++) {
			uint64_t c = 0;
			const uint64_t x = a.v_[i];
			for (size_t j = 0; j < b.v_.size(); j++) {
				c += x * b.v_[j] + z.v_[i + j];
				z.v_[i + j] = uint32_t(c);
				c >>= 32;
			}
			z.v_[i + b.v_.size()] = uint32_t(c);
		}
		z.trim();
		return z;
	}
	friend BigUint operator<<(const BigUint& a, size_t n)
	{
		BigUint z;
		if (a.isZero()) return z;
		const size_t q = n / 32, r = n % 32;
		z.v_.assign(a.v_.size() + q + 1, 0);
		for (size_t i = 0; i < a.v_.size(); i++) {
			const uint64_t t = uint64_t(a.v_[i]) << r;
			z.v_[i + q] |= uint32_t(t);
			z.v_[i + q + 1] |= uint32_t(t >> 32);
		}
		z.trim();
		return z;
	}
	friend BigUint operator>>(const BigUint& a, size_t n)
	{
		BigUint z;
		const size_t q = n / 32, r = n % 32;
		if (q >= a.v_.size()) return z;
		z.v_.assign(a.v_.size() - q, 0);
		for (size_t i = 0; i < z.v_.size(); i++) {
			uint64_t t = a.v_[i + q];
			if (i + q + 1 < a.v_.size()) t |= uint64_t(a.v_[i + q + 1]) << 32;
			z.v_[i] = uint32_t(t >> r);
		}
		z.trim();
		return z;
	}
	BigUint& operator+=(const BigUint& b) { *this = *this + b; return *this; }
	BigUint& operator-=(const BigUint& b) { *this = *this - b; return *this; }
	BigUint& operator*=(const BigUint& b) { *this = *this * b; return *this; }
	/*
		q = x / y, r = x % y (q may be null). return false if y = 0
		Algorithm D of Knuth
	*/
	static bool divMod(BigUint *q, BigUint& r, const BigUint& x, const BigUint& y)
	{
		const size_t n = y.v_.size();
		if (n == 0) return false;
		if (cmp(x, y) < 0) {
			BigUint t = x; // x may be r
			if (q) *q = BigUint();
			r = t;
			return true;
		}
		const size_t m = x.v_.size();
		std::vector<uint32_t> qv(m - n + 1);
		if (n == 1) {
			uint64_t k = 0;
			const uint64_t d = y.v_[0];
			for (size_t i = m; i > 0; i--) {
				k = (k << 32) | x.v_[i - 1];
				qv[i - 1] = uint32_t(k / d);
				k %= d;
			}
			r = BigUint(k);
		} else {
			size_t s = 0;
			while (((y.v_[n - 1] << s) & 0x80000000u) == 0) s++;
			const BigUint yn = y << s;
			BigUint xn = x << s;
			std::vector<uint32_t>& u = xn.v_;
			const std::vector<uint32_t>& v = yn.v_;
			u.resize(m + 1, 0);
			const uint64_t B = uint64_t(1) << 32;
			for (size_t j = m - n + 1; j > 0; j--) {
				const size_t p = j - 1;
				const uint64_t num = (uint64_t(u[p + n]) << 32) | u[p + n - 1];
				uint64_t qhat = num / v[n - 1];
				uint64_t rhat = num % v[n - 1];
				while (qhat >= B || qhat * v[n - 2] > ((rhat << 32) | u[p + n - 2])) {
					qhat--;
					rhat += v[n - 1];
					if (rhat >= B) break;
				}
				int64_t k = 0, t;
				for (size_t i = 0; i < n; i++) {
					const uint64_t pr = qhat * v[i];
					t = int64_t(u[i + p]) - k - int64_t(pr & 0xffffffffu);
					u[i + p] = uint32_t(t);
					k = int64_t(pr >> 32) - (t >> 32);
				}
				t = int64_t(u[p + n]) - k;
				u[p + n] = uint32_t(t);
				if (t < 0) {
					qhat--;
					uint64_t c = 0;
					for (size_t i = 0; i < n; i++) {
						c += uint64_t(u[i + p]) + v[i];
						u[i + p] = uint32_t(c);
						c >>= 32;
					}
					u[p + n] += uint32_t(c);
				}
				qv[p] = uint32_t(qhat);
			}
			xn.trim();
			r = xn >> s;
		}
		if (q) {
			q->v_.swap(qv);
			q->trim();
		}
		return true;
	}
	// 0 if b = 0
	friend BigUint operator/(const BigUint& a, const BigUint& b)
	{
		BigUint q, r;
		divMod(&q, r, a, b);
		return q;
	}
	friend BigUint operator%(const BigUint& a, const BigUint& b)
	{
		BigUint r;
		divMod(0, r, a, b);
		return r;
	}
	// hex
	bool setStr(std::string_view s)
	{
		v_.clear();
		const size_t len = s.size();
		v_.assign(len / 8 + 1, 0);
		for (size_t i = 0; i < len; i++) {
			const char c = s[len - 1 - i];
			uint32_t d;
			if ('0' <= c && c <= '9') d = c - '0';
			else if ('a' <= c && c <= 'f') d = c - 'a' + 10;
			else if ('A' <= c && c <= 'F') d = c - 'A' + 10;
			else {
				v_.clear();
				return false;
			}
			v_[i / 8] |= d << (4 * (i % 8));
		}
		trim();
		return true;
	}
	std::string getStr() const
	{
		if (v_.empty()) return "0";
		static const char tbl[] = "0123456789abcdef";
		std::string s;
		for (size_t i = v_.size() * 8; i > 0; i--) {
			const uint32_t d = (v_[(i - 1) / 8] >> (4 * ((i - 1) % 8))) & 15;
			if (s.empty() && d == 0) continue;
			s += tbl[d];
		}
		return s;
	}
	// little endian bytes
	void setBytes(const uint8_t *p, size_t n)
	{
		v_.assign((n + 3) / 4, 0);
		for (size_t i = 0; i < n; i++) v_[i / 4] |= uint32_t(p[i]) << (8 * (i % 4));
		trim();
	}
	// p[0..n) = the lower n bytes
	void getBytes(uint8_t *p, size_t n) const
	{
		for (size_t i = 0; i < n; i++) p[i] = i / 4 < v_.size() ? uint8_t(v_[i / 4] >> (8 * (i % 4))) : 0;
	}
	// the value of an element of a field
	template<class F>
	void setF(const F& x)
	{
		uint8_t buf[FIELD_BYTE];
		memset(buf, 0, sizeof(buf));
		x.getLittleEndian(buf, sizeof(buf));
		setBytes(buf, sizeof(buf));
	}
	// x = this (this must be less than the modulus of F)
	template<class F>
	void getF(F& x) const
	{
		uint8_t buf[FIELD_BYTE];
		getBytes(buf, sizeof(buf));
		x.setLittleEndianMod(buf, sizeof(buf));
	}
};

template<class F>
struct BigNumGadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;

	static BigUint pow2(size_t n) { return BigUint::pow2(n); }
	static size_t bitLen(const BigUint& x) { return x.bitLen(); }
	static bool testBit(const BigUint& x, size_t pos) { return x.testBit(pos); }
	// x must be in [0, p)
	static F toF(const BigUint& x)
	{
		F f;
		x.getF(f);
		return f;
	}
	static BigUint fromF(const F& x)
	{
		BigUint v;
		v.setF(x);
		return v;
	}
	// the modulus of F
	static BigUint getP() { return fromF(F(-1)) + BigUint(1); }

	struct Int {
		std::vector<L> v; // the limbs
		size_t w; // the bits of a limb
		BigUint limbMax; // each limb <= limbMax
		BigUint maxVal; // the value <= maxVal
		bool c; // constant
		std::vector<L> bits; // the bits of the value (little endian) if it is made by alloc / fromBits
		Int() : w(0), c(false) {}
		size_t size() const { return v.size(); }
		// the value of the limbs as an integer
		BigUint getValue() const
		{
			BigUint x;
			for (size_t i = v.size(); i > 0; i--) x = (x << w) + fromF(v[i - 1].value);
			return x;
		}
		// each limb is less than 2^w
		bool isNormalized() const { return limbMax < pow2(w); }
	};

	// the constant x = val of n limbs (the least number of limbs if n = 0)
	static void setConst(Int& x, const BigUint& val, size_t w, size_t n = 0)
	{
		const size_t need = (bitLen(val) + w - 1) / w;
		if (n < need) n = need;
		if (n == 0) n = 1;
		x.v.resize(n);
		x.w = w;
		x.c = true;
		x.bits.clear();
		BigUint t = val;
		x.limbMax = BigUint();
		for (size_t i = 0; i < n; i++) {
			const BigUint limb = t.lowBits(w);
			if (limb > x.limbMax) x.limbMax = limb;
			x.v[i].setConst(toF(limb));
			t = t >> w;
		}
		x.maxVal = val;
	}
	// x = the integer of the boolean values bits[0..numBits) (little endian): one constraint per limb
	static void fromBits(CS& cs, Int& x, const L *bits, size_t numBits, size_t w)
	{
		assert(numBits > 0 && w > 0);
		const size_t n = (numBits + w - 1) / w;
		x.v.resize(n);
		x.w = w;
		x.c = false;
		x.bits.assign(bits, bits + numBits);
		for (size_t i = 0; i < n; i++) {
			L sum;
			F pw = 1;
			for (size_t j = 0; j < w && w * i + j < numBits; j++) {
				sum.addMul(bits[w * i + j], pw);
				pw += pw;
			}
			x.v[i] = cs.allocLin(sum.value);
			cs.enforce(sum, CS::one(), x.v[i]);
		}
		x.limbMax = pow2(w < numBits ? w : numBits) - 1;
		x.maxVal = pow2(numBits) - 1;
	}
	/*
		allocate x of numBits bits with the value val (the lower numBits bits of val are used)
		numBits + (the number of limbs) constraints
	*/
	static void alloc(CS& cs, Int& x, const BigUint& val, size_t numBits, size_t w)
	{
		std::vector<L> bits(numBits);
		for (size_t i = 0; i < numBits; i++) bits[i] = cs.allocBit(testBit(val, i));
		fromBits(cs, x, bits.data(), numBits, w);
	}
	/*
		x = the integer of the limbs (e.g. the public inputs), which are checked to be less than 2^w
		(the last one is less than 2^(numBits - w (n - 1)))
		numBits + n constraints
	*/
	static void fromLimbs(CS& cs, Int& x, const L *limbs, size_t n, size_t numBits, size_t w)
	{
		assert(n == (numBits + w - 1) / w);
		x.v.assign(limbs, limbs + n);
		x.w = w;
		x.c = false;
		x.bits.clear();
		for (size_t i = 0; i < n; i++) {
			const size_t nb = i + 1 < n ? w : numBits - w * (n - 1);
			std::vector<L> b;
			cs.toBits(b, limbs[i], nb);
			x.bits.insert(x.bits.end(), b.begin(), b.end());
		}
		x.limbMax = pow2(w < numBits ? w : numBits) - 1;
		x.maxVal = pow2(numBits) - 1;
	}
	// z = a + b without the reduction (no constraint). z may be a or b
	static void add(Int& z, const Int& a, const Int& b)
	{
		assert(a.w == b.w);
		const size_t n = a.size() > b.size() ? a.size() : b.size();
		std::vector<L> v(n);
		for (size_t i = 0; i < n; i++) {
			if (i < a.size()) v[i] += a.v[i];
			if (i < b.size()) v[i] += b.v[i];
		}
		const BigUint limbMax = a.limbMax + b.limbMax;
		const BigUint maxVal = a.maxVal + b.maxVal;
		z.v.swap(v);
		z.w = a.w;
		z.limbMax = limbMax;
		z.maxVal = maxVal;
		z.c = a.c && b.c;
		z.bits.clear();
	}
	// sum_i v[i] x^i
	static L eval(const std::vector<L>& v, const F& x)
	{
		L y;
		F pw = 1;
		for (size_t i = 0; i < v.size(); i++) {
			y.addMul(v[i], pw);
			pw *= x;
		}
		return y;
	}
	/*
		c(X) = a(X) b(X): a.size() + b.size() - 1 constraints (0 if a or b is a constant)
		The coefficients must be less than p as integers (the caller checks the bounds).
	*/
	static void polyMul(CS& cs, std::vector<L>& c, const Int& a, const Int& b)
	{
		const size_t na = a.size(), nb = b.size(), nc = na + nb - 1;
		c.assign(nc, L());
		if (a.c || b.c) {
			const Int& k = a.c ? a : b;
			const Int& x = a.c ? b : a;
			for (size_t i = 0; i < k.size(); i++) {
				if (k.v[i].value.isZero()) continue;
				for (size_t j = 0; j < x.size(); j++) c[i + j].addMul(x.v[j], k.v[i].value);
			}
			return;
		}
		std::vector<F> cv(nc);
		for (size_t i = 0; i < nc; i++) cv[i].clear(); // F() is not initialized
		for (size_t i = 0; i < na; i++) {
			for (size_t j = 0; j < nb; j++) cv[i + j] += a.v[i].value * b.v[j].value;
		}
		for (size_t i = 0; i < nc; i++) c[i] = cs.allocLin(cv[i]);
		for (size_t i = 0; i < nc; i++) {
			const F x = uint64_t(i);
			cs.enforce(eval(a.v, x), eval(b.v, x), eval(c, x));
		}
	}
	/*
		assert a b = q m + r as integers for a witness q >= 0 (so a b = r mod m)
		return false if the parameters are too large for the field (no constraint is made)
		The bits of q are those of max(a) max(b) / min(m) where min(m) is the value of m if m is a constant
		and 2^(the bits of m.maxVal - 1) if not (a smaller m is not complete).
	*/
	static bool assertMulMod(CS& cs, const Int& a, const Int& b, const Int& m, const Int& r)
	{
		const size_t w = a.w;
		if (w == 0 || b.w != w || m.w != w || r.w != w) return false;
		const BigUint p = getP();
		const BigUint va = a.getValue(), vb = b.getValue(), vm = m.getValue(), vr = r.getValue();
		BigUint mMin;
		if (m.c) {
			mMin = vm;
		} else {
			const size_t mb = bitLen(m.maxVal);
			if (mb == 0) return false;
			mMin = pow2(mb - 1);
		}
		if (mMin.isZero()) return false;
		size_t qBits = bitLen((a.maxVal * b.maxVal) / mMin);
		if (qBits == 0) qBits = 1;
		const size_t nq = (qBits + w - 1) / w;
		const BigUint qLimbMax = pow2(w < qBits ? w : qBits) - 1;
		// the bounds of the coefficients
		const size_t nab = a.size() < b.size() ? a.size() : b.size();
		const size_t nqm = nq < m.size() ? nq : m.size();
		const BigUint cMax = a.limbMax * b.limbMax * BigUint(nab);
		const BigUint dMax = qLimbMax * m.limbMax * BigUint(nqm) + r.limbMax;
		if (cMax >= p || dMax >= p) return false;
		const BigUint tMax = cMax > dMax ? cMax : dMax;
		const size_t nc = a.size() + b.size() - 1, nd = nq + m.size() - 1;
		size_t nt = nc > nd ? nc : nd;
		if (r.size() > nt) nt = r.size();
		// g: the number of the coefficients of a group
		size_t g = nt, cBits = 0;
		for (;;) {
			const BigUint gMax = tMax * ((pow2(w * g) - 1) / (pow2(w) - 1));
			if (g == nt) {
				if (gMax < p) break;
			} else {
				cBits = bitLen(gMax / (pow2(w * g) - 1) + 1);
				if (pow2(cBits + w * g) + gMax + pow2(cBits) < p) break;
			}
			if (g == 1) return false;
			g--;
		}
		// the witness q
		BigUint vq;
		{
			const BigUint t = va * vb;
			if (!vm.isZero() && t >= vr) vq = (t - vr) / vm;
		}
		Int q;
		alloc(cs, q, vq, qBits, w);
		std::vector<L> c, d;
		polyMul(cs, c, a, b);
		polyMul(cs, d, q, m);
		F invG; // 1 / 2^(w g)
		F::inv(invG, toF(pow2(w * g) % p));
		const F pw = toF(pow2(w));
		const F off = toF(pow2(cBits));
		L carry;
		for (size_t pos = 0; pos < nt; pos += g) {
			L s = carry;
			F k = 1;
			for (size_t i = 0; i < g && pos + i < nt; i++) {
				const size_t idx = pos + i;
				if (idx < nc) s.addMul(c[idx], k);
				if (idx < nd) s.addMul(d[idx], -k);
				if (idx < r.size()) s.addMul(r.v[idx], -k);
				k *= pw;
			}
			if (pos + g >= nt) {
				cs.assertEqual(s, CS::zero());
				break;
			}
			// carry = s / 2^(w g) in [-2^cBits, 2^cBits)
			s *= invG;
			s += L(off);
			std::vector<L> bits;
			cs.toBits(bits, s, cBits + 1);
			carry = L(-off);
			F b2 = 1;
			for (size_t i = 0; i < bits.size(); i++) {
				carry.addMul(bits[i], b2);
				b2 += b2;
			}
		}
		return true;
	}
	/*
		r = a b mod m of rBits bits (the bits of m.maxVal if rBits = 0)
		r is less than 2^rBits (r may be larger than m for a malicious prover, which is the same residue)
	*/
	static bool mulMod(CS& cs, Int& r, const Int& a, const Int& b, const Int& m, size_t rBits = 0)
	{
		if (rBits == 0) rBits = bitLen(m.maxVal);
		if (rBits == 0) return false;
		const BigUint vm = m.getValue();
		BigUint vr;
		if (!vm.isZero()) vr = (a.getValue() * b.getValue()) % vm;
		Int t;
		alloc(cs, t, vr, rBits, a.w);
		if (!assertMulMod(cs, a, b, m, t)) return false;
		r = t;
		return true;
	}
	/*
		assert a^e = r mod m for a constant e >= 2 (the square-and-multiply from the top bit)
		e = 65537: 16 squares and one multiplication
	*/
	static bool assertPowMod(CS& cs, const Int& a, const BigUint& e, const Int& m, const Int& r)
	{
		const size_t n = bitLen(e);
		if (n < 2) return false;
		// the operations: true = square, false = multiply by a
		std::vector<bool> ops;
		for (size_t i = n - 1; i > 0; i--) {
			ops.push_back(true);
			if (testBit(e, i - 1)) ops.push_back(false);
		}
		Int x = a;
		for (size_t i = 0; i < ops.size(); i++) {
			const Int& y = ops[i] ? x : a;
			if (i + 1 == ops.size()) return assertMulMod(cs, x, y, m, r);
			Int t;
			if (!mulMod(cs, t, x, y, m)) return false;
			x = t;
		}
		return false;
	}
	/*
		assert a < m for normalized a and m: m - 1 - a >= 0 by the subtraction with the borrows
		about (w + 2) (the number of limbs) constraints
		return false if w + 2 > (the bit size of F): the difference of the limbs must not wrap around in F
	*/
	static bool assertLess(CS& cs, const Int& a, const Int& m)
	{
		const size_t w = a.w;
		if (w == 0 || m.w != w || !a.isNormalized() || !m.isNormalized()) return false;
		// d is in [-2^w - 1, 2^(w+1)) as an integer and is checked to be in [0, 2^w) in F, so 2^(w+1) + 1 <= p is necessary
		if (w + 2 > F::getBitSize()) return false;
		const size_t n = a.size() > m.size() ? a.size() : m.size();
		const F pw = toF(pow2(w));
		L borrow;
		uint64_t vBorrow = 0;
		for (size_t i = 0; i < n; i++) {
			// d = m_i - a_i - (i == 0) - borrow + 2^w nextBorrow in [0, 2^w)
			L d = -borrow;
			BigUint plus, minus(vBorrow + (i == 0 ? 1 : 0));
			if (i < m.size()) {
				d += m.v[i];
				plus = fromF(m.v[i].value);
			}
			if (i < a.size()) {
				d -= a.v[i];
				minus += fromF(a.v[i].value);
			}
			if (i == 0) d -= CS::one();
			const bool nb = plus < minus;
			if (i + 1 < n) {
				borrow = cs.allocBit(nb);
				vBorrow = nb ? 1 : 0;
				d.addMul(borrow, pw);
			}
			std::vector<L> bits;
			cs.toBits(bits, d, w);
		}
		return true;
	}
};

} // mzkp
