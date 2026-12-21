#pragma once
/**
	@file
	@brief Groth16 compatible with snarkjs / rapidsnark: the keys of a .zkey file, the prover, the verifier and setup for tests
	The namespace ark reads and writes the proofs and the verifying keys in the form of arkworks (ark-groth16), and getSolidityCalldata writes a proof for the Solidity verifier of snarkjs.
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	See "Groth16" of api.md.
*/
#include <mzkp/circom.hpp>
#include <mzkp/pool.hpp>
#include <mcl/ntt.hpp>
#include <atomic>
#include <functional>
#include <stdio.h>
#include <string>
#include <string_view>
#include <vector>

// the name of the curve of snarkjs
#if MZKP_CURVE == 3
	#define MZKP_GROTH16_CURVE_NAME "bls12381"
#else
	#define MZKP_GROTH16_CURVE_NAME "bn128"
#endif

namespace mzkp {

namespace local {

/*
	the next "decimal digits" (a JSON string of a non-negative integer) of s[pos, s.size())
	pos is moved to the next of the closing quote
	return false if there is no such string before the end or a character of term (if term is not null)
*/
inline bool nextJsonDec(std::string& out, std::string_view s, size_t& pos, const char *term = 0)
{
	const size_t n = s.size();
	while (pos < n) {
		const char c = s[pos];
		if (term && strchr(term, c) != 0) return false;
		if (c == '"') {
			size_t q = pos + 1;
			while (q < n && '0' <= s[q] && s[q] <= '9') q++;
			if (q == n) return false;
			if (s[q] == '"' && q > pos + 1) {
				// a decimal string does not begin with 0 except "0"
				if (s[pos + 1] == '0' && q > pos + 2) return false;
				out.assign(s.data() + pos + 1, q - pos - 1);
				pos = q + 1;
				return true;
			}
			// another string: skip it
			while (q < n && s[q] != '"') {
				if (s[q] == '\\') q++;
				q++;
			}
			if (q >= n) return false;
			pos = q + 1;
			continue;
		}
		pos++;
	}
	return false;
}

/*
	the position after "key": of s
	return false if there is no key or it appears twice or more (JSON parsers do not agree on which value is used)
*/
inline bool findJsonKey(size_t& pos, std::string_view s, std::string_view key)
{
	const size_t n = s.size();
	const size_t keyLen = key.size();
	bool found = false;
	for (size_t i = 0; i + keyLen + 2 <= n; i++) {
		if (s[i] != '"' || s.compare(i + 1, keyLen, key) != 0 || s[i + 1 + keyLen] != '"') continue;
		size_t q = i + keyLen + 2;
		while (q < n && mcl::fp::isSpace(s[q])) q++;
		if (q < n && s[q] == ':') {
			if (found) return false;
			found = true;
			pos = q + 1;
		}
	}
	return found;
}

// num decimal strings of the value of key
template<class F>
inline bool readJsonDecs(F *out, size_t num, std::string_view s, std::string_view key)
{
	size_t pos;
	if (!findJsonKey(pos, s, key)) return false;
	std::string str;
	for (size_t i = 0; i < num; i++) {
		if (!nextJsonDec(str, s, pos, "}")) return false;
		bool b;
		out[i].setStr(&b, str.c_str(), 10);
		if (!b) return false;
	}
	return true;
}

// the string value of key (no escape)
inline bool readJsonStr(std::string& out, std::string_view s, std::string_view key)
{
	const size_t n = s.size();
	size_t pos;
	if (!findJsonKey(pos, s, key)) return false;
	while (pos < n && mcl::fp::isSpace(s[pos])) pos++;
	if (pos == n || s[pos] != '"') return false;
	size_t q = pos + 1;
	while (q < n && s[q] != '"' && s[q] != '\\') q++;
	if (q == n || s[q] != '"') return false;
	out.assign(s.data() + pos + 1, q - pos - 1);
	return true;
}

// the number value of key (a decimal integer which is not a string)
inline bool readJsonU32(uint32_t& out, std::string_view s, std::string_view key)
{
	const size_t n = s.size();
	size_t pos;
	if (!findJsonKey(pos, s, key)) return false;
	while (pos < n && mcl::fp::isSpace(s[pos])) pos++;
	uint64_t v = 0;
	size_t q = pos;
	while (q < n && '0' <= s[q] && s[q] <= '9') {
		v = v * 10 + uint64_t(s[q] - '0');
		if (v > 0xffffffffu) return false;
		q++;
	}
	if (q == pos) return false;
	// not 02, and the value ends here (not 2.0, 2e1, 2x)
	if (s[pos] == '0' && q > pos + 1) return false;
	if (q == n || !(mcl::fp::isSpace(s[q]) || s[q] == ',' || s[q] == '}')) return false;
	out = uint32_t(v);
	return true;
}

/*
	a point of G1 of the JSON of snarkjs: [x, y, "1"], or ["0", "1", "0"] for zero
	return false if it is not on the curve
*/
inline bool setJsonG1(mcl::G1& P, const mcl::Fp *a)
{
	if (a[2].isZero()) {
		if (!a[0].isZero() || !a[1].isOne()) return false;
		P.clear();
		return true;
	}
	if (!a[2].isOne()) return false;
	bool b;
	P.set(&b, a[0], a[1]);
	return b;
}

// a point of G2 which is not zero: [[x.a, x.b], [y.a, y.b], ["1", "0"]]. return false if it is not in the subgroup of the order r
inline bool setJsonG2(mcl::G2& Q, const mcl::Fp *a)
{
	if (!a[4].isOne() || !a[5].isZero()) return false;
	bool b;
	Q.set(&b, mcl::Fp2(a[0], a[1]), mcl::Fp2(a[2], a[3]));
	return b && !Q.isZero() && Q.isValidOrder();
}

/*
	the text of JSON.stringify(x, null, 1) of snarkjs: an indent of one space for each depth, and [] or {} for an empty one
	open / close: an array or an object, key: a key of an object (the value follows), str / raw / dec: a value
*/
struct JsonWriter {
	std::string s;
	size_t depth;
	bool first; // no value is in the current array / object yet
	bool afterKey; // the next value follows a key
	JsonWriter(): depth(0), first(true), afterKey(false) {}
	void next()
	{
		if (afterKey) {
			afterKey = false;
			return;
		}
		if (depth == 0) return;
		if (!first) s += ',';
		s += '\n';
		s.append(depth, ' ');
		first = false;
	}
	void open(char c = '[')
	{
		next();
		s += c;
		depth++;
		first = true;
	}
	void close(char c = ']')
	{
		depth--;
		if (!first) {
			s += '\n';
			s.append(depth, ' ');
		}
		s += c;
		first = false;
	}
	void key(std::string_view k)
	{
		next();
		s += '"';
		s += k;
		s += "\": ";
		afterKey = true;
	}
	void raw(std::string_view v)
	{
		next();
		s += v;
	}
	void str(std::string_view v)
	{
		next();
		s += '"';
		s += v;
		s += '"';
	}
	// a decimal string of an element of a field
	template<class F>
	void dec(const F& x) { str(x.getStr(10)); }
};

// [x, y, "1"], or ["0", "1", "0"] for the point at infinity
inline void putJsonG1(JsonWriter& w, const mcl::G1& P)
{
	mcl::G1 a = P;
	a.normalize();
	w.open();
	if (a.isZero()) {
		w.str("0");
		w.str("1");
		w.str("0");
	} else {
		w.dec(a.x);
		w.dec(a.y);
		w.str("1");
	}
	w.close();
}

inline void putJsonFp2(JsonWriter& w, const mcl::Fp2& x)
{
	w.open();
	w.dec(x.a);
	w.dec(x.b);
	w.close();
}

// [[x.a, x.b], [y.a, y.b], ["1", "0"]]
inline void putJsonG2(JsonWriter& w, const mcl::G2& Q)
{
	mcl::G2 a = Q;
	a.normalize();
	w.open();
	putJsonFp2(w, a.x);
	putJsonFp2(w, a.y);
	w.open();
	w.str("1");
	w.str("0");
	w.close();
	w.close();
}

/*
	the sections of a .zkey file of Groth16 (snarkjs, version 1)
	1: the protocol (1 = groth16)
	2: n8q, q, n8r, r, nVars, nPublic, domainSize, alpha1, beta1, beta2, gamma2, delta1, delta2
	3: IC (nPublic + 1 points of G1)
	4: the coefficients of A and B
	5: the points of A (nVars G1), 6: B1 (nVars G1), 7: B2 (nVars G2), 8: C (nVars - nPublic - 1 G1), 9: H (domainSize G1)
	10: the contributions
*/
struct ZkeyHeader {
	static constexpr uint32_t maxSec = 11;
	BinSection sec[maxSec];
	MontConv mont;
	uint32_t numVars; // the number of the wires (including the wire 0)
	uint32_t numPublic;
	uint32_t domainSize;
	mcl::G1 alpha1, beta1, delta1;
	mcl::G2 beta2, gamma2, delta2;
	ZkeyHeader(): numVars(0), numPublic(0), domainSize(0) {}
	/*
		return false if the data is not a .zkey of Groth16 of BN254, or the header is broken
		alpha1, beta1, delta1, beta2, gamma2, delta2 are valid points which are not zero (the orders of the points of G2 are verified)
	*/
	bool parse(const uint8_t *buf, size_t size)
	{
		if (!readBinSections(sec, maxSec, buf, size, "zkey", 1)) return false;
		for (uint32_t i = 1; i <= 9; i++) {
			if (sec[i].empty()) return false;
		}
		{
			Reader r(buf + sec[1].pos, sec[1].size);
			if (r.readU32() != 1 || !r.isEnd()) return false;
		}
		Reader r(buf + sec[2].pos, sec[2].size);
		uint8_t prime[MAX_FIELD_BYTE];
		if (r.readU32() != ZK_FP_BYTE || !r.read(prime, ZK_FP_BYTE) || !isModulusOf<mcl::Fp>(prime, ZK_FP_BYTE)) return false;
		if (r.readU32() != ZK_FR_BYTE || !r.read(prime, ZK_FR_BYTE) || !isModulusOf<mcl::Fr>(prime, ZK_FR_BYTE)) return false;
		numVars = r.readU32();
		numPublic = r.readU32();
		domainSize = r.readU32();
		uint8_t pts[ZK_G1_BYTE * 3 + ZK_G2_BYTE * 3];
		if (!r.read(pts, sizeof(pts)) || !r.isEnd()) return false;
		if (numVars == 0 || numPublic >= numVars) return false;
		if (domainSize == 0 || (domainSize & (domainSize - 1)) != 0) return false;
		if (sec[3].size != (uint64_t(numPublic) + 1) * ZK_G1_BYTE) return false;
		const uint8_t *p = pts;
		if (!mont.readG1(alpha1, p) || alpha1.isZero()) return false;
		p += ZK_G1_BYTE;
		if (!mont.readG1(beta1, p) || beta1.isZero()) return false;
		p += ZK_G1_BYTE;
		if (!readG2(beta2, p)) return false;
		p += ZK_G2_BYTE;
		if (!readG2(gamma2, p)) return false;
		p += ZK_G2_BYTE;
		if (!mont.readG1(delta1, p) || delta1.isZero()) return false;
		p += ZK_G1_BYTE;
		if (!readG2(delta2, p)) return false;
		return true;
	}
private:
	bool readG2(mcl::G2& P, const uint8_t *p) const
	{
		return mont.readG2(P, p) && !P.isZero() && P.isValidOrder();
	}
};

/*
	the multiplications of a fixed point P by many scalars (for setup)
	tbl[i 2^w + d] = d 2^(w i) P (normalized), so y P is the sum of at most ceil(bitSize / w) points
*/
template<class G>
struct FixedBaseTable {
	size_t w;
	size_t tblNum;
	std::vector<G> tbl;
	FixedBaseTable(): w(0), tblNum(0) {}
	// n: the number of the scalars to multiply (it determines w <= maxW)
	void init(const G& P, size_t n, size_t maxW = 16)
	{
		w = 2;
		while (w < maxW && (size_t(1) << (w + 3)) < n) w++;
		const size_t bitSize = mcl::Fr::getBitSize();
		tblNum = (bitSize + w - 1) / w;
		const size_t r = size_t(1) << w;
		tbl.resize(tblNum * r);
		std::vector<G> base(tblNum);
		base[0] = P;
		for (size_t i = 1; i < tblNum; i++) {
			base[i] = base[i - 1];
			for (size_t j = 0; j < w; j++) G::dbl(base[i], base[i]);
		}
		parallelFor(tblNum, 1, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				G *t = &tbl[i * r];
				t[0].clear();
				for (size_t d = 1; d < r; d++) G::add(t[d], t[d - 1], base[i]);
				G::normalizeVec(t, t, r);
			}
		});
	}
	void mul(G& z, const mcl::Fr& y) const
	{
		uint8_t buf[FIELD_BYTE + 8] = {};
		y.getLittleEndian(buf, FIELD_BYTE);
		const size_t r = size_t(1) << w;
		z.clear();
		for (size_t i = 0; i < tblNum; i++) {
			const size_t pos = i * w;
			const uint8_t *p = buf + pos / 8;
			const uint32_t v = p[0] | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16);
			const size_t d = (v >> (pos % 8)) & (r - 1);
			if (d) z += tbl[i * r + d];
		}
	}
	// out[i] = y[i] P (normalized) for i < n
	void mulVec(G *out, const mcl::Fr *y, size_t n) const
	{
		parallelFor(n, 16, [&](size_t begin, size_t end, size_t) {
			// blocks of a moderate size: the points and the work area of normalizeVec stay in the cache
			const size_t B = 1024;
			for (size_t top = begin; top < end; top += B) {
				const size_t m = (std::min)(B, end - top);
				for (size_t i = 0; i < m; i++) mul(out[top + i], y[top + i]);
				G::normalizeVec(out + top, out + top, m);
			}
		});
	}
};

namespace ark {

/*
	the elements of ark-serialize 0.5 (arkworks). Fr is little endian for the two curves.
	BN254: the generic form of a short Weierstrass curve. Fp is little endian, Fp2 is (a, b), and the top two bits of the last byte are the flags:
	0x80 if y > -y, 0x40 for the point at infinity (the other bits are zero). compressed: x with the flags, uncompressed: x and y with the flags
	y > -y is the order of the integers of [0, p) for Fp, and that of (b, a) for Fp2
	BLS12-381: see "Ethereum serialization mode for BLS12-381" of mcl/api.md.
	uncompressed: x and y of that form without the flags, and the first byte is 0x40 for the point at infinity
*/
inline size_t byteSize(const mcl::Fr*) { return FIELD_BYTE; }
inline size_t byteSize(const mcl::Fp*) { return BASE_BYTE; }
inline size_t byteSize(const mcl::Fp2*) { return BASE_BYTE * 2; }

// out[n] = x by little endian (n = byteSize)
template<class F>
inline void putInt(uint8_t *out, const F& x)
{
	const size_t n = byteSize(static_cast<const F*>(0));
	const size_t m = x.getLittleEndian(out, n);
	memset(out + m, 0, n - m);
}

// return false if in[n] >= the modulus
template<class F>
inline bool getInt(F& x, const uint8_t *in)
{
	bool b;
	x.setArray(&b, in, byteSize(static_cast<const F*>(0)));
	return b;
}

// the subgroup of the order r (G1 of BN254 is the whole curve)
inline bool isValidOrder(const mcl::G1& P)
{
#if MZKP_CURVE == 3
	return P.isValidOrder();
#else
	(void)P;
	return true;
#endif
}
inline bool isValidOrder(const mcl::G2& P) { return P.isValidOrder(); }

template<class G>
inline size_t pointSize(const G*, bool compressed)
{
	typedef decltype(G::x) F;
	return byteSize(static_cast<const F*>(0)) * (compressed ? 1 : 2);
}

#if MZKP_CURVE == 3

// out[pointSize] = P
template<class G>
inline void putPoint(uint8_t *out, const G& P, bool compressed)
{
	const size_t n = pointSize(&P, compressed);
	if (compressed) {
		P.serialize(out, n);
		return;
	}
	// mcl has no uncompressed form of Zcash
	if (P.isZero()) {
		memset(out, 0, n);
		out[0] = 0x40;
		return;
	}
	G Q = P;
	Q.normalize();
	Q.x.serialize(out, n / 2);
	Q.y.serialize(out + n / 2, n / 2);
}

// return false if in[pointSize] is not the form of compressed or the point is not in the group of the order r
template<class G>
inline bool getPoint(G& P, const uint8_t *in, bool compressed)
{
	typedef decltype(G::x) F;
	const size_t n = pointSize(&P, compressed);
	if (compressed) {
		G Q;
		if (Q.deserialize(in, n) != n || !isValidOrder(Q)) return false;
		P = Q;
		return true;
	}
	if (in[0] & 0xe0) {
		if (in[0] != 0x40) return false;
		for (size_t i = 1; i < n; i++) {
			if (in[i]) return false;
		}
		P.clear();
		return true;
	}
	F x, y;
	if (x.deserialize(in, n / 2) != n / 2 || y.deserialize(in + n / 2, n / 2) != n / 2) return false;
	bool b;
	G Q;
	Q.set(&b, x, y);
	if (!b || !isValidOrder(Q)) return false;
	P = Q;
	return true;
}

#else

inline void put(uint8_t *out, const mcl::Fp& x) { putInt(out, x); }
inline void put(uint8_t *out, const mcl::Fp2& x)
{
	put(out, x.a);
	put(out + BASE_BYTE, x.b);
}
inline bool get(mcl::Fp& x, const uint8_t *in) { return getInt(x, in); }
inline bool get(mcl::Fp2& x, const uint8_t *in) { return get(x.a, in) && get(x.b, in + BASE_BYTE); }

// y > -y
inline bool isLarger(const mcl::Fp& y) { return y.isNegative(); }
inline bool isLarger(const mcl::Fp2& y) { return y.b.isZero() ? y.a.isNegative() : y.b.isNegative(); }

// out[pointSize] = P
template<class G>
inline void putPoint(uint8_t *out, const G& P, bool compressed)
{
	const size_t n = pointSize(&P, compressed);
	uint8_t flag = 0x40;
	if (P.isZero()) {
		memset(out, 0, n);
	} else {
		G Q = P;
		Q.normalize();
		put(out, Q.x);
		if (!compressed) put(out + n / 2, Q.y);
		flag = isLarger(Q.y) ? 0x80 : 0;
	}
	out[n - 1] |= flag;
}

// return false if in[pointSize] is not the form of compressed or the point is not in the group of the order r
template<class G>
inline bool getPoint(G& P, const uint8_t *in, bool compressed)
{
	typedef decltype(G::x) F;
	const size_t n = pointSize(&P, compressed);
	uint8_t buf[BASE_BYTE * 4];
	memcpy(buf, in, n);
	const uint8_t flag = buf[n - 1] & 0xc0;
	buf[n - 1] &= 0x3f;
	if (flag == 0xc0) return false;
	if (flag == 0x40) {
		for (size_t i = 0; i < n; i++) {
			if (buf[i]) return false;
		}
		P.clear();
		return true;
	}
	F x, y;
	if (!get(x, buf)) return false;
	if (compressed) {
		// y^2 = x^3 + b
		const bool larger = flag == 0x80;
		F t;
		F::sqr(t, x);
		t *= x;
		t += G::b_;
		if (!F::squareRoot(y, t)) return false;
		if (isLarger(y) != larger) {
			F::neg(y, y);
			if (isLarger(y) != larger) return false; // y = 0
		}
	} else {
		// the flag of y > -y is not checked as arkworks
		if (!get(y, buf + n / 2)) return false;
	}
	bool b;
	G Q;
	Q.set(&b, x, y);
	if (!b || !isValidOrder(Q)) return false;
	P = Q;
	return true;
}

#endif

template<class G>
inline void writePoint(Writer& w, const G& P, bool compressed)
{
	uint8_t t[BASE_BYTE * 4];
	putPoint(t, P, compressed);
	w.write(t, pointSize(&P, compressed));
}

template<class G>
inline void readPoint(Reader& r, G& P, bool compressed)
{
	uint8_t t[BASE_BYTE * 4];
	if (!r.read(t, pointSize(&P, compressed))) return;
	if (!getPoint(P, t, compressed)) r.fail();
}

} // mzkp::local::ark

} // mzkp::local

namespace groth16 {

/*
	the public signals of snarkjs (public.json): an array of the decimal strings such as ["35", "5"]
	Only the following text is accepted (ws is a sequence of space, tab, CR and LF):
	ws '[' ws ']' ws or ws '[' ws str ws (',' ws str ws)* ']' ws where str is '"0"' or '"' [1-9][0-9]* '"'
	return false if a value is not less than r or the text is not such an array. X is empty then.
*/
inline bool setPublicJson(std::vector<mcl::Fr>& X, std::string_view str)
{
	X.clear();
	const size_t size = str.size();
	size_t pos = 0;
	auto skipSpace = [&] {
		while (pos < size && (str[pos] == ' ' || str[pos] == '\t' || str[pos] == '\r' || str[pos] == '\n')) pos++;
	};
	// the next character after spaces is c
	auto expect = [&](char c) {
		skipSpace();
		if (pos == size || str[pos] != c) return false;
		pos++;
		return true;
	};
	auto parse = [&] {
		if (!expect('[')) return false;
		if (!expect(']')) {
			std::string s;
			for (;;) {
				if (!expect('"')) return false;
				const size_t top = pos;
				while (pos < size && '0' <= str[pos] && str[pos] <= '9') pos++;
				const size_t n = pos - top;
				if (n == 0 || (n > 1 && str[top] == '0')) return false;
				if (pos == size || str[pos] != '"') return false;
				pos++;
				s.assign(str.data() + top, n);
				mcl::Fr x;
				bool b;
				x.setStr(&b, s.c_str(), 10);
				if (!b) return false;
				X.push_back(x);
				if (expect(']')) break;
				if (!expect(',')) return false;
			}
		}
		skipSpace();
		return pos == size;
	};
	if (parse()) return true;
	X.clear();
	return false;
}

/*
	the wires z of a .wtns file of snarkjs (version 2): z[0] = 1, z[1 .. numPublic] are the public signals
	return false if the file is not a .wtns of the scalar field of BN254
*/
inline bool loadWitness(std::vector<mcl::Fr>& z, const void *data, size_t size)
{
	const uint8_t *buf = static_cast<const uint8_t*>(data);
	local::BinSection sec[3];
	if (!local::readBinSections(sec, 3, buf, size, "wtns", 2)) return false;
	if (sec[1].empty() || sec[2].empty()) return false;
	local::Reader r(buf + sec[1].pos, sec[1].size);
	uint8_t prime[FIELD_BYTE];
	if (r.readU32() != FIELD_BYTE || !r.read(prime, FIELD_BYTE) || !local::isModulusOf<mcl::Fr>(prime)) return false;
	const uint32_t n = r.readU32();
	if (!r.isEnd() || n == 0 || sec[2].size != uint64_t(n) * FIELD_BYTE) return false;
	z.resize(n);
	const uint8_t *p = buf + sec[2].pos;
	std::atomic<int> failed(0);
	parallelFor(n, 4096, [&](size_t begin, size_t end, size_t) {
		for (size_t i = begin; i < end; i++) {
			bool b;
			z[i].setArray(&b, p + i * FIELD_BYTE, FIELD_BYTE);
			if (!b) failed.store(1, std::memory_order_relaxed);
		}
	});
	return failed.load() == 0 && z[0].isOne();
}
inline bool loadWitness(std::vector<mcl::Fr>& z, std::string_view path)
{
	return local::withMappedFile(path, [&](const void *buf, size_t size) { return loadWitness(z, buf, size); });
}

// public.json of snarkjs for the public signals X[n]
inline std::string getPublicJson(const mcl::Fr *X, size_t n)
{
	local::JsonWriter w;
	w.open();
	for (size_t i = 0; i < n; i++) w.dec(X[i]);
	w.close();
	return w.s;
}

/*
	the proving key of a .zkey file of snarkjs
*/
struct ProvingKey {
	typedef mcl::Fr Fr;
	typedef mcl::G1 G1;
	typedef mcl::G2 G2;
	uint32_t numVars; // the number of the wires (including the wire 0 = 1)
	uint32_t numPublic;
	uint32_t domainSize; // a power of two >= the number of the constraints + numPublic + 1
	G1 alpha1, beta1, delta1;
	G2 beta2, delta2;
	// domainSize x numVars. the rows after the constraints are the wires 0 .. numPublic (A only)
	SparseMatrix<Fr> A, B;
	std::vector<G1> pA; // numVars
	// the points of B which are not zero: pB1[k] and pB2[k] are those of the wire bIdx[k]
	std::vector<uint32_t> bIdx;
	std::vector<G1> pB1;
	std::vector<G2> pB2;
	std::vector<G1> pC; // numVars - numPublic - 1 (the wires after the public ones)
	std::vector<G1> pH; // domainSize
	mcl::Ntt<Fr> ntt; // of domainSize
	Fr inc; // the primitive (2 domainSize)-th root of unity

	ProvingKey(): numVars(0), numPublic(0), domainSize(0) {}
	void clear()
	{
		numVars = numPublic = domainSize = 0;
		A.clear();
		B.clear();
		pA.clear();
		bIdx.clear();
		pB1.clear();
		pB2.clear();
		pC.clear();
		pH.clear();
		ntt.clear();
	}
	bool loadZkey(std::string_view path)
	{
		return local::withMappedFile(path, [&](const void *buf, size_t size) { return loadZkey(buf, size); });
	}
	/*
		return false if the data is not a .zkey of Groth16 of BN254 or it is broken (then the key is cleared)
		the points of the header are verified. the other points are checked to be on the curves (the orders of the points of G2 are not verified)
	*/
	bool loadZkey(const void *data, size_t size)
	{
		const bool b = loadZkeyInternal(static_cast<const uint8_t*>(data), size);
		if (!b) clear();
		return b;
	}
	// set ntt and inc for the domain of size N (a power of two). domainSize is not changed
	bool initDomain(size_t N)
	{
		size_t bitN = 0;
		while ((size_t(1) << bitN) < N) bitN++;
		Fr root;
		const size_t s = mcl::Ntt<Fr>::getRoot(root);
		if (bitN >= s) return false; // snarkjs uses another coset if bitN = s: not supported
		inc = root;
		for (size_t i = bitN + 1; i < s; i++) Fr::sqr(inc, inc);
		return ntt.init(N, 0);
	}
private:
	ProvingKey(const ProvingKey&);
	void operator=(const ProvingKey&);
	static bool loadG1Vec(std::vector<G1>& v, size_t n, const uint8_t *p, const local::MontConv& mont)
	{
		v.resize(n);
		std::atomic<int> failed(0);
		parallelFor(n, 1024, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				if (!mont.readG1(v[i], p + i * local::ZK_G1_BYTE)) failed.store(1, std::memory_order_relaxed);
			}
		});
		return failed.load() == 0;
	}
	bool loadZkeyInternal(const uint8_t *buf, size_t size)
	{
		clear();
		local::ZkeyHeader h;
		if (!h.parse(buf, size)) return false;
		const local::MontConv& mont = h.mont;
		const size_t n = h.numVars;
		const size_t numPrv = n - h.numPublic - 1;
		// the sizes of the sections are exact
		if (h.sec[5].size != uint64_t(n) * local::ZK_G1_BYTE || h.sec[6].size != uint64_t(n) * local::ZK_G1_BYTE || h.sec[7].size != uint64_t(n) * local::ZK_G2_BYTE) return false;
		if (h.sec[8].size != uint64_t(numPrv) * local::ZK_G1_BYTE || h.sec[9].size != uint64_t(h.domainSize) * local::ZK_G1_BYTE) return false;
		if (!initDomain(h.domainSize)) return false;
		// the coefficients: nCoefs, { matrix (0 = A, 1 = B), row, wire, value }
		{
			const size_t unit = 12 + local::ZK_FR_BYTE;
			local::Reader r(buf + h.sec[4].pos, h.sec[4].size);
			const size_t nCoefs = r.readU32();
			if (!r.ok || r.remain() != uint64_t(nCoefs) * unit) return false;
			const uint8_t *p = buf + h.sec[4].pos + 4;
			std::vector<uint32_t> row[2], col[2];
			std::vector<Fr> val[2];
			size_t num[2] = { 0, 0 };
			for (size_t i = 0; i < nCoefs; i++) {
				local::Reader e(p + i * unit, 12);
				const uint32_t m = e.readU32();
				if (m >= 2) return false;
				num[m]++;
			}
			// pos[i]: the position of the i-th coefficient in its matrix
			std::vector<uint32_t> pos(nCoefs);
			{
				size_t cnt[2] = { 0, 0 };
				for (size_t i = 0; i < nCoefs; i++) {
					local::Reader e(p + i * unit, 12);
					pos[i] = uint32_t(cnt[e.readU32()]++);
				}
			}
			for (int m = 0; m < 2; m++) {
				row[m].resize(num[m]);
				col[m].resize(num[m]);
				val[m].resize(num[m]);
			}
			std::atomic<int> failed(0);
			parallelFor(nCoefs, 4096, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					local::Reader e(p + i * unit, 12);
					const uint32_t m = e.readU32();
					const uint32_t k = pos[i];
					row[m][k] = e.readU32();
					col[m][k] = e.readU32();
					if (!mont.readCoeff(val[m][k], p + i * unit + 12)) failed.store(1, std::memory_order_relaxed);
				}
			});
			if (failed.load()) return false;
			if (!A.setCOO(h.domainSize, h.numVars, row[0].data(), col[0].data(), val[0].data(), num[0])) return false;
			if (!B.setCOO(h.domainSize, h.numVars, row[1].data(), col[1].data(), val[1].data(), num[1])) return false;
		}
		// the points
		if (!loadG1Vec(pA, n, buf + h.sec[5].pos, mont)) return false;
		if (!loadG1Vec(pC, numPrv, buf + h.sec[8].pos, mont)) return false;
		if (!loadG1Vec(pH, h.domainSize, buf + h.sec[9].pos, mont)) return false;
		{
			// B1 and B2: keep the wires whose point is not zero
			const uint8_t *p1 = buf + h.sec[6].pos;
			const uint8_t *p2 = buf + h.sec[7].pos;
			static const uint8_t zero[local::ZK_G2_BYTE] = {};
			for (size_t i = 0; i < n; i++) {
				if (memcmp(p1 + i * local::ZK_G1_BYTE, zero, local::ZK_G1_BYTE) != 0 || memcmp(p2 + i * local::ZK_G2_BYTE, zero, local::ZK_G2_BYTE) != 0) bIdx.push_back(uint32_t(i));
			}
			const size_t nb = bIdx.size();
			pB1.resize(nb);
			pB2.resize(nb);
			std::atomic<int> failed(0);
			parallelFor(nb, 256, [&](size_t begin, size_t end, size_t) {
				for (size_t k = begin; k < end; k++) {
					const size_t i = bIdx[k];
					if (!mont.readG1(pB1[k], p1 + i * local::ZK_G1_BYTE) || !mont.readG2(pB2[k], p2 + i * local::ZK_G2_BYTE, false)) failed.store(1, std::memory_order_relaxed);
				}
			});
			if (failed.load()) return false;
		}
		numVars = h.numVars;
		numPublic = h.numPublic;
		domainSize = h.domainSize;
		alpha1 = h.alpha1;
		beta1 = h.beta1;
		delta1 = h.delta1;
		beta2 = h.beta2;
		delta2 = h.delta2;
		return true;
	}
};

struct Proof {
	typedef mcl::G1 G1;
	typedef mcl::G2 G2;
	G1 A;
	G2 B;
	G1 C;
	Proof()
	{
		A.clear();
		B.clear();
		C.clear();
	}
	// the points are on the curves, B is in G2 (the subgroup of order r) and they are not zero
	bool isValid() const
	{
		if (A.isZero() || B.isZero() || C.isZero()) return false;
		return A.isValid() && C.isValid() && B.isValid() && B.isValidOrder();
	}
	// A, B, C by the serialization of mcl (32 + 64 + 32 bytes for BN254, 48 + 96 + 48 bytes for BLS12-381)
	static size_t getSerializedSize()
	{
		return local::elemSize(static_cast<const G1*>(0)) * 2 + local::elemSize(static_cast<const G2*>(0));
	}
	// return the written size, 0 if error
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeElem(A);
		w.writeElem(B);
		w.writeElem(C);
		return w.ok ? w.pos: 0;
	}
	// return true if success (the points are valid). All of buf[0, bufSize) must be used.
	bool deserialize(const void *buf, size_t bufSize)
	{
		local::Reader r(buf, bufSize);
		r.readElem(A);
		r.readElem(B);
		r.readElem(C);
		if (!r.isEnd() || !isValid()) return false;
		return true;
	}
#if MZKP_CURVE == 1
	/*
		the arguments of verifyProof of the Solidity verifier of snarkjs (BN254 only) for the public signals X[n]:
		the same text as snarkjs zkey export soliditycalldata (snarkjs generatecall)
		["0x..", "0x.."],[["0x..", "0x.."],["0x..", "0x.."]],["0x..", "0x.."],["0x..","0x.."]
		These are (A.x, A.y), ((B.x.b, B.x.a), (B.y.b, B.y.a)), (C.x, C.y) and X, and each value is 64 hexadecimal digits.
		The proof must be valid.
	*/
	std::string getSolidityCalldata(const mcl::Fr *X, size_t n) const
	{
		std::string s;
		s.reserve((n + 8) * 70 + 16);
		auto put = [&s](const auto& x) {
			const std::string h = x.getStr(16);
			s += "\"0x";
			s.append(64 - h.size(), '0');
			s += h;
			s += '"';
		};
		auto pair = [&](const mcl::Fp& x, const mcl::Fp& y) {
			s += '[';
			put(x);
			s += ", ";
			put(y);
			s += ']';
		};
		G1 P = A;
		P.normalize();
		pair(P.x, P.y);
		s += ",[";
		G2 Q = B;
		Q.normalize();
		pair(Q.x.b, Q.x.a);
		s += ',';
		pair(Q.y.b, Q.y.a);
		s += "],";
		P = C;
		P.normalize();
		pair(P.x, P.y);
		s += ",[";
		for (size_t i = 0; i < n; i++) {
			if (i > 0) s += ',';
			put(X[i]);
		}
		s += ']';
		return s;
	}
	std::string getSolidityCalldata(const std::vector<mcl::Fr>& X) const { return getSolidityCalldata(X.data(), X.size()); }
#endif
	/*
		make the proof of the wires z[n] (n = pk.numVars, z[0] = 1, the order of the .wtns file) with random r and s
		return false if n or z[0] is wrong, or the random source of the OS fails
		the R1CS is not checked: the proof is not valid if z does not satisfy it
	*/
	bool prove(const ProvingKey& pk, const mcl::Fr *z, size_t n)
	{
		mcl::Fr rs[2];
		for (int i = 0; i < 2; i++) {
			bool b;
			rs[i].setByCSPRNG(&b);
			if (!b) return false;
		}
		return proveWithRandom(pk, z, n, rs[0], rs[1]);
	}
	bool prove(const ProvingKey& pk, const std::vector<mcl::Fr>& z)
	{
		return prove(pk, z.data(), z.size());
	}
	// prove with the given r and s (r = s = 0: not zero knowledge, for tests)
	bool proveWithRandom(const ProvingKey& pk, const mcl::Fr *z, size_t n, const mcl::Fr& r, const mcl::Fr& s)
	{
		typedef mcl::Fr Fr;
		if (pk.numVars == 0 || n != pk.numVars || !z[0].isOne()) return false;
		const size_t N = pk.domainSize;
		// h[i] = a(g w^i) b(g w^i) - c(g w^i)
		std::vector<Fr> va, vb, vc;
		local::PoolGuard<Fr> ga(va), gb(vb), gc(vc);
		local::poolTake(va, N);
		local::poolTake(vb, N);
		local::poolTake(vc, N);
		Fr *a = va.data();
		Fr *b = vb.data();
		Fr *c = vc.data();
		{
			// a = A z, b = B z, c = a o b
			const SparseMatrix<Fr>& MA = pk.A;
			const SparseMatrix<Fr>& MB = pk.B;
			const Fr minusOne = -1;
			parallelFor(N, 1024, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					Fr sa, sb;
					sa.clear();
					sb.clear();
					for (uint32_t k = MA.rowPtr[i]; k < MA.rowPtr[i + 1]; k++) {
						local::addMulSmall(sa, MA.val[k], z[MA.colIdx[k]], minusOne);
					}
					for (uint32_t k = MB.rowPtr[i]; k < MB.rowPtr[i + 1]; k++) {
						local::addMulSmall(sb, MB.val[k], z[MB.colIdx[k]], minusOne);
					}
					a[i] = sa;
					b[i] = sb;
					Fr::mul(c[i], sa, sb);
				}
			});
		}
		pk.ntt.evalOnCoset(a, pk.inc);
		pk.ntt.evalOnCoset(b, pk.inc);
		pk.ntt.evalOnCoset(c, pk.inc);
		parallelFor(N, local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				a[i] *= b[i];
				a[i] -= c[i];
			}
		});
		G1 H;
		G1::mulVecConstRef(H, pk.pH.data(), a, N);
		// the MSMs of the wires
		G1 B1;
		G1::mulVecConstRef(A, pk.pA.data(), z, n);
		{
			// the wires of B (b is free now. numVars may be larger than N)
			const size_t nb = pk.bIdx.size();
			if (nb > N) local::poolTake(vb, nb);
			Fr *zb = vb.data();
			const uint32_t *idx = pk.bIdx.data();
			parallelFor(nb, local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t k = begin; k < end; k++) zb[k] = z[idx[k]];
			});
			G1::mulVecConstRef(B1, pk.pB1.data(), zb, nb);
			G2::mulVecConstRef(B, pk.pB2.data(), zb, nb);
		}
		G1::mulVecConstRef(C, pk.pC.data(), z + pk.numPublic + 1, pk.pC.size());
		// A = alpha1 + sum z[i] pA[i] + r delta1
		G1 T;
		A += pk.alpha1;
		G1::mul(T, pk.delta1, r);
		A += T;
		// B = beta2 + sum z[i] pB2[i] + s delta2, B1 = the same in G1
		G2 T2;
		B += pk.beta2;
		G2::mul(T2, pk.delta2, s);
		B += T2;
		B1 += pk.beta1;
		G1::mul(T, pk.delta1, s);
		B1 += T;
		// C = sum z[i] pC[i] + sum h[i] pH[i] + s A + r B1 - r s delta1
		C += H;
		G1::mul(T, A, s);
		C += T;
		G1::mul(T, B1, r);
		C += T;
		G1::mul(T, pk.delta1, r * s);
		C -= T;
		A.normalize();
		B.normalize();
		C.normalize();
		return true;
	}
	/*
		proof.json of snarkjs / rapidsnark:
		{ "pi_a": [x, y, "1"], "pi_b": [[x.a, x.b], [y.a, y.b], ["1", "0"]], "pi_c": [x, y, "1"], "protocol": "groth16", "curve": "bn128" } ("bls12381" for BLS12-381)
		where the values are decimal strings
		return false if the text is not this form or the points are not valid
	*/
	bool setJson(std::string_view str)
	{
		mcl::Fp a[3], b[6], c[3];
		if (!local::readJsonDecs(a, 3, str, "pi_a")) return false;
		if (!local::readJsonDecs(b, 6, str, "pi_b")) return false;
		if (!local::readJsonDecs(c, 3, str, "pi_c")) return false;
		if (!a[2].isOne() || !b[4].isOne() || !b[5].isZero() || !c[2].isOne()) return false;
		bool ok;
		A.set(&ok, a[0], a[1]);
		if (!ok) return false;
		B.set(&ok, mcl::Fp2(b[0], b[1]), mcl::Fp2(b[2], b[3]));
		if (!ok) return false;
		C.set(&ok, c[0], c[1]);
		if (!ok) return false;
		return isValid();
	}
	// proof.json of snarkjs (the proof must be valid)
	std::string getJson() const
	{
		local::JsonWriter w;
		w.open('{');
		w.key("pi_a");
		local::putJsonG1(w, A);
		w.key("pi_b");
		local::putJsonG2(w, B);
		w.key("pi_c");
		local::putJsonG1(w, C);
		w.key("protocol");
		w.str("groth16");
		w.key("curve");
		w.str(MZKP_GROTH16_CURVE_NAME);
		w.close('}');
		return w.s;
	}
};

struct VerifyingKey {
	typedef mcl::Fr Fr;
	typedef mcl::G1 G1;
	typedef mcl::G2 G2;
	typedef mcl::GT GT;
	G1 alpha1;
	G2 beta2;
	G2 gamma2;
	G2 delta2;
	std::vector<G1> IC; // numPublic + 1 points
	// computed by update()
	GT alphaBeta; // e(alpha1, beta2)
	std::vector<mcl::Fp6> gammaCoeff;
	std::vector<mcl::Fp6> deltaCoeff;

	size_t numPublic() const { return IC.empty() ? 0: IC.size() - 1; }
	// call this after alpha1, beta2, gamma2, delta2 are changed (the load functions call it)
	void update()
	{
		mcl::pairing(alphaBeta, alpha1, beta2);
		mcl::precomputeG2(gammaCoeff, gamma2);
		mcl::precomputeG2(deltaCoeff, delta2);
	}
	/*
		load the verifying key of a .zkey file of snarkjs (the sections 1, 2 and 3: the other sections are not read)
		return false if the file is not a .zkey of Groth16 of BN254 or a point is not valid
	*/
	bool loadZkey(std::string_view path)
	{
		return local::withMappedFile(path, [&](const void *buf, size_t size) { return loadZkey(buf, size); });
	}
	bool loadZkey(const void *data, size_t size)
	{
		const uint8_t *buf = static_cast<const uint8_t*>(data);
		local::ZkeyHeader h;
		if (!h.parse(buf, size)) return false;
		const size_t n = size_t(h.numPublic) + 1;
		std::vector<G1> ic(n);
		const uint8_t *p = buf + h.sec[3].pos;
		for (size_t i = 0; i < n; i++) {
			if (!h.mont.readG1(ic[i], p + i * local::ZK_G1_BYTE)) return false;
		}
		alpha1 = h.alpha1;
		beta2 = h.beta2;
		gamma2 = h.gamma2;
		delta2 = h.delta2;
		IC.swap(ic);
		update();
		return true;
	}
	// alpha1, beta2, gamma2, delta2 and IC by the serialization of mcl
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeElem(alpha1);
		w.writeElem(beta2);
		w.writeElem(gamma2);
		w.writeElem(delta2);
		w.writeVec(IC);
		return w.ok ? w.pos: 0;
	}
	size_t getSerializedSize() const { return serialize(0, 0); }
	// return true if success. All of buf[0, bufSize) must be used.
	bool deserialize(const void *buf, size_t bufSize)
	{
		local::Reader r(buf, bufSize);
		G1 a;
		G2 b, g, d;
		std::vector<G1> ic;
		r.readElem(a);
		r.readElem(b);
		r.readElem(g);
		r.readElem(d);
		r.readVec(ic);
		if (!r.isEnd() || ic.empty()) return false;
		if (a.isZero() || b.isZero() || g.isZero() || d.isZero()) return false;
		if (!a.isValid() || !b.isValid() || !g.isValid() || !d.isValid()) return false;
		if (!b.isValidOrder() || !g.isValidOrder() || !d.isValidOrder()) return false;
		for (size_t i = 0; i < ic.size(); i++) {
			if (!ic[i].isValid()) return false;
		}
		alpha1 = a;
		beta2 = b;
		gamma2 = g;
		delta2 = d;
		IC.swap(ic);
		update();
		return true;
	}
	/*
		verification_key.json of snarkjs (snarkjs zkey export verificationkey):
		{ "protocol": "groth16", "curve": "bn128", "nPublic": n, "vk_alpha_1": G1, "vk_beta_2": G2, "vk_gamma_2": G2, "vk_delta_2": G2,
		  "vk_alphabeta_12": Fp12, "IC": [G1, ...] } (the points as proof.json, n + 1 points of IC)
		vk_alphabeta_12 is not read (it is computed from vk_alpha_1 and vk_beta_2).
		return false if the text is not this form, the curve is not that of the build or a point is not valid (the key is not changed)
	*/
	bool setJson(std::string_view str)
	{
		const size_t size = str.size();
		std::string s;
		if (!local::readJsonStr(s, str, "protocol") || s != "groth16") return false;
		if (!local::readJsonStr(s, str, "curve") || s != MZKP_GROTH16_CURVE_NAME) return false;
		uint32_t n;
		if (!local::readJsonU32(n, str, "nPublic")) return false;
		// a point of IC has at least 12 characters
		if (size_t(n) + 1 > size / 12) return false;
		mcl::Fp a[3], f[6];
		G1 alpha;
		G2 beta, gamma, delta;
		if (!local::readJsonDecs(a, 3, str, "vk_alpha_1") || !local::setJsonG1(alpha, a) || alpha.isZero()) return false;
		if (!local::readJsonDecs(f, 6, str, "vk_beta_2") || !local::setJsonG2(beta, f)) return false;
		if (!local::readJsonDecs(f, 6, str, "vk_gamma_2") || !local::setJsonG2(gamma, f)) return false;
		if (!local::readJsonDecs(f, 6, str, "vk_delta_2") || !local::setJsonG2(delta, f)) return false;
		std::vector<G1> ic(size_t(n) + 1);
		size_t pos;
		if (!local::findJsonKey(pos, str, "IC")) return false;
		for (size_t i = 0; i < ic.size(); i++) {
			for (int j = 0; j < 3; j++) {
				if (!local::nextJsonDec(s, str, pos, "}")) return false;
				bool b;
				a[j].setStr(&b, s.c_str(), 10);
				if (!b) return false;
			}
			if (!local::setJsonG1(ic[i], a)) return false;
		}
		// the array is closed after the n + 1 points
		for (int i = 0; i < 2; i++) {
			while (pos < size && mcl::fp::isSpace(str[pos])) pos++;
			if (pos == size || str[pos] != ']') return false;
			pos++;
		}
		alpha1 = alpha;
		beta2 = beta;
		gamma2 = gamma;
		delta2 = delta;
		IC.swap(ic);
		update();
		return true;
	}
	// verification_key.json of snarkjs (the same text as snarkjs zkey export verificationkey). the key must be valid
	std::string getJson() const
	{
		local::JsonWriter w;
		w.open('{');
		w.key("protocol");
		w.str("groth16");
		w.key("curve");
		w.str(MZKP_GROTH16_CURVE_NAME);
		w.key("nPublic");
		w.raw(std::to_string(numPublic()));
		w.key("vk_alpha_1");
		local::putJsonG1(w, alpha1);
		w.key("vk_beta_2");
		local::putJsonG2(w, beta2);
		w.key("vk_gamma_2");
		local::putJsonG2(w, gamma2);
		w.key("vk_delta_2");
		local::putJsonG2(w, delta2);
		// e(alpha1, beta2) as Fp6[2] = Fp2[3][2]
		w.key("vk_alphabeta_12");
		w.open();
		const mcl::Fp6 *f6[] = { &alphaBeta.a, &alphaBeta.b };
		for (int i = 0; i < 2; i++) {
			w.open();
			local::putJsonFp2(w, f6[i]->a);
			local::putJsonFp2(w, f6[i]->b);
			local::putJsonFp2(w, f6[i]->c);
			w.close();
		}
		w.close();
		w.key("IC");
		w.open();
		for (size_t i = 0; i < IC.size(); i++) local::putJsonG1(w, IC[i]);
		w.close();
		w.close('}');
		return w.s;
	}
	/*
		X[n]: the public signals (n = numPublic())
		return true if the proof is valid for X
	*/
	bool verify(const Proof& proof, const Fr *X, size_t n) const
	{
		if (IC.empty() || n != IC.size() - 1) return false;
		// update() was not called
		const size_t coeffSize = mcl::getPrecomputedQcoeffSize();
		if (gammaCoeff.size() != coeffSize || deltaCoeff.size() != coeffSize) return false;
		if (!proof.isValid()) return false;
		// e(A, B) e(-L, gamma2) e(-C, delta2) = e(alpha1, beta2)
		G1 L;
		if (n > 0) {
			G1::mulVecConstRef(L, IC.data() + 1, X, n);
			L += IC[0];
		} else {
			L = IC[0];
		}
		G1 negL, negC;
		G1::neg(negL, L);
		G1::neg(negC, proof.C);
		GT f1, f2;
		mcl::millerLoop(f1, proof.A, proof.B);
		mcl::precomputedMillerLoop2(f2, negL, gammaCoeff.data(), negC, deltaCoeff.data());
		f1 *= f2;
		mcl::finalExp(f1, f1);
		return f1 == alphaBeta;
	}
	bool verify(const Proof& proof, const std::vector<Fr>& X) const
	{
		return verify(proof, X.data(), X.size());
	}
};

/*
	the form of arkworks (ark-groth16 with ark-serialize 0.5): a proof of mzkp is verified by arkworks and a proof of arkworks by mzkp
	compressed: true for serialize_compressed, false for serialize_uncompressed. See local::ark for the form of the points.
	serialize: return the written size, 0 if error. buf = 0: only the size
	deserialize: return true if success (the output is not changed if false). All of buf[0, bufSize) must be used.
*/
namespace ark {

// ark_groth16::Proof (a, b, c): 4 BASE_BYTE if compressed else 8 BASE_BYTE
inline size_t getSerializedSize(const Proof&, bool compressed = true) { return BASE_BYTE * (compressed ? 4 : 8); }
inline size_t serialize(void *buf, size_t maxBufSize, const Proof& proof, bool compressed = true)
{
	local::Writer w(buf, maxBufSize);
	local::ark::writePoint(w, proof.A, compressed);
	local::ark::writePoint(w, proof.B, compressed);
	local::ark::writePoint(w, proof.C, compressed);
	return w.ok ? w.pos : 0;
}
inline bool deserialize(Proof& proof, const void *buf, size_t bufSize, bool compressed = true)
{
	local::Reader r(buf, bufSize);
	Proof p;
	local::ark::readPoint(r, p.A, compressed);
	local::ark::readPoint(r, p.B, compressed);
	local::ark::readPoint(r, p.C, compressed);
	if (!r.isEnd() || !p.isValid()) return false;
	proof = p;
	return true;
}

// ark_groth16::VerifyingKey (alpha_g1, beta_g2, gamma_g2, delta_g2 and gamma_abc_g1 = IC with the number of 8 bytes)
inline size_t getSerializedSize(const VerifyingKey& vk, bool compressed = true)
{
	return (BASE_BYTE * 7 + BASE_BYTE * vk.IC.size()) * (compressed ? 1 : 2) + 8;
}
inline size_t serialize(void *buf, size_t maxBufSize, const VerifyingKey& vk, bool compressed = true)
{
	local::Writer w(buf, maxBufSize);
	local::ark::writePoint(w, vk.alpha1, compressed);
	local::ark::writePoint(w, vk.beta2, compressed);
	local::ark::writePoint(w, vk.gamma2, compressed);
	local::ark::writePoint(w, vk.delta2, compressed);
	w.writeU64(vk.IC.size());
	// the points are assumed to be normalized (it works even if they are not, but slower)
	for (size_t i = 0; i < vk.IC.size(); i++) local::ark::writePoint(w, vk.IC[i], compressed);
	return w.ok ? w.pos : 0;
}
inline bool deserialize(VerifyingKey& vk, const void *buf, size_t bufSize, bool compressed = true)
{
	typedef mcl::G1 G1;
	typedef mcl::G2 G2;
	local::Reader r(buf, bufSize);
	G1 a;
	G2 b, g, d;
	local::ark::readPoint(r, a, compressed);
	local::ark::readPoint(r, b, compressed);
	local::ark::readPoint(r, g, compressed);
	local::ark::readPoint(r, d, compressed);
	const uint64_t n = r.readU64();
	const size_t g1Size = local::ark::pointSize(&a, compressed);
	if (!r.ok || n == 0 || r.remain() % g1Size != 0 || n != r.remain() / g1Size) return false;
	if (a.isZero() || b.isZero() || g.isZero() || d.isZero()) return false;
	std::vector<G1> ic(n);
	for (size_t i = 0; i < n; i++) local::ark::readPoint(r, ic[i], compressed);
	if (!r.isEnd()) return false;
	vk.alpha1 = a;
	vk.beta2 = b;
	vk.gamma2 = g;
	vk.delta2 = d;
	vk.IC.swap(ic);
	vk.update();
	return true;
}

/*
	the public inputs: Vec<Fr> (the number n of 8 bytes and n values of FIELD_BYTE bytes, little endian)
	the bytes are the same for serialize_compressed and serialize_uncompressed
*/
inline size_t serializePublic(void *buf, size_t maxBufSize, const mcl::Fr *X, size_t n)
{
	local::Writer w(buf, maxBufSize);
	w.writeU64(n);
	for (size_t i = 0; i < n; i++) {
		uint8_t t[FIELD_BYTE];
		local::ark::putInt(t, X[i]);
		w.write(t, sizeof(t));
	}
	return w.ok ? w.pos : 0;
}
// the values must be less than r
inline bool deserializePublic(std::vector<mcl::Fr>& X, const void *buf, size_t bufSize)
{
	local::Reader r(buf, bufSize);
	const uint64_t n = r.readU64();
	if (!r.ok || r.remain() % FIELD_BYTE != 0 || n != r.remain() / FIELD_BYTE) return false;
	std::vector<mcl::Fr> v(n);
	for (size_t i = 0; i < n; i++) {
		if (!local::ark::getInt(v[i], r.buf + r.pos + i * FIELD_BYTE)) return false;
	}
	X.swap(v);
	return true;
}

} // mzkp::groth16::ark

/*
	the trapdoor of setup. The one who knows it can make a proof of a false statement,
	so setup() is for tests and benchmarks (or a verifier who makes the keys for itself): there is no MPC ceremony.
*/
struct Toxic {
	mcl::Fr tau, alpha, beta, gamma, delta;
	bool setByCSPRNG()
	{
		mcl::Fr *v[] = { &tau, &alpha, &beta, &gamma, &delta };
		for (size_t i = 0; i < 5; i++) {
			bool b;
			v[i]->setByCSPRNG(&b);
			if (!b || v[i]->isZero()) return false;
		}
		return true;
	}
};

} // mzkp::groth16

namespace local {

/*
	a constraint (A z)(B z) = (C z) is the same if its A and B are exchanged, and the wires of B cost more (the MSMs of G1 and G2).
	swp[j] = 1 if A and B of the constraint j are exchanged, so that the number of the wires of B is small:
	each constraint takes the side with the fewer wires which the other constraints do not have in B (a few passes of a local search)
	return the number of the wires of B (without the constant)
*/
inline size_t groth16ChooseB(std::vector<uint8_t>& swp, const R1CSShape<mcl::Fr>& shape)
{
	typedef SparseMatrix<mcl::Fr> Mat;
	const uint32_t u = shape.uIdx();
	const size_t numCons = shape.numCons;
	std::vector<uint32_t> cnt(shape.numCols());
	swp.assign(numCons, 0);
	auto countNew = [&](const Mat& M, size_t j) {
		size_t n = 0;
		for (uint32_t k = M.rowPtr[j]; k < M.rowPtr[j + 1]; k++) {
			const uint32_t c = M.colIdx[k];
			if (c != u && cnt[c] == 0) n++;
		}
		return n;
	};
	auto add = [&](const Mat& M, size_t j, uint32_t d) {
		for (uint32_t k = M.rowPtr[j]; k < M.rowPtr[j + 1]; k++) cnt[M.colIdx[k]] += d;
	};
	for (int pass = 0; pass < 4; pass++) {
		size_t changed = 0;
		for (size_t j = 0; j < numCons; j++) {
			if (pass > 0) add(swp[j] ? shape.A : shape.B, j, uint32_t(-1));
			const size_t nA = countNew(shape.A, j);
			const size_t nB = countNew(shape.B, j);
			uint8_t t = swp[j];
			if (nA < nB) {
				t = 1;
			} else if (nB < nA) {
				t = 0;
			}
			if (t != swp[j]) {
				swp[j] = t;
				changed++;
			}
			add(t ? shape.A : shape.B, j, 1);
		}
		if (changed == 0) break;
	}
	size_t n = 0;
	for (size_t i = 0; i < cnt.size(); i++) {
		if (i != u && cnt[i]) n++;
	}
	return n;
}

// out[map(col)] += sum_r M[r][col] L[r] for the rows of M (out[numWires])
template<class Map>
void groth16EvalCols(mcl::Fr *out, size_t numWires, const SparseMatrix<mcl::Fr>& M, const mcl::Fr *L, const Map& map)
{
	typedef mcl::Fr Fr;
	const Fr minusOne = -1;
	// each thread takes the wires of its range (no write to the same wire)
	parallelFor(numWires, 256, [&](size_t begin, size_t end, size_t) {
		const size_t len = end - begin;
		const uint32_t *col = M.colIdx.data();
		for (size_t r = 0; r < M.numRows; r++) {
			for (uint32_t k = M.rowPtr[r]; k < M.rowPtr[r + 1]; k++) {
				const size_t w = map(col[k]);
				if (w - begin < len) addMulSmall(out[w], M.val[k], L[r], minusOne);
			}
		}
	});
}

inline void clearVec(std::vector<mcl::Fr>& v, size_t n)
{
	v.resize(n);
	mcl::Fr *p = v.data();
	parallelFor(n, VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
		for (size_t i = begin; i < end; i++) p[i].clear();
	});
}

} // mzkp::local

namespace groth16 {

/*
	the wires z = (1, X, W) of Groth16 for the witness W and the public values X of shape (z = (W, 1, X) of the R1CS)
*/
inline void makeWires(std::vector<mcl::Fr>& z, const R1CSShape<mcl::Fr>& shape, const mcl::Fr *W, const mcl::Fr *X)
{
	z.resize(shape.numCols());
	z[0] = 1;
	for (uint32_t i = 0; i < shape.numIO; i++) z[1 + i] = X[i];
	for (uint32_t i = 0; i < shape.numVars; i++) z[1 + shape.numIO + i] = W[i];
}

/*
	make the keys of shape with the trapdoor tx (see Toxic). The keys are the same form as those of a .zkey of snarkjs:
	the wires are (1, X[numIO], W[numVars]) (the order of Circom: CircomR1CS::shape, or makeWires for the other shapes),
	domainSize N = the power of two >= numCons + numIO + 1, the rows numCons + i of A are the wires i <= numIO,
	  pA[i] = A_i(tau) G, pB1[i] = B_i(tau) G, pB2[i] = B_i(tau) H where M_i(x) = sum_j M[j][i] L_j(x) (L_j: the Lagrange basis of the domain),
	  IC[i] = ((beta A_i + alpha B_i + C_i)(tau) / gamma) G for i <= numIO, pC[i] = (the same / delta) G for the other wires,
	  pH[i] = (L'_i(tau) Z(tau) / (-2 delta)) G where L'_i is the Lagrange basis of the coset g w^i and Z(x) = x^N - 1 (Z = -2 on the coset)
	reduceB: exchange A and B of the constraints to reduce the wires of B (the statement is the same. pk.A and pk.B are the exchanged ones)
	return false if the shape is too large or a value of tx is not usable (zero, or tau is in the domain or the coset)
*/
inline bool setup(ProvingKey& pk, VerifyingKey& vk, const R1CSShape<mcl::Fr>& shape, const Toxic& tx, bool reduceB = true)
{
	typedef mcl::Fr Fr;
	typedef mcl::G1 G1;
	typedef mcl::G2 G2;
	typedef SparseMatrix<Fr> Mat;
	pk.clear();
	const uint32_t numCons = shape.numCons;
	const uint32_t numPublic = shape.numIO;
	const uint32_t numPrv = shape.numVars;
	const uint64_t numWires64 = uint64_t(numPrv) + numPublic + 1;
	const uint64_t numRows = uint64_t(numCons) + numPublic + 1;
	if (numCons == 0 || numRows > (uint64_t(1) << 31) || numWires64 > (uint64_t(1) << 31)) return false;
	if (shape.A.numRows != numCons || shape.B.numRows != numCons || shape.C.numRows != numCons) return false;
	if (tx.tau.isZero() || tx.alpha.isZero() || tx.beta.isZero() || tx.gamma.isZero() || tx.delta.isZero()) return false;
	const size_t numWires = size_t(numWires64);
	const size_t N = local::nextPow2(size_t(numRows));
	if (!pk.initDomain(N)) return false;
	auto wireOf = [=](uint32_t col) -> size_t { return col < numPrv ? size_t(col) + numPublic + 1 : col - numPrv; };
	// A and B of the key
	{
		std::vector<uint8_t> swp;
		if (reduceB) {
			local::groth16ChooseB(swp, shape);
		} else {
			swp.assign(numCons, 0);
		}
		for (int m = 0; m < 2; m++) {
			Mat& out = m == 0 ? pk.A : pk.B;
			out.numRows = uint32_t(N);
			out.numCols = uint32_t(numWires);
			out.rowPtr.resize(N + 1);
			uint64_t pos = 0;
			for (size_t j = 0; j < N; j++) {
				out.rowPtr[j] = uint32_t(pos);
				if (j < numCons) {
					const Mat& src = (swp[j] ^ m) ? shape.B : shape.A;
					pos += src.rowPtr[j + 1] - src.rowPtr[j];
				} else if (m == 0 && j - numCons <= numPublic) {
					pos++;
				}
			}
			if (pos > 0xffffffffu) {
				pk.clear();
				return false;
			}
			out.rowPtr[N] = uint32_t(pos);
			out.colIdx.resize(size_t(pos));
			out.val.resize(size_t(pos));
			parallelFor(N, 1024, [&](size_t begin, size_t end, size_t) {
				for (size_t j = begin; j < end; j++) {
					uint32_t q = out.rowPtr[j];
					if (j < numCons) {
						const Mat& src = (swp[j] ^ m) ? shape.B : shape.A;
						for (uint32_t k = src.rowPtr[j]; k < src.rowPtr[j + 1]; k++) {
							out.colIdx[q] = uint32_t(wireOf(src.colIdx[k]));
							out.val[q] = src.val[k];
							q++;
						}
					} else if (m == 0 && j - numCons <= numPublic) {
						out.colIdx[q] = uint32_t(j - numCons);
						out.val[q] = 1;
					}
				}
			});
		}
	}
	Fr w; // the primitive N-th root of unity
	Fr::sqr(w, pk.inc);
	Fr tauN;
	Fr::pow(tauN, tx.tau, N);
	if (tauN.isOne() || tauN == Fr(-1)) {
		pk.clear();
		return false;
	}
	std::vector<Fr> At, Bt, Kt, Hs;
	{
		// L[j] = w^j (tau^N - 1) / (N (tau - w^j))
		std::vector<Fr> L(N);
		Fr k = tauN - 1;
		k /= Fr(uint64_t(N));
		parallelFor(N, 1024, [&](size_t begin, size_t end, size_t) {
			Fr x;
			Fr::pow(x, w, begin);
			Fr t = x;
			for (size_t i = begin; i < end; i++) {
				L[i] = tx.tau - t;
				t *= w;
			}
			mcl::invVec(&L[begin], &L[begin], end - begin);
			x *= k;
			for (size_t i = begin; i < end; i++) {
				L[i] *= x;
				x *= w;
			}
		});
		local::clearVec(At, numWires);
		local::clearVec(Bt, numWires);
		local::clearVec(Kt, numWires);
		auto id = [](uint32_t col) -> size_t { return col; };
		local::groth16EvalCols(At.data(), numWires, pk.A, L.data(), id);
		local::groth16EvalCols(Bt.data(), numWires, pk.B, L.data(), id);
		local::groth16EvalCols(Kt.data(), numWires, shape.C, L.data(), wireOf);
	}
	{
		// Kt[i] = (beta A_i + alpha B_i + C_i)(tau) / (gamma or delta)
		Fr invGamma, invDelta;
		Fr::inv(invGamma, tx.gamma);
		Fr::inv(invDelta, tx.delta);
		parallelFor(numWires, 1024, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				Kt[i] += tx.beta * At[i] + tx.alpha * Bt[i];
				Kt[i] *= i <= numPublic ? invGamma : invDelta;
			}
		});
		// Hs[i] = c_i (tau^(2N) - 1) / (2 N delta (tau - c_i)) for c_i = g w^i
		Hs.resize(N);
		Fr k = (tauN * tauN - 1) * invDelta;
		k /= Fr(uint64_t(N) * 2);
		parallelFor(N, 1024, [&](size_t begin, size_t end, size_t) {
			Fr x;
			Fr::pow(x, w, begin);
			x *= pk.inc;
			Fr t = x;
			for (size_t i = begin; i < end; i++) {
				Hs[i] = tx.tau - t;
				t *= w;
			}
			mcl::invVec(&Hs[begin], &Hs[begin], end - begin);
			x *= k;
			for (size_t i = begin; i < end; i++) {
				Hs[i] *= x;
				x *= w;
			}
		});
	}
	// the wires of B
	for (size_t i = 0; i < numWires; i++) {
		if (!Bt[i].isZero()) pk.bIdx.push_back(uint32_t(i));
	}
	const size_t nb = pk.bIdx.size();
	std::vector<Fr> bs(nb);
	for (size_t k = 0; k < nb; k++) bs[k] = Bt[pk.bIdx[k]];
	// the points
	G1 P = mcl::getG1basePoint();
	if (P.isZero()) mcl::hashAndMapToG1(P, "mzkp-groth16", 12);
	G2 Q;
	mcl::hashAndMapToG2(Q, "mzkp-groth16", 12);
	{
		local::FixedBaseTable<G1> tbl;
		tbl.init(P, numWires * 2 + nb + N);
		pk.pA.resize(numWires);
		tbl.mulVec(pk.pA.data(), At.data(), numWires);
		pk.pB1.resize(nb);
		tbl.mulVec(pk.pB1.data(), bs.data(), nb);
		vk.IC.resize(size_t(numPublic) + 1);
		tbl.mulVec(vk.IC.data(), Kt.data(), size_t(numPublic) + 1);
		pk.pC.resize(numPrv);
		tbl.mulVec(pk.pC.data(), Kt.data() + numPublic + 1, numPrv);
		pk.pH.resize(N);
		tbl.mulVec(pk.pH.data(), Hs.data(), N);
		const Fr s[3] = { tx.alpha, tx.beta, tx.delta };
		G1 R[3];
		tbl.mulVec(R, s, 3);
		pk.alpha1 = R[0];
		pk.beta1 = R[1];
		pk.delta1 = R[2];
	}
	{
		local::FixedBaseTable<G2> tbl;
		tbl.init(Q, nb + 3, 14);
		pk.pB2.resize(nb);
		tbl.mulVec(pk.pB2.data(), bs.data(), nb);
		const Fr s[3] = { tx.beta, tx.gamma, tx.delta };
		G2 R[3];
		tbl.mulVec(R, s, 3);
		pk.beta2 = R[0];
		vk.gamma2 = R[1];
		pk.delta2 = R[2];
	}
	pk.numVars = uint32_t(numWires);
	pk.numPublic = numPublic;
	pk.domainSize = uint32_t(N);
	vk.alpha1 = pk.alpha1;
	vk.beta2 = pk.beta2;
	vk.delta2 = pk.delta2;
	vk.update();
	return true;
}

// setup with a random trapdoor, which is thrown away
inline bool setup(ProvingKey& pk, VerifyingKey& vk, const R1CSShape<mcl::Fr>& shape, bool reduceB = true)
{
	Toxic tx;
	if (!tx.setByCSPRNG()) return false;
	return setup(pk, vk, shape, tx, reduceB);
}

/*
	write the keys as a .zkey file of snarkjs (version 1, groth16, no contribution), which snarkjs and rapidsnark can read
	vk must be the verifying key of pk
*/
inline bool saveZkey(std::string_view path, const ProvingKey& pk, const VerifyingKey& vk)
{
	typedef mcl::Fr Fr;
	const size_t n = pk.numVars;
	const size_t N = pk.domainSize;
	const size_t numPrv = pk.pC.size();
	const size_t nb = pk.bIdx.size();
	if (n == 0 || pk.pA.size() != n || pk.pH.size() != N || numPrv + pk.numPublic + 1 != n) return false;
	if (vk.IC.size() != size_t(pk.numPublic) + 1 || pk.pB1.size() != nb || pk.pB2.size() != nb) return false;
	const uint64_t nCoefs = uint64_t(pk.A.nnz()) + pk.B.nnz();
	if (nCoefs > 0xffffffffu) return false;
	FILE *fp = fopen(std::string(path).c_str(), "wb");
	if (fp == 0) return false;
	const local::MontConv mont;
	bool ok = true;
	auto put = [&](const void *p, size_t size) {
		if (ok && size > 0 && fwrite(p, 1, size, fp) != size) ok = false;
	};
	auto putU32 = [&](uint32_t v) {
		uint8_t t[4];
		for (size_t i = 0; i < 4; i++) t[i] = uint8_t(v >> (8 * i));
		put(t, 4);
	};
	auto putSec = [&](uint32_t id, uint64_t size) {
		putU32(id);
		uint8_t t[8];
		for (size_t i = 0; i < 8; i++) t[i] = uint8_t(size >> (8 * i));
		put(t, 8);
	};
	// num items of unit bytes: f(dst, i) writes the i-th one
	std::vector<uint8_t> buf;
	auto putItems = [&](size_t num, size_t unit, const std::function<void(uint8_t*, size_t)>& f) {
		const size_t B = size_t(1) << 16;
		buf.resize((std::min)(B, num) * unit);
		for (size_t top = 0; top < num && ok; top += B) {
			const size_t m = (std::min)(B, num - top);
			parallelFor(m, 256, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) f(buf.data() + i * unit, top + i);
			});
			put(buf.data(), m * unit);
		}
	};
	put("zkey", 4);
	putU32(1);
	putU32(10);
	putSec(1, 4);
	putU32(1); // groth16
	{
		uint8_t h[4 + local::ZK_FP_BYTE + 4 + local::ZK_FR_BYTE + 12 + local::ZK_G1_BYTE * 3 + local::ZK_G2_BYTE * 3];
		local::Writer w(h, sizeof(h));
		uint8_t prime[MAX_FIELD_BYTE];
		// p = (p - 1) + 1
		local::MontConv::writeLE(prime, mcl::Fp(-1), local::ZK_FP_BYTE);
		prime[0]++;
		w.writeU32(uint32_t(local::ZK_FP_BYTE));
		w.write(prime, local::ZK_FP_BYTE);
		local::MontConv::writeLE(prime, Fr(-1), local::ZK_FR_BYTE);
		prime[0]++;
		w.writeU32(uint32_t(local::ZK_FR_BYTE));
		w.write(prime, local::ZK_FR_BYTE);
		w.writeU32(pk.numVars);
		w.writeU32(pk.numPublic);
		w.writeU32(pk.domainSize);
		uint8_t *p = h + w.pos;
		mont.writeG1(p, pk.alpha1);
		p += local::ZK_G1_BYTE;
		mont.writeG1(p, pk.beta1);
		p += local::ZK_G1_BYTE;
		mont.writeG2(p, pk.beta2);
		p += local::ZK_G2_BYTE;
		mont.writeG2(p, vk.gamma2);
		p += local::ZK_G2_BYTE;
		mont.writeG1(p, pk.delta1);
		p += local::ZK_G1_BYTE;
		mont.writeG2(p, pk.delta2);
		putSec(2, sizeof(h));
		put(h, sizeof(h));
	}
	putSec(3, uint64_t(vk.IC.size()) * local::ZK_G1_BYTE);
	putItems(vk.IC.size(), local::ZK_G1_BYTE, [&](uint8_t *dst, size_t i) { mont.writeG1(dst, vk.IC[i]); });
	{
		// the coefficients: matrix, row, wire, value
		const size_t unit = 12 + local::ZK_FR_BYTE;
		putSec(4, 4 + nCoefs * unit);
		putU32(uint32_t(nCoefs));
		for (uint32_t m = 0; m < 2; m++) {
			const SparseMatrix<Fr>& M = m == 0 ? pk.A : pk.B;
			std::vector<uint32_t> rowOf(M.nnz());
			parallelFor(M.numRows, 1024, [&](size_t begin, size_t end, size_t) {
				for (size_t r = begin; r < end; r++) {
					for (uint32_t k = M.rowPtr[r]; k < M.rowPtr[r + 1]; k++) rowOf[k] = uint32_t(r);
				}
			});
			putItems(M.nnz(), unit, [&](uint8_t *dst, size_t k) {
				local::Writer w(dst, 12);
				w.writeU32(m);
				w.writeU32(rowOf[k]);
				w.writeU32(M.colIdx[k]);
				mont.writeCoeff(dst + 12, M.val[k]);
			});
		}
	}
	putSec(5, uint64_t(n) * local::ZK_G1_BYTE);
	putItems(n, local::ZK_G1_BYTE, [&](uint8_t *dst, size_t i) { mont.writeG1(dst, pk.pA[i]); });
	{
		// B1 and B2 of all the wires
		std::vector<uint32_t> posOf(n, 0xffffffffu);
		for (size_t k = 0; k < nb; k++) posOf[pk.bIdx[k]] = uint32_t(k);
		putSec(6, uint64_t(n) * local::ZK_G1_BYTE);
		putItems(n, local::ZK_G1_BYTE, [&](uint8_t *dst, size_t i) {
			if (posOf[i] == 0xffffffffu) {
				memset(dst, 0, local::ZK_G1_BYTE);
			} else {
				mont.writeG1(dst, pk.pB1[posOf[i]]);
			}
		});
		putSec(7, uint64_t(n) * local::ZK_G2_BYTE);
		putItems(n, local::ZK_G2_BYTE, [&](uint8_t *dst, size_t i) {
			if (posOf[i] == 0xffffffffu) {
				memset(dst, 0, local::ZK_G2_BYTE);
			} else {
				mont.writeG2(dst, pk.pB2[posOf[i]]);
			}
		});
	}
	putSec(8, uint64_t(numPrv) * local::ZK_G1_BYTE);
	putItems(numPrv, local::ZK_G1_BYTE, [&](uint8_t *dst, size_t i) { mont.writeG1(dst, pk.pC[i]); });
	putSec(9, uint64_t(N) * local::ZK_G1_BYTE);
	putItems(N, local::ZK_G1_BYTE, [&](uint8_t *dst, size_t i) { mont.writeG1(dst, pk.pH[i]); });
	{
		// the hash of the circuit (not computed) and no contribution
		const uint8_t z[64 + 4] = {};
		putSec(10, sizeof(z));
		put(z, sizeof(z));
	}
	if (fclose(fp) != 0) ok = false;
	return ok;
}

} // mzkp::groth16

} // mzkp
