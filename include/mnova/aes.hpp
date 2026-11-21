#pragma once
/**
	@file
	@brief the gadget of AES (FIPS 197) and the CTR mode, without lookup tables
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	This header is not included by mnova.hpp.

	A byte is 8 bits (little endian), which are the coefficients of an element of GF(2^8) = GF(2)[t] / m(t), m(t) = t^8 + t^4 + t^3 + t + 1.
	The bits are those of Sha256Gadget (an allocated variable, a constant or a linear combination).

	The S-box is S(x) = A(x^-1) + 0x63 for a GF(2)-linear map A (0^-1 = 0).
	- sboxInv : z = x^-1 is the witness. For e = (x == 0), the quotient q (7 bits) and the slack r,
	    x(T) z(T) + m(T) q(T) = (1 - e) + 2 r(T)
	  holds as integer polynomials, where x(T), z(T), q(T) are the polynomials whose coefficients are the bits.
	  It is checked at T = 16 by one constraint (all the coefficients of the both sides are less than 16), and e x = 0, e z = 0.
	  Then x z = 1 - e in GF(2^8). 52 constraints (the bits of z, e, q and r are 8 + 1 + 7 + 33).
	- the linear part (A, ShiftRows, MixColumns, AddRoundKey) is GF(2)-linear in the bits of z and the round key,
	  so each bit of the next state is the parity of a sum of bits (parity) : the sum s is x + 2 c for a bit x and a small c.
	  A bit of a full round is the parity of 18 to 20 bits (5 constraints).
	One block : 9 rounds of 16 (52 + 40) and the last round of 16 (52 + 24) constraints = 14,464 for AES-128
	(about 900 constraints per byte, the key schedule of about 4k constraints is once for a key).

	The round keys are made by keyExpand from the bits of the key. The counter block of the CTR mode is a constant (ctrXor),
	so the first AddRoundKey is free. encryptBlock takes any bits.
*/
#include <mnova/sha256.hpp>

namespace mnova {

namespace local {

// a b in GF(2^8)
inline uint8_t aesMul(uint8_t a, uint8_t b)
{
	uint32_t r = 0, x = a;
	for (int i = 0; i < 8; i++) {
		if ((b >> i) & 1) r ^= x << i;
	}
	for (int i = 14; i >= 8; i--) {
		if ((r >> i) & 1) r ^= uint32_t(0x11b) << (i - 8);
	}
	return uint8_t(r);
}

struct AesTbl {
	uint8_t inv[256];
	uint8_t sbox[256];
	AesTbl()
	{
		inv[0] = 0;
		for (int x = 1; x < 256; x++) {
			// x^254
			uint8_t y = 1;
			for (int i = 0; i < 254; i++) y = aesMul(y, uint8_t(x));
			inv[x] = y;
		}
		for (int x = 0; x < 256; x++) sbox[x] = affine(inv[x]);
	}
	static uint8_t affine(uint8_t z)
	{
		uint8_t y = 0;
		for (int i = 0; i < 8; i++) {
			const int b = ((z >> i) ^ (z >> ((i + 4) % 8)) ^ (z >> ((i + 5) % 8)) ^ (z >> ((i + 6) % 8)) ^ (z >> ((i + 7) % 8)) ^ (0x63 >> i)) & 1;
			y |= uint8_t(b << i);
		}
		return y;
	}
};

inline const AesTbl& getAesTbl()
{
	static const AesTbl tbl;
	return tbl;
}

inline uint8_t aesRcon(size_t i)
{
	static const uint8_t tbl[10] = { 0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40, 0x80, 0x1b, 0x36 };
	return tbl[i];
}

} // mnova::local

// the number of rounds for the key of keyLen bytes (16, 24, 32). 0 if keyLen is invalid
inline size_t aesGetRounds(size_t keyLen)
{
	return keyLen == 16 ? 10 : keyLen == 24 ? 12 : keyLen == 32 ? 14 : 0;
}

/*
	rk[16 (rounds + 1)] = the round keys of key[keyLen]. return the number of rounds (0 if keyLen is invalid)
*/
inline size_t aesKeyExpand(uint8_t *rk, const uint8_t *key, size_t keyLen)
{
	const size_t rounds = aesGetRounds(keyLen);
	if (rounds == 0) return 0;
	const uint8_t *sbox = local::getAesTbl().sbox;
	const size_t nk = keyLen / 4;
	memcpy(rk, key, keyLen);
	for (size_t i = nk; i < 4 * (rounds + 1); i++) {
		uint8_t t[4];
		memcpy(t, rk + 4 * (i - 1), 4);
		if (i % nk == 0) {
			const uint8_t t0 = t[0];
			t[0] = sbox[t[1]] ^ local::aesRcon(i / nk - 1);
			t[1] = sbox[t[2]];
			t[2] = sbox[t[3]];
			t[3] = sbox[t0];
		} else if (nk > 6 && i % nk == 4) {
			for (size_t j = 0; j < 4; j++) t[j] = sbox[t[j]];
		}
		for (size_t j = 0; j < 4; j++) rk[4 * i + j] = rk[4 * (i - nk) + j] ^ t[j];
	}
	return rounds;
}

// out[16] = the encryption of in[16] with the round keys
inline void aesEncryptBlock(uint8_t out[16], const uint8_t in[16], const uint8_t *rk, size_t rounds)
{
	const uint8_t *sbox = local::getAesTbl().sbox;
	uint8_t s[16], t[16];
	for (size_t i = 0; i < 16; i++) s[i] = in[i] ^ rk[i];
	for (size_t round = 1; round <= rounds; round++) {
		// SubBytes and ShiftRows : the byte of (row r, column c) is s[r + 4 c]
		for (size_t c = 0; c < 4; c++) {
			for (size_t r = 0; r < 4; r++) t[r + 4 * c] = sbox[s[r + 4 * ((c + r) % 4)]];
		}
		if (round < rounds) {
			for (size_t c = 0; c < 4; c++) {
				const uint8_t *a = t + 4 * c;
				for (size_t r = 0; r < 4; r++) {
					s[r + 4 * c] = local::aesMul(a[r], 2) ^ local::aesMul(a[(r + 1) % 4], 3) ^ a[(r + 2) % 4] ^ a[(r + 3) % 4];
				}
			}
		} else {
			memcpy(s, t, 16);
		}
		for (size_t i = 0; i < 16; i++) s[i] ^= rk[16 * round + i];
	}
	memcpy(out, s, 16);
}

// ctr[16] = iv[16] + n as big endian integers of 128 bits
inline void aesCtrAdd(uint8_t ctr[16], const uint8_t iv[16], uint64_t n)
{
	uint64_t c = n;
	for (size_t i = 16; i > 0; i--) {
		c += iv[i - 1];
		ctr[i - 1] = uint8_t(c);
		c >>= 8;
	}
}

/*
	the CTR mode : out[0..len) = in[0..len) xor E(iv) | E(iv + 1) | ... (the counter block is a big endian integer of 128 bits)
	return false if keyLen is invalid
*/
inline bool aesCtr(uint8_t *out, const uint8_t *in, size_t len, const uint8_t *key, size_t keyLen, const uint8_t iv[16])
{
	uint8_t rk[16 * 15];
	const size_t rounds = aesKeyExpand(rk, key, keyLen);
	if (rounds == 0) return false;
	for (size_t pos = 0; pos < len; pos += 16) {
		uint8_t ctr[16], ks[16];
		aesCtrAdd(ctr, iv, pos / 16);
		aesEncryptBlock(ks, ctr, rk, rounds);
		for (size_t i = 0; i < 16 && pos + i < len; i++) out[pos + i] = in[pos + i] ^ ks[i];
	}
	return true;
}

template<class F>
struct AesGadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	typedef Sha256Gadget<F> Gadget;
	typedef typename Gadget::T T;
	static const size_t BLOCK_BYTES = 16;

	// the value of a byte (the bits must be boolean)
	static uint8_t getByte(const T *b)
	{
		uint8_t v = 0;
		for (size_t i = 0; i < 8; i++) {
			if (!b[i].isZero()) v |= uint8_t(1 << i);
		}
		return v;
	}
	static void setConstByte(T *b, uint8_t v)
	{
		for (size_t i = 0; i < 8; i++) b[i] = Gadget::constBit((v >> i) & 1);
	}
	/*
		the parity (xor) of the boolean values terms and the constant c
		n = the number of the terms which are not constants :
		0 constraint if n <= 1, 1 if n = 2, 1 + (the bits of floor((n + c) / 2)) if n >= 3
	*/
	static T parity(CS& cs, const std::vector<T>& terms, bool c)
	{
		std::vector<const T*> v;
		for (size_t i = 0; i < terms.size(); i++) {
			if (terms[i].c) {
				if (!terms[i].isZero()) c = !c;
			} else {
				v.push_back(&terms[i]);
			}
		}
		const size_t n = v.size();
		if (n == 0) return Gadget::constBit(c);
		if (n == 1) return c ? Gadget::bitNot(*v[0]) : *v[0];
		if (n == 2) {
			const T x = Gadget::bitXor(cs, *v[0], *v[1]);
			return c ? Gadget::bitNot(x) : x;
		}
		// s = x + 2 carry
		L s;
		size_t sv = c ? 1 : 0;
		if (c) s = CS::one();
		for (size_t i = 0; i < n; i++) {
			s += v[i]->v;
			if (!v[i]->isZero()) sv++;
		}
		size_t cb = 0;
		while (((n + (c ? 1 : 0)) / 2) >> cb) cb++;
		const L x = cs.allocBit(sv & 1);
		const size_t carry = sv >> 1;
		L rest = s - x;
		F pw = 2;
		for (size_t i = 0; i + 1 < cb; i++) {
			const L b = cs.allocBit((carry >> i) & 1);
			rest.addMul(b, -pw);
			pw += pw;
		}
		// the top bit of the carry is determined by the others
		F inv;
		F::inv(inv, pw);
		rest *= inv;
		cs.assertBoolean(rest);
		return T(x);
	}
	/*
		z = x^-1 in GF(2^8) (0 if x = 0) for the boolean values x[8]
		52 constraints (0 if x is a constant)
	*/
	static void sboxInv(CS& cs, T z[8], const T x[8])
	{
		bool isConst = true;
		for (size_t i = 0; i < 8; i++) isConst = isConst && x[i].c;
		const uint8_t xv = getByte(x);
		const uint8_t zv = local::getAesTbl().inv[xv];
		if (isConst) {
			setConstByte(z, zv);
			return;
		}
		// the bits of the slack r_k (k < 15) : r_k <= floor((n_k + m_k) / 2) where n_k, m_k are the numbers of the terms of x z and m q
		static const uint8_t rBits[15] = { 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 2, 2, 2, 1, 1 };
		const bool e = xv == 0;
		// p = x z as an integer polynomial, q = the quotient of (p mod 2) - (1 - e) by m
		int d[15] = {};
		for (size_t i = 0; i < 8; i++) {
			for (size_t j = 0; j < 8; j++) d[i + j] += ((xv >> i) & 1) * ((zv >> j) & 1);
		}
		uint32_t p2 = 0;
		for (size_t k = 0; k < 15; k++) p2 |= uint32_t(d[k] & 1) << k;
		if (!e) p2 ^= 1;
		uint32_t qv = 0;
		for (int k = 14; k >= 8; k--) {
			if ((p2 >> k) & 1) {
				qv |= uint32_t(1) << (k - 8);
				p2 ^= uint32_t(0x11b) << (k - 8);
			}
		}
		// d = x z + m q - (1 - e) = 2 r
		for (size_t j = 0; j < 7; j++) {
			if ((qv >> j) & 1) {
				d[j] += 1;
				d[j + 1] += 1;
				d[j + 3] += 1;
				d[j + 4] += 1;
				d[j + 8] += 1;
			}
		}
		if (!e) d[0] -= 1;
		const F base = 16;
		L X, Z, Q, R;
		F pw = 1;
		for (size_t i = 0; i < 8; i++) {
			const L b = cs.allocBit((zv >> i) & 1);
			z[i] = T(b);
			X.addMul(x[i].v, pw);
			Z.addMul(b, pw);
			pw *= base;
		}
		const L eL = cs.allocBit(e);
		pw = 1;
		for (size_t i = 0; i < 7; i++) {
			Q.addMul(cs.allocBit((qv >> i) & 1), pw);
			pw *= base;
		}
		pw = 2;
		for (size_t k = 0; k < 15; k++) {
			const uint32_t rv = uint32_t(d[k] >> 1);
			F b2 = pw;
			for (size_t i = 0; i < rBits[k]; i++) {
				R.addMul(cs.allocBit((rv >> i) & 1), b2);
				b2 += b2;
			}
			pw *= base;
		}
		// m(16) = 16^8 + 16^4 + 16^3 + 16 + 1
		const F m = F(uint64_t(0x100011011ull));
		L rhs = CS::one() - eL + R;
		Q *= m;
		rhs -= Q;
		cs.enforce(X, Z, rhs);
		cs.enforce(eL, X, CS::zero());
		cs.enforce(eL, Z, CS::zero());
	}
	// the bits of z which make the i-th bit of A(z)
	static void affineTerms(std::vector<T>& terms, const T z[8], size_t i)
	{
		static const size_t d[5] = { 0, 4, 5, 6, 7 };
		for (size_t k = 0; k < 5; k++) terms.push_back(z[(i + d[k]) % 8]);
	}
	/*
		the GF(2)-linear map of MixColumns after the affine map of the S-box :
		the i-th bit of the r-th byte of a column is the xor of the bits of z (4 bytes) whose mask is tbl[r][i].mask and the constant tbl[r][i].c
	*/
	struct MixTbl {
		struct Elem {
			uint32_t mask;
			bool c;
		};
		Elem tbl[4][8];
		static void xorTo(Elem a[8], const Elem b[8])
		{
			for (size_t i = 0; i < 8; i++) {
				a[i].mask ^= b[i].mask;
				a[i].c = a[i].c != b[i].c;
			}
		}
		// the multiplication by t
		static void xtime(Elem out[8], const Elem a[8])
		{
			for (size_t i = 0; i < 8; i++) {
				if (i == 0) {
					out[i].mask = 0;
					out[i].c = false;
				} else {
					out[i] = a[i - 1];
				}
				if (i == 0 || i == 1 || i == 3 || i == 4) {
					out[i].mask ^= a[7].mask;
					out[i].c = out[i].c != a[7].c;
				}
			}
		}
		MixTbl()
		{
			Elem y[4][8];
			for (size_t j = 0; j < 4; j++) {
				for (size_t i = 0; i < 8; i++) {
					static const size_t d[5] = { 0, 4, 5, 6, 7 };
					uint32_t m = 0;
					for (size_t k = 0; k < 5; k++) m ^= uint32_t(1) << (8 * j + (i + d[k]) % 8);
					y[j][i].mask = m;
					y[j][i].c = (0x63 >> i) & 1;
				}
			}
			for (size_t r = 0; r < 4; r++) {
				// 2 y_r + 3 y_{r+1} + y_{r+2} + y_{r+3}
				Elem a[8], b[8];
				xtime(a, y[r]);
				xtime(b, y[(r + 1) % 4]);
				xorTo(a, b);
				xorTo(a, y[(r + 1) % 4]);
				xorTo(a, y[(r + 2) % 4]);
				xorTo(a, y[(r + 3) % 4]);
				for (size_t i = 0; i < 8; i++) tbl[r][i] = a[i];
			}
		}
	};
	static const MixTbl& getMixTbl()
	{
		static const MixTbl tbl;
		return tbl;
	}
	/*
		rk[128 (rounds + 1)] = the bits of the round keys for the boolean values key[8 keyLen] (keyLen = 16, 24, 32)
		return the number of rounds (0 if keyLen is invalid)
		AES-128 : 4,000 constraints
	*/
	static size_t keyExpand(CS& cs, std::vector<T>& rk, const T *key, size_t keyLen)
	{
		const size_t rounds = aesGetRounds(keyLen);
		if (rounds == 0) return 0;
		const size_t nk = keyLen / 4;
		rk.resize(128 * (rounds + 1));
		for (size_t i = 0; i < 8 * keyLen; i++) rk[i] = key[i];
		for (size_t i = nk; i < 4 * (rounds + 1); i++) {
			const T *prev = &rk[32 * (i - 1)];
			const T *base = &rk[32 * (i - nk)];
			T *w = &rk[32 * i];
			const bool rot = i % nk == 0;
			if (rot || (nk > 6 && i % nk == 4)) {
				for (size_t j = 0; j < 4; j++) {
					T z[8];
					sboxInv(cs, z, prev + 8 * (rot ? (j + 1) % 4 : j));
					uint8_t c = 0x63;
					if (rot && j == 0) c ^= local::aesRcon(i / nk - 1);
					for (size_t k = 0; k < 8; k++) {
						std::vector<T> terms;
						affineTerms(terms, z, k);
						terms.push_back(base[8 * j + k]);
						w[8 * j + k] = parity(cs, terms, (c >> k) & 1);
					}
				}
			} else {
				for (size_t k = 0; k < 32; k++) w[k] = Gadget::bitXor(cs, base[k], prev[k]);
			}
		}
		return rounds;
	}
	/*
		out[128] = the bits of the encryption of the block in[128] with the round keys rk[128 (rounds + 1)]
		AES-128 : 14,464 constraints and 128 of the first AddRoundKey if in is not a constant
	*/
	static void encryptBlock(CS& cs, T out[128], const T in[128], const T *rk, size_t rounds)
	{
		const MixTbl& mix = getMixTbl();
		T s[128];
		for (size_t i = 0; i < 128; i++) s[i] = Gadget::bitXor(cs, in[i], rk[i]);
		for (size_t round = 1; round <= rounds; round++) {
			const T *k = rk + 128 * round;
			// z of (row r, column c) after ShiftRows
			T z[16][8];
			for (size_t c = 0; c < 4; c++) {
				for (size_t r = 0; r < 4; r++) sboxInv(cs, z[r + 4 * c], s + 8 * (r + 4 * ((c + r) % 4)));
			}
			for (size_t c = 0; c < 4; c++) {
				for (size_t r = 0; r < 4; r++) {
					for (size_t i = 0; i < 8; i++) {
						std::vector<T> terms;
						bool cst;
						if (round < rounds) {
							const typename MixTbl::Elem& e = mix.tbl[r][i];
							for (size_t b = 0; b < 32; b++) {
								if ((e.mask >> b) & 1) terms.push_back(z[4 * c + b / 8][b % 8]);
							}
							cst = e.c;
						} else {
							affineTerms(terms, z[r + 4 * c], i);
							cst = (0x63 >> i) & 1;
						}
						const size_t pos = 8 * (r + 4 * c) + i;
						terms.push_back(k[pos]);
						s[pos] = parity(cs, terms, cst);
					}
				}
			}
		}
		for (size_t i = 0; i < 128; i++) out[i] = s[i];
	}
	/*
		the CTR mode with the constant iv[16] :
		out[0..8 len) = in[0..8 len) xor the bits of E(iv + counter) | E(iv + counter + 1) | ...
		in : the boolean values (bits[8 i + j] = the j-th bit of the i-th byte)
		The counter is for the head of the data, so a part of a long data can be processed (len of the part is a multiple of 16 except the last).
		AES-128 : 14,464 + 128 constraints per block
	*/
	static void ctrXor(CS& cs, L *out, const L *in, size_t len, const T *rk, size_t rounds, const uint8_t iv[16], uint64_t counter = 0)
	{
		for (size_t pos = 0; pos < len; pos += 16) {
			uint8_t ctr[16];
			aesCtrAdd(ctr, iv, counter + pos / 16);
			T blk[128], ks[128];
			for (size_t i = 0; i < 16; i++) setConstByte(blk + 8 * i, ctr[i]);
			encryptBlock(cs, ks, blk, rk, rounds);
			for (size_t i = 0; i < 128 && 8 * pos + i < 8 * len; i++) {
				out[8 * pos + i] = Gadget::bitXor(cs, T(in[8 * pos + i]), ks[i]).v;
			}
		}
	}
	// the bits of the bytes as T
	static void allocBytes(CS& cs, std::vector<T>& bits, const uint8_t *m, size_t len)
	{
		bits.resize(8 * len);
		for (size_t i = 0; i < 8 * len; i++) bits[i] = T(cs.allocBit((m[i / 8] >> (i % 8)) & 1));
	}
	static void setConstBytes(std::vector<T>& bits, const uint8_t *m, size_t len)
	{
		bits.resize(8 * len);
		for (size_t i = 0; i < len; i++) setConstByte(&bits[8 * i], m[i]);
	}
	static void getBytes(uint8_t *out, const T *bits, size_t len)
	{
		for (size_t i = 0; i < len; i++) out[i] = getByte(bits + 8 * i);
	}
};

} // mnova
