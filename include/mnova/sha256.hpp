#pragma once
/**
	@file
	@brief the gadget of SHA-256 and the circuit of "I know m such that h = SHA-256(m)"
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	This header is not included by mnova.hpp.

	A word is 32 bits (little endian). A bit is an allocated variable, a constant or a linear combination of them.
	- the rotations and the shifts are free,
	- xor : 1 constraint, Ch : 1 constraint per bit, Maj : 2 constraints per bit,
	- the addition of k words mod 2^32 : the sum (a linear combination) is decomposed into 32 + ceil(log2 k) bits
	  (one boolean constraint per bit ; the top bit is a linear combination of the sum and the other bits).
	The operations with constants (the initial value of the first block, the padding) make no constraint.
	One block needs about 26k constraints.
*/
#include <mnova/direct.hpp>
#include <cybozu/sha2.hpp>
#include <array>

namespace mnova {

template<class F>
struct Sha256Gadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	static const size_t BLOCK_BYTE = 64;
	static const size_t DIGEST_BYTE = 32;

	static const uint32_t *getK()
	{
		static const uint32_t K[64] = {
			0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
			0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
			0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
			0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
			0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
			0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
			0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
			0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
		};
		return K;
	}
	static const uint32_t *getIV()
	{
		static const uint32_t IV[8] = {
			0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
		};
		return IV;
	}
	/*
		a linear combination with the flag "it is a constant"
		Lin::isConst() can not be used because the terms are not tracked when only the values are computed (the prover),
		and the constraints must not depend on that.
	*/
	struct T {
		L v;
		bool c;
		T() : c(true) {}
		explicit T(const L& _v, bool _c = false) : v(_v), c(_c) {}
		T operator+(const T& rhs) const { return T(v + rhs.v, c && rhs.c); }
		T operator-(const T& rhs) const { return T(v - rhs.v, c && rhs.c); }
		bool isZero() const { return v.value.isZero(); }
	};
	typedef std::array<T, 32> Word; // bits, little endian

	static T constBit(bool b) { return T(b ? CS::one() : CS::zero(), true); }
	static void setConst(Word& w, uint32_t v)
	{
		for (size_t i = 0; i < 32; i++) w[i] = constBit((v >> i) & 1);
	}
	static void setIV(Word H[8])
	{
		for (size_t i = 0; i < 8; i++) setConst(H[i], getIV()[i]);
	}
	// the value of the word (the bits must be boolean)
	static uint32_t getValue(const Word& w)
	{
		uint32_t v = 0;
		for (size_t i = 0; i < 32; i++) {
			if (!w[i].isZero()) v |= uint32_t(1) << i;
		}
		return v;
	}
	// z = a b (no constraint if a or b is a constant)
	static T mul(CS& cs, const T& a, const T& b)
	{
		if (a.c || b.c) {
			const T& k = a.c ? a : b;
			const T& x = a.c ? b : a;
			L z = x.v;
			z *= k.v.value;
			if (k.isZero()) return T(CS::zero(), true);
			return T(z, x.c);
		}
		L z;
		cs.mul(z, a.v, b.v);
		return T(z);
	}
	// 1 - a
	static T bitNot(const T& a) { return T(CS::one() - a.v, a.c); }
	// a xor b for bits : 2a b = a + b - z
	static T bitXor(CS& cs, const T& a, const T& b)
	{
		if (a.c) return a.isZero() ? b : bitNot(b);
		if (b.c) return b.isZero() ? a : bitNot(a);
		const bool v = a.isZero() != b.isZero();
		L z = cs.allocLin(F(v ? 1 : 0));
		cs.enforce(a.v + a.v, b.v, a.v + b.v - z);
		return T(z);
	}
	// the right rotation / the right shift
	static void rotr(Word& z, const Word& x, size_t r)
	{
		for (size_t i = 0; i < 32; i++) z[i] = x[(i + r) % 32];
	}
	static void shr(Word& z, const Word& x, size_t r)
	{
		for (size_t i = 0; i < 32; i++) z[i] = i + r < 32 ? x[i + r] : constBit(false);
	}
	static void xor3(CS& cs, Word& z, const Word& a, const Word& b, const Word& c)
	{
		for (size_t i = 0; i < 32; i++) z[i] = bitXor(cs, bitXor(cs, a[i], b[i]), c[i]);
	}
	// rotr(x, r0) ^ rotr(x, r1) ^ (rotr or shr)(x, r2)
	static void sigma(CS& cs, Word& z, const Word& x, size_t r0, size_t r1, size_t r2, bool shift)
	{
		Word a, b, c;
		rotr(a, x, r0);
		rotr(b, x, r1);
		if (shift) {
			shr(c, x, r2);
		} else {
			rotr(c, x, r2);
		}
		xor3(cs, z, a, b, c);
	}
	// (e and f) xor (not e and g) = g + e (f - g)
	static void ch(CS& cs, Word& z, const Word& e, const Word& f, const Word& g)
	{
		for (size_t i = 0; i < 32; i++) z[i] = g[i] + mul(cs, e[i], f[i] - g[i]);
	}
	// the majority : t = b c, z = t + a (b + c - 2t)
	static void maj(CS& cs, Word& z, const Word& a, const Word& b, const Word& c)
	{
		for (size_t i = 0; i < 32; i++) {
			const T t = mul(cs, b[i], c[i]);
			z[i] = t + mul(cs, a[i], b[i] + c[i] - t - t);
		}
	}
	// the linear combination sum 2^i w[i]
	static T toLin(const Word& w)
	{
		T x;
		if (!L::trackTerms()) {
			// the values only : pack the bits into an integer (the general path below if a value is not 0 or 1)
			uint32_t v = 0;
			bool isBit = true;
			for (size_t i = 0; i < 32; i++) {
				x.c = x.c && w[i].c;
				const F& b = w[i].v.value;
				if (b.isZero()) continue;
				if (!b.isOne()) {
					isBit = false;
					break;
				}
				v |= uint32_t(1) << i;
			}
			if (isBit) {
				x.v.value = F(v);
				return x;
			}
			x = T();
		}
		F pw = 1;
		for (size_t i = 0; i < 32; i++) {
			x.v.addMul(w[i].v, pw);
			x.c = x.c && w[i].c;
			pw += pw;
		}
		return x;
	}
	static T constWord(uint32_t v) { return T(L(F(v)), true); }
	/*
		z = sum mod 2^32 where sum is the sum of num words (the integer is less than num 2^32)
		sum = sum_{i < 32} 2^i z[i] + 2^32 carry, carry < 2^cb for cb = ceil(log2(num))
		The bits except the top one are allocated and the top one is determined by sum : 32 + cb constraints.
	*/
	static void reduce(CS& cs, Word& z, const T& sum, size_t num)
	{
		assert(num >= 2);
		uint8_t buf[32];
		memset(buf, 0, sizeof(buf));
		sum.v.value.getLittleEndian(buf, sizeof(buf));
		uint64_t v = 0;
		for (size_t i = 0; i < 8; i++) v |= uint64_t(buf[i]) << (8 * i);
		if (sum.c) {
			setConst(z, uint32_t(v));
			return;
		}
		size_t cb = 0;
		while ((size_t(1) << cb) < num) cb++;
		const size_t n = 32 + cb;
		bool small = !L::trackTerms();
		for (size_t i = 8; small && i < sizeof(buf); i++) small = buf[i] == 0;
		if (small) {
			// the values only : sum is the integer v, so (sum - sum_i 2^i b_i) / 2^(n-1) = v >> (n-1)
			for (size_t i = 0; i + 1 < n; i++) {
				const L b = cs.allocBit((v >> i) & 1);
				if (i < 32) z[i] = T(b);
			}
			L top;
			const uint64_t tv = v >> (n - 1);
			if (tv == 1) {
				top.value = F::one();
			} else if (tv != 0) {
				top.value = F(tv);
			}
			cs.assertBoolean(top);
			return;
		}
		L rest = sum.v;
		F pw = 1;
		for (size_t i = 0; i + 1 < n; i++) {
			const L b = cs.allocBit((v >> i) & 1);
			if (i < 32) z[i] = T(b);
			rest.addMul(b, -pw);
			pw += pw;
		}
		// top = rest / 2^(n-1)
		F inv;
		F::inv(inv, pw);
		rest *= inv;
		cs.assertBoolean(rest);
	}
	// z = a + b mod 2^32
	static void add(CS& cs, Word& z, const Word& a, const Word& b)
	{
		reduce(cs, z, toLin(a) + toLin(b), 2);
	}
	// the compression function : H is updated by the block M (M[i] is the i-th big endian word of the block)
	static void compress(CS& cs, Word H[8], const Word M[16])
	{
		std::vector<Word> W(64);
		std::vector<T> Wl(64); // W as linear combinations
		for (size_t t = 0; t < 16; t++) {
			W[t] = M[t];
			Wl[t] = toLin(W[t]);
		}
		for (size_t t = 16; t < 64; t++) {
			Word s0, s1;
			sigma(cs, s0, W[t - 15], 7, 18, 3, true);
			sigma(cs, s1, W[t - 2], 17, 19, 10, true);
			reduce(cs, W[t], toLin(s1) + Wl[t - 7] + toLin(s0) + Wl[t - 16], 4);
			Wl[t] = toLin(W[t]);
		}
		Word a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
		T dl = toLin(d), hl = toLin(h), gl = toLin(g), fl = toLin(f), cl = toLin(c), bl = toLin(b);
		const uint32_t *K = getK();
		for (size_t t = 0; t < 64; t++) {
			Word S1, S0, chv, majv;
			sigma(cs, S1, e, 6, 11, 25, false);
			ch(cs, chv, e, f, g);
			sigma(cs, S0, a, 2, 13, 22, false);
			maj(cs, majv, a, b, c);
			// T1 = h + S1 + ch + K + W (5 words), T2 = S0 + maj (2 words)
			const T T1 = hl + toLin(S1) + toLin(chv) + Wl[t] + constWord(K[t]);
			const T T2 = toLin(S0) + toLin(majv);
			Word newE, newA;
			reduce(cs, newE, dl + T1, 6);
			reduce(cs, newA, T1 + T2, 7);
			h = g; hl = gl;
			g = f; gl = fl;
			f = e; fl = toLin(e);
			e = newE;
			d = c; dl = cl;
			c = b; cl = bl;
			b = a; bl = toLin(a);
			a = newA;
		}
		const Word *v[8] = { &a, &b, &c, &d, &e, &f, &g, &h };
		for (size_t i = 0; i < 8; i++) {
			Word z;
			add(cs, z, H[i], *v[i]);
			H[i] = z;
		}
	}
	/*
		allocate the bits of m[0..len) : bits[8 i + j] = the j-th bit (little endian) of m[i]
		8 len constraints
	*/
	static void allocBytes(CS& cs, std::vector<L>& bits, const uint8_t *m, size_t len)
	{
		bits.resize(8 * len);
		for (size_t i = 0; i < len; i++) {
			for (size_t j = 0; j < 8; j++) bits[8 * i + j] = cs.allocBit((m[i] >> j) & 1);
		}
	}
	// the number of the blocks of a message of len bytes
	static size_t getNumBlocks(size_t len) { return (len + 1 + 8 + BLOCK_BYTE - 1) / BLOCK_BYTE; }
	/*
		digest = SHA-256(msg)
		msg[8 i + j] = the j-th bit (little endian) of the i-th byte of the message (they must be boolean)
		digest[8 i + j] = the j-th bit of the i-th byte of the digest
		The padding (which depends only on the length) is put as constants.
	*/
	static void hash(CS& cs, std::vector<L>& digest, const std::vector<L>& msg)
	{
		assert(msg.size() % 8 == 0);
		const size_t len = msg.size() / 8;
		const size_t numBlocks = getNumBlocks(len);
		const size_t total = numBlocks * BLOCK_BYTE;
		const uint64_t bitLen = uint64_t(len) * 8;
		// the j-th bit of the i-th byte of the padded message
		auto getBit = [&](size_t i, size_t j) {
			if (i < len) return T(msg[8 * i + j]);
			uint8_t c = 0;
			if (i == len) {
				c = 0x80;
			} else if (i >= total - 8) {
				c = uint8_t(bitLen >> (8 * (total - 1 - i)));
			}
			return constBit((c >> j) & 1);
		};
		Word H[8];
		setIV(H);
		for (size_t blk = 0; blk < numBlocks; blk++) {
			Word M[16];
			for (size_t w = 0; w < 16; w++) {
				// big endian : the bit k of the word is the bit k % 8 of the byte 3 - k / 8
				for (size_t k = 0; k < 32; k++) M[w][k] = getBit(blk * BLOCK_BYTE + w * 4 + 3 - k / 8, k % 8);
			}
			compress(cs, H, M);
		}
		digest.resize(8 * DIGEST_BYTE);
		for (size_t i = 0; i < DIGEST_BYTE; i++) {
			for (size_t j = 0; j < 8; j++) digest[8 * i + j] = H[i / 4][8 * (3 - i % 4) + j].v;
		}
	}
	/*
		the padded message of m[0..len) in maxBlocks blocks (zeros after the padding)
		return false if it does not fit
	*/
	static bool makePadded(std::vector<uint8_t>& padded, const uint8_t *m, size_t len, size_t maxBlocks)
	{
		const size_t nb = getNumBlocks(len);
		padded.assign(maxBlocks * BLOCK_BYTE, 0);
		if (nb > maxBlocks) return false;
		if (len) memcpy(padded.data(), m, len);
		padded[len] = 0x80;
		const uint64_t bitLen = uint64_t(len) * 8;
		for (size_t i = 0; i < 8; i++) padded[nb * BLOCK_BYTE - 1 - i] = uint8_t(bitLen >> (8 * i));
		return true;
	}
	/*
		digest = SHA-256(the first len bytes of the message) where len is secret (only the bound maxBlocks is public)
		padded : the boolean bits of the padded message of maxBlocks blocks (see makePadded, allocated by allocBytes)
		len : the value of the length (the hint for the witness)
		lenOut : the length as a linear combination
		The following are enforced for the byte B_i of padded, the one-hot eq_i of len and the one-hot e_k of the number of the blocks K :
		- B_len = 0x80,
		- B_i = 0 for i > len except the last 8 bytes of the block K, which are the big endian of 8 len,
		- 64 (K - 1) < len + 9 <= 64 K,
		and the digest is the state after the block K.
		All the maxBlocks blocks are compressed. The cost except the compression is about 10 constraints per byte.
	*/
	static void hashVar(CS& cs, std::vector<L>& digest, L& lenOut, const std::vector<L>& padded, size_t len)
	{
		assert(padded.size() % (8 * BLOCK_BYTE) == 0 && !padded.empty());
		const size_t total = padded.size() / 8;
		const size_t maxBlocks = total / BLOCK_BYTE;
		const size_t nb = getNumBlocks(len);
		// the one-hot of len and that of the number of the blocks
		std::vector<L> eq(total), e(maxBlocks);
		L sumEq, sumE, K;
		lenOut.clear();
		for (size_t i = 0; i < total; i++) {
			eq[i] = cs.allocBit(i == len);
			sumEq += eq[i];
			lenOut.addMul(eq[i], F(uint64_t(i)));
		}
		cs.assertEqual(sumEq, CS::one());
		for (size_t k = 0; k < maxBlocks; k++) {
			e[k] = cs.allocBit(k + 1 == nb);
			sumE += e[k];
			K.addMul(e[k], F(uint64_t(k + 1)));
		}
		cs.assertEqual(sumE, CS::one());
		// 0 <= 64 K - (len + 9) < 64
		{
			L d = K;
			d *= F(uint64_t(BLOCK_BYTE));
			d -= lenOut;
			d -= F(9);
			std::vector<L> bits;
			cs.toBits(bits, d, 6);
		}
		// the bits of len
		size_t lenBits = 0;
		while ((size_t(1) << lenBits) < total) lenBits++;
		std::vector<L> lb;
		cs.toBits(lb, lenOut, lenBits);
		// lenByte[j] = the j-th byte of the big endian of 8 len (64 bits)
		L lenByte[8];
		bool lenByteZero[8];
		for (size_t j = 0; j < 8; j++) {
			lenByteZero[j] = true;
			F pw = 1;
			for (size_t t = 0; t < 8; t++) {
				const size_t pos = 8 * (7 - j) + t; // the bit of 8 len
				if (pos >= 3 && pos - 3 < lenBits) {
					lenByte[j].addMul(lb[pos - 3], pw);
					lenByteZero[j] = false;
				}
				pw += pw;
			}
		}
		// the padding
		L gt; // (i > len) = sum_{j < i} eq_j
		for (size_t i = 0; i < total; i++) {
			L B;
			F pw = 1;
			for (size_t j = 0; j < 8; j++) {
				B.addMul(padded[8 * i + j], pw);
				pw += pw;
			}
			L rhs;
			const size_t r = i % BLOCK_BYTE;
			if (r >= BLOCK_BYTE - 8 && !lenByteZero[r - (BLOCK_BYTE - 8)]) {
				cs.mul(rhs, e[i / BLOCK_BYTE], lenByte[r - (BLOCK_BYTE - 8)]);
			}
			// (gt_i + eq_i) (B_i - 0x80 eq_i - rhs_i) = 0 (rhs_i = 0 at i = len by the condition of K)
			L t = B - rhs;
			t.addMul(eq[i], -F(0x80));
			cs.enforce(gt + eq[i], t, CS::zero());
			gt += eq[i];
		}
		// the compression and the selection of the state
		Word H[8];
		setIV(H);
		L sel[2];
		for (size_t blk = 0; blk < maxBlocks; blk++) {
			Word M[16];
			for (size_t w = 0; w < 16; w++) {
				for (size_t k = 0; k < 32; k++) M[w][k] = T(padded[8 * (blk * BLOCK_BYTE + w * 4 + 3 - k / 8) + k % 8]);
			}
			compress(cs, H, M);
			// the big endian integers of H[0..4) and H[4..8)
			for (size_t h = 0; h < 2; h++) {
				L x;
				F pw = 1;
				for (size_t i = 4; i > 0; ) {
					i--;
					for (size_t k = 0; k < 32; k++) {
						x.addMul(H[4 * h + i][k].v, pw);
						pw += pw;
					}
				}
				L t;
				cs.mul(t, e[blk], x);
				sel[h] += t;
			}
		}
		digest.resize(8 * DIGEST_BYTE);
		for (size_t h = 0; h < 2; h++) {
			std::vector<L> bits;
			cs.toBits(bits, sel[h], 128);
			// the bit t of the integer is the bit t % 8 of the byte 15 - t / 8
			for (size_t t = 0; t < 128; t++) digest[8 * (16 * h + 15 - t / 8) + t % 8] = bits[t];
		}
	}
	/*
		out[0] = the big endian integer of the digest bytes [0, 16), out[1] = that of [16, 32)
		(two elements because a digest does not fit in F)
	*/
	static void pack(L out[2], const std::vector<L>& digest)
	{
		assert(digest.size() == 8 * DIGEST_BYTE);
		for (size_t k = 0; k < 2; k++) {
			out[k].clear();
			F pw = 1;
			for (size_t i = 16; i > 0; ) {
				i--;
				for (size_t j = 0; j < 8; j++) {
					out[k].addMul(digest[8 * (16 * k + i) + j], pw);
					pw += pw;
				}
			}
		}
	}
	// the public input X of the digest h[0..32) (the same packing)
	static void digestToX(std::vector<F>& X, const uint8_t h[DIGEST_BYTE])
	{
		X.resize(2);
		for (size_t k = 0; k < 2; k++) {
			uint8_t le[16];
			for (size_t i = 0; i < 16; i++) le[i] = h[16 * k + 15 - i];
			X[k].setLittleEndianMod(le, sizeof(le));
		}
	}
};

/*
	"I know m of m.size() bytes such that h = SHA-256(m)" for DirectSNARK
	X = digestToX(h) (2 elements), the witness is m.
	The shape depends only on m.size(), which is public.
*/
template<class F>
struct Sha256PreimageCircuitT : Circuit<F> {
	typedef Sha256Gadget<F> Gadget;
	std::vector<uint8_t> m;
	Sha256PreimageCircuitT() {}
	explicit Sha256PreimageCircuitT(size_t len) : m(len) {}
	Sha256PreimageCircuitT(const void *msg, size_t len) { set(msg, len); }
	void set(const void *msg, size_t len)
	{
		const uint8_t *p = static_cast<const uint8_t*>(msg);
		m.assign(p, p + len);
	}
	// h = SHA-256(m) by the native computation
	void getDigest(uint8_t h[32]) const
	{
		cybozu::Sha256 sha;
		sha.digest(h, 32, m.data(), m.size());
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		uint8_t h[32];
		getDigest(h);
		std::vector<F> X;
		Gadget::digestToX(X, h);
		const L x0 = cs.allocInputLin(X[0]);
		const L x1 = cs.allocInputLin(X[1]);
		std::vector<L> msg, digest;
		Gadget::allocBytes(cs, msg, m.data(), m.size());
		Gadget::hash(cs, digest, msg);
		L out[2];
		Gadget::pack(out, digest);
		cs.assertEqual(out[0], x0);
		cs.assertEqual(out[1], x1);
		return true;
	}
};

typedef Sha256PreimageCircuitT<mcl::Fr> Sha256PreimageCircuit;

} // mnova
