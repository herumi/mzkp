#pragma once
/**
	@file
	@brief the gadget of ChaCha20 (RFC 8439)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The state is 16 words (32 bits):
	  constants (4 words) | key (8 words) | counter (1 word) | nonce (3 words)
	and the key stream of one block (64 bytes) is (the state after 20 rounds) + (the initial state).
	The words and the bits of Sha256Gadget are used (a word is 32 bits, little endian):
	- the rotations are free,
	- xor: 32 constraints, the addition mod 2^32: 33 constraints,
	- the quarter round (4 additions and 4 xors): 260 constraints.
	One block is 80 quarter rounds and 16 additions: 21,328 constraints
	(21,200 if the counter and the nonce are constants: the first xor of each column is free).

	The bytes are little endian in ChaCha20, so the bits of the bytes made by Sha256Gadget::allocBytes
	(bits[8 i + j] = the j-th bit of the i-th byte) are the bits of the words as they are: the b-th bit of the w-th word is bits[32 w + b].
*/
#include <mzkp/sha256.hpp>

namespace mzkp {

namespace local {

inline uint32_t chacha20Rotl(uint32_t x, int r) { return (x << r) | (x >> (32 - r)); }

inline void chacha20QuarterRound(uint32_t& a, uint32_t& b, uint32_t& c, uint32_t& d)
{
	a += b; d ^= a; d = chacha20Rotl(d, 16);
	c += d; b ^= c; b = chacha20Rotl(b, 12);
	a += b; d ^= a; d = chacha20Rotl(d, 8);
	c += d; b ^= c; b = chacha20Rotl(b, 7);
}

inline uint32_t chacha20Get32(const uint8_t *p)
{
	return uint32_t(p[0]) | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16) | (uint32_t(p[3]) << 24);
}

} // mzkp::local

// "expand 32-byte k"
inline const uint32_t *chacha20GetConst()
{
	static const uint32_t C[4] = { 0x61707865, 0x3320646e, 0x79622d32, 0x6b206574 };
	return C;
}

// the indices of the quarter rounds of a double round (the columns and the diagonals)
inline const uint8_t (*chacha20GetRoundTbl())[4]
{
	static const uint8_t tbl[8][4] = {
		{ 0, 4, 8, 12 }, { 1, 5, 9, 13 }, { 2, 6, 10, 14 }, { 3, 7, 11, 15 },
		{ 0, 5, 10, 15 }, { 1, 6, 11, 12 }, { 2, 7, 8, 13 }, { 3, 4, 9, 14 },
	};
	return tbl;
}

/*
	the block function of ChaCha20 (native) for the words
	out[16] = the words of the key stream
*/
inline void chacha20BlockWords(uint32_t out[16], const uint32_t key[8], uint32_t counter, const uint32_t nonce[3])
{
	uint32_t s[16], x[16];
	for (size_t i = 0; i < 4; i++) s[i] = chacha20GetConst()[i];
	for (size_t i = 0; i < 8; i++) s[4 + i] = key[i];
	s[12] = counter;
	for (size_t i = 0; i < 3; i++) s[13 + i] = nonce[i];
	memcpy(x, s, sizeof(x));
	const uint8_t (*tbl)[4] = chacha20GetRoundTbl();
	for (size_t r = 0; r < 10; r++) {
		for (size_t i = 0; i < 8; i++) {
			local::chacha20QuarterRound(x[tbl[i][0]], x[tbl[i][1]], x[tbl[i][2]], x[tbl[i][3]]);
		}
	}
	for (size_t i = 0; i < 16; i++) out[i] = x[i] + s[i];
}

// out[64] = the key stream of the block for key[32], counter, nonce[12]
inline void chacha20Block(uint8_t out[64], const uint8_t key[32], uint32_t counter, const uint8_t nonce[12])
{
	uint32_t k[8], n[3], o[16];
	for (size_t i = 0; i < 8; i++) k[i] = local::chacha20Get32(key + 4 * i);
	for (size_t i = 0; i < 3; i++) n[i] = local::chacha20Get32(nonce + 4 * i);
	chacha20BlockWords(o, k, counter, n);
	for (size_t i = 0; i < 16; i++) {
		for (size_t j = 0; j < 4; j++) out[4 * i + j] = uint8_t(o[i] >> (8 * j));
	}
}

/*
	true if the key stream of len bytes from the block counter does not wrap around the 32-bit counter,
	i.e. the number of the blocks is at most 2^32 - counter.
	For the AEAD (counter = 1, the block 0 is reserved for the key of Poly1305) it is len <= (2^32 - 1) 64 of RFC 8439.
	It is always true for counter = 1 if size_t is 32 bits.
*/
inline bool chacha20IsValidLen(size_t len, uint32_t counter = 1)
{
	const uint64_t numBlocks = uint64_t(len) / 64 + (len % 64 != 0);
	return numBlocks <= (uint64_t(1) << 32) - counter;
}

/*
	out[0..len) = in[0..len) xor the key stream from the block counter (the encryption and the decryption)
	The counter is 32 bits and wraps around (RFC 8439 uses at most 2^32 blocks).
	This function does not check it: see chacha20IsValidLen.
*/
inline void chacha20Xor(uint8_t *out, const uint8_t *in, size_t len, const uint8_t key[32], const uint8_t nonce[12], uint32_t counter = 1)
{
	uint8_t ks[64];
	while (len > 0) {
		chacha20Block(ks, key, counter++, nonce);
		const size_t n = len < 64 ? len : 64;
		for (size_t i = 0; i < n; i++) out[i] = in[i] ^ ks[i];
		out += n;
		in += n;
		len -= n;
	}
}

template<class F>
struct ChaCha20Gadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	typedef Sha256Gadget<F> Gadget;
	typedef typename Gadget::T T;
	typedef typename Gadget::Word Word;
	static constexpr size_t KEY_BYTE = 32;
	static constexpr size_t NONCE_BYTE = 12;
	static constexpr size_t BLOCK_BYTE = 64;
	static constexpr size_t KEY_WORDS = 8;
	static constexpr size_t NONCE_WORDS = 3;
	static constexpr size_t BLOCK_WORDS = 16;

	// z = x <<< r
	static void rotl(Word& z, const Word& x, size_t r)
	{
		Gadget::rotr(z, x, 32 - r);
	}
	// z = a xor b (z may be a or b)
	static void xorWord(CS& cs, Word& z, const Word& a, const Word& b)
	{
		for (size_t i = 0; i < 32; i++) z[i] = Gadget::bitXor(cs, a[i], b[i]);
	}
	// 260 constraints
	static void quarterRound(CS& cs, Word& a, Word& b, Word& c, Word& d)
	{
		static const size_t rot[4] = { 16, 12, 8, 7 };
		for (size_t i = 0; i < 4; i++) {
			Word& x = (i & 1) ? c : a; // x += y
			Word& y = (i & 1) ? d : b;
			Word& z = (i & 1) ? b : d; // z = (z ^ x) <<< rot
			Word t;
			Gadget::add(cs, t, x, y);
			x = t;
			xorWord(cs, t, z, x);
			rotl(z, t, rot[i]);
		}
	}
	// the 20 rounds
	static void permute(CS& cs, Word x[BLOCK_WORDS])
	{
		const uint8_t (*tbl)[4] = chacha20GetRoundTbl();
		for (size_t r = 0; r < 10; r++) {
			for (size_t i = 0; i < 8; i++) {
				quarterRound(cs, x[tbl[i][0]], x[tbl[i][1]], x[tbl[i][2]], x[tbl[i][3]]);
			}
		}
	}
	/*
		out[16] = the words of the key stream of the block for key[8], counter and nonce[3]
		21,328 constraints (21,200 if the counter and the nonce are constants)
	*/
	static void block(CS& cs, Word out[BLOCK_WORDS], const Word key[KEY_WORDS], const Word& counter, const Word nonce[NONCE_WORDS])
	{
		Word s[BLOCK_WORDS], x[BLOCK_WORDS];
		for (size_t i = 0; i < 4; i++) Gadget::setConst(s[i], chacha20GetConst()[i]);
		for (size_t i = 0; i < KEY_WORDS; i++) s[4 + i] = key[i];
		s[12] = counter;
		for (size_t i = 0; i < NONCE_WORDS; i++) s[13 + i] = nonce[i];
		for (size_t i = 0; i < BLOCK_WORDS; i++) x[i] = s[i];
		permute(cs, x);
		for (size_t i = 0; i < BLOCK_WORDS; i++) Gadget::add(cs, out[i], x[i], s[i]);
	}
	// the words of the bits: the b-th bit of w[i] is bits[32 i + b] (the bits of little endian bytes)
	static void bitsToWords(Word *w, const L *bits, size_t numWords)
	{
		for (size_t i = 0; i < numWords; i++) {
			for (size_t b = 0; b < 32; b++) w[i][b] = T(bits[32 * i + b]);
		}
	}
	static void wordsToBits(L *bits, const Word *w, size_t numWords)
	{
		for (size_t i = 0; i < numWords; i++) {
			for (size_t b = 0; b < 32; b++) bits[32 * i + b] = w[i][b].v;
		}
	}
	// allocate the words of the bytes m[0..4 numWords): 32 numWords constraints
	static void allocWords(CS& cs, Word *w, const uint8_t *m, size_t numWords)
	{
		std::vector<L> bits;
		Gadget::allocBytes(cs, bits, m, 4 * numWords);
		bitsToWords(w, bits.data(), numWords);
	}
	// the constant words of the bytes
	static void setConstWords(Word *w, const uint8_t *m, size_t numWords)
	{
		for (size_t i = 0; i < numWords; i++) Gadget::setConst(w[i], local::chacha20Get32(m + 4 * i));
	}
	// the words of a 32-bit value x (33 constraints): for a counter in a state or a public input
	static void toWord(CS& cs, Word& w, const L& x)
	{
		std::vector<L> bits;
		cs.toBits(bits, x, 32);
		for (size_t b = 0; b < 32; b++) w[b] = T(bits[b]);
	}
	/*
		out[i] = in[i] xor (the i-th bit of the key stream ks[16]) for i < numBits <= 512
		in, out: the bits of little endian bytes (bits[8 i + j] = the j-th bit of the i-th byte)
		numBits constraints (0 for the constant bits of in)
	*/
	static void xorKeyStream(CS& cs, T *out, const T *in, const Word ks[BLOCK_WORDS], size_t numBits)
	{
		assert(numBits <= 32 * BLOCK_WORDS);
		for (size_t i = 0; i < numBits; i++) out[i] = Gadget::bitXor(cs, in[i], ks[i / 32][i % 32]);
	}
	// the value of the words as bytes
	static void getBytes(uint8_t *out, const Word *w, size_t numWords)
	{
		for (size_t i = 0; i < numWords; i++) {
			const uint32_t v = Gadget::getValue(w[i]);
			for (size_t j = 0; j < 4; j++) out[4 * i + j] = uint8_t(v >> (8 * j));
		}
	}
};

} // mzkp
