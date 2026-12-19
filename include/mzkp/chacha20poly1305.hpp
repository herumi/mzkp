#pragma once
/**
	@file
	@brief the gadget of the AEAD ChaCha20-Poly1305 (RFC 8439)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	For a key (32 bytes), a nonce (12 bytes), a plaintext and an additional data (aad):
	- the key of Poly1305 is the first 32 bytes of the ChaCha20 block of the counter 0,
	- the ciphertext is the plaintext xor the key stream of ChaCha20 from the counter 1,
	- the tag is Poly1305 of
	    aad | (zeros to a multiple of 16 bytes) | ciphertext | (zeros to a multiple of 16 bytes) | the length of aad | the length of the ciphertext
	  where the lengths are 8 bytes (little endian).
	The lengths are public (the shape of the circuit depends on them).

	The gadget is made of the parts of ChaCha20Gadget and Poly1305Gadget, which can be called separately (e.g. for the steps of the IVC):
	  polyKey:     (r, s) of Poly1305, one ChaCha20 block
	  xorStream:   the ciphertext (or the plaintext), one ChaCha20 block and 512 constraints per 64 bytes
	  updatePad:   Poly1305 of the data padded with zeros
	  updateLen:   Poly1305 of the block of the lengths
	  encrypt / tag
	about 21.8k constraints per 64 bytes of ChaCha20 and 315 constraints per 16 bytes of Poly1305, i.e. about 360 constraints per byte.
	The bits are those of little endian bytes (bits[8 i + j] = the j-th bit of the i-th byte).
*/
#include <mzkp/chacha20.hpp>
#include <mzkp/poly1305.hpp>

namespace mzkp {

// polyKey[32] = the key of Poly1305 for key[32] and nonce[12]
inline void chacha20Poly1305Key(uint8_t polyKey[32], const uint8_t key[32], const uint8_t nonce[12])
{
	uint8_t blk[64];
	chacha20Block(blk, key, 0, nonce);
	memcpy(polyKey, blk, 32);
}

// tag[16] of the ciphertext ct[0..len) and aad[0..aadLen) by the native computation
inline void chacha20Poly1305Tag(uint8_t tag[16], const uint8_t key[32], const uint8_t nonce[12], const void *ct, size_t len, const void *aad, size_t aadLen)
{
	uint8_t pk[32];
	chacha20Poly1305Key(pk, key, nonce);
	// the padded data is a sequence of full blocks, so poly1305() is used for the whole data
	std::vector<uint8_t> m;
	const uint8_t *a = static_cast<const uint8_t*>(aad);
	const uint8_t *c = static_cast<const uint8_t*>(ct);
	m.insert(m.end(), a, a + aadLen);
	m.resize((m.size() + 15) / 16 * 16);
	m.insert(m.end(), c, c + len);
	m.resize((m.size() + 15) / 16 * 16);
	for (size_t i = 0; i < 8; i++) m.push_back(uint8_t(uint64_t(aadLen) >> (8 * i)));
	for (size_t i = 0; i < 8; i++) m.push_back(uint8_t(uint64_t(len) >> (8 * i)));
	poly1305(tag, pk, m.data(), m.size());
}

/*
	ct[0..len), tag[16] = the encryption of pt[0..len) with aad[0..aadLen)
	return false (and nothing is written) if len is larger than (2^32 - 1) 64:
	the counter would wrap around to the block 0, which is the key of Poly1305.
*/
[[nodiscard]] inline bool chacha20Poly1305Encrypt(uint8_t *ct, uint8_t tag[16], const uint8_t key[32], const uint8_t nonce[12], const void *pt, size_t len, const void *aad, size_t aadLen)
{
	if (!chacha20IsValidLen(len, 1)) return false;
	chacha20Xor(ct, static_cast<const uint8_t*>(pt), len, key, nonce, 1);
	chacha20Poly1305Tag(tag, key, nonce, ct, len, aad, aadLen);
	return true;
}

// pt[0..len) = the decryption of ct[0..len). return false (and pt is not written) if the tag is wrong or len is larger than (2^32 - 1) 64
[[nodiscard]] inline bool chacha20Poly1305Decrypt(uint8_t *pt, const uint8_t key[32], const uint8_t nonce[12], const void *ct, size_t len, const uint8_t tag[16], const void *aad, size_t aadLen)
{
	if (!chacha20IsValidLen(len, 1)) return false;
	uint8_t t[16];
	chacha20Poly1305Tag(t, key, nonce, ct, len, aad, aadLen);
	uint8_t d = 0;
	for (size_t i = 0; i < 16; i++) d |= t[i] ^ tag[i];
	if (d) return false;
	chacha20Xor(pt, static_cast<const uint8_t*>(ct), len, key, nonce, 1);
	return true;
}

template<class F>
struct ChaCha20Poly1305Gadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	typedef ChaCha20Gadget<F> ChaCha;
	typedef Poly1305Gadget<F> Poly;
	typedef typename ChaCha::Word Word;
	typedef typename ChaCha::T T;
	typedef typename Poly::Int Int;
	static constexpr size_t KEY_BYTE = 32;
	static constexpr size_t NONCE_BYTE = 12;
	static constexpr size_t TAG_BYTE = 16;

	/*
		the key of Poly1305: r and the bits of s (128 bits) for the key and the nonce
		one ChaCha20 block (the counter 0) and 4 constraints
	*/
	static void polyKey(CS& cs, Int& r, L sBits[128], const Word key[8], const Word nonce[3])
	{
		Word counter, ks[16];
		ChaCha::Gadget::setConst(counter, 0);
		ChaCha::block(cs, ks, key, counter, nonce);
		L bits[256];
		ChaCha::wordsToBits(bits, ks, 8);
		Poly::setR(cs, r, bits);
		for (size_t i = 0; i < 128; i++) sBits[i] = bits[128 + i];
	}
	/*
		out[0..8 len) = in[0..8 len) xor the key stream from the block of the counter (a constant)
		in: the boolean values. The encryption and the decryption are the same (the counter is 1 for the head of the data).
		one ChaCha20 block and 512 constraints per 64 bytes
		return false (and no constraint is added) if the counter would wrap around (chacha20IsValidLen)
	*/
	[[nodiscard]] static bool xorStream(CS& cs, L *out, const L *in, size_t len, const Word key[8], const Word nonce[3], uint32_t counter = 1)
	{
		if (!chacha20IsValidLen(len, counter)) return false;
		for (size_t pos = 0; pos < len; pos += 64) {
			const size_t n = len - pos < 64 ? len - pos : 64;
			Word c, ks[16];
			ChaCha::Gadget::setConst(c, counter++);
			ChaCha::block(cs, ks, key, c, nonce);
			for (size_t i = 0; i < 8 * n; i++) {
				out[8 * pos + i] = ChaCha::Gadget::bitXor(cs, T(in[8 * pos + i]), ks[i / 32][i % 32]).v;
			}
		}
		return true;
	}
	/*
		Poly1305 of the data of len bytes padded with zeros to a multiple of 16 bytes
		315 constraints per 16 bytes
	*/
	static bool updatePad(CS& cs, Int& h, const Int& r, const L *bits, size_t len)
	{
		for (size_t pos = 0; pos < len; pos += 16) {
			const size_t n = len - pos < 16 ? len - pos : 16;
			L b[128]; // the rest is zero
			for (size_t i = 0; i < 8 * n; i++) b[i] = bits[8 * pos + i];
			if (!Poly::update(cs, h, r, b, 16)) return false;
		}
		return true;
	}
	// Poly1305 of the block of the lengths (constants)
	static bool updateLen(CS& cs, Int& h, const Int& r, uint64_t aadLen, uint64_t len)
	{
		L b[128];
		for (size_t i = 0; i < 64; i++) {
			if ((aadLen >> i) & 1) b[i] = CS::one();
			if ((len >> i) & 1) b[64 + i] = CS::one();
		}
		return Poly::update(cs, h, r, b, 16);
	}
	/*
		tag[0..128) for the ciphertext ctBits (len bytes) and aadBits (aadLen bytes)
		one ChaCha20 block, Poly1305 of the padded data and the lengths, and the final of Poly1305
	*/
	static bool tag(CS& cs, L tagBits[128], const Word key[8], const Word nonce[3], const L *ctBits, size_t len, const L *aadBits, size_t aadLen)
	{
		Int r, h;
		L sBits[128];
		polyKey(cs, r, sBits, key, nonce);
		Poly::init(h);
		if (!updatePad(cs, h, r, aadBits, aadLen)) return false;
		if (!updatePad(cs, h, r, ctBits, len)) return false;
		if (!updateLen(cs, h, r, aadLen, len)) return false;
		return Poly::final(cs, tagBits, h, sBits);
	}
	/*
		ctBits[0..8 len), tagBits[0..128) = the encryption of ptBits (len bytes) with aadBits (aadLen bytes)
		The decryption is xorStream of the ciphertext and tag (the caller compares the tag).
	*/
	static bool encrypt(CS& cs, L *ctBits, L tagBits[128], const Word key[8], const Word nonce[3], const L *ptBits, size_t len, const L *aadBits, size_t aadLen)
	{
		if (!xorStream(cs, ctBits, ptBits, len, key, nonce, 1)) return false;
		return tag(cs, tagBits, key, nonce, ctBits, len, aadBits, aadLen);
	}
};

} // mzkp
