#pragma once
/**
	@file
	@brief the gadget of Poly1305 (RFC 8439)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	This header is not included by mnova.hpp.

	The key is (r, s) of 16 bytes each (little endian integers), where some bits of r are cleared (the clamp).
	  h = 0, h = (h + (the block of at most 16 bytes with one more byte 1)) r mod p for each block, p = 2^130 - 5
	  tag = (h + s) mod 2^128
	The gadget uses BigNumGadget (limbs of 32 bits) :
	- update : one block of 16 bytes, 315 constraints (the allocation of the bits of the block is not included).
	  h is less than 2^130 (it may not be the canonical one),
	- final : h is asserted to be less than p (the tag depends on the representative) and s is added : 301 constraints.
	The bits are those of little endian bytes (bits[8 i + j] = the j-th bit of the i-th byte), the same as ChaCha20Gadget.
	h is one element of the field (toElem / fromElem) for a state of the IVC.
*/
#include <mnova/bignum.hpp>

namespace mnova {

/*
	tag[16] = Poly1305(key[32], msg[0..len)) by the native computation
*/
inline void poly1305(uint8_t tag[16], const uint8_t key[32], const void *msg, size_t len)
{
	const uint8_t *m = static_cast<const uint8_t*>(msg);
	uint8_t rb[16];
	memcpy(rb, key, 16);
	rb[3] &= 15;
	rb[7] &= 15;
	rb[11] &= 15;
	rb[15] &= 15;
	rb[4] &= 252;
	rb[8] &= 252;
	rb[12] &= 252;
	BigUint r, s, h;
	r.setBytes(rb, 16);
	s.setBytes(key + 16, 16);
	const BigUint p = BigUint::pow2(130) - BigUint(5);
	while (len > 0) {
		const size_t n = len < 16 ? len : 16;
		uint8_t buf[17];
		memcpy(buf, m, n);
		buf[n] = 1;
		BigUint b;
		b.setBytes(buf, n + 1);
		h = ((h + b) * r) % p;
		m += n;
		len -= n;
	}
	(h + s).getBytes(tag, 16);
}

template<class F>
struct Poly1305Gadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	typedef BigNumGadget<F> Big;
	typedef typename Big::Int Int;
	static const size_t W = 32; // the bits of a limb
	static const size_t H_BITS = 130;
	static const size_t R_BITS = 124;
	static const size_t KEY_BYTES = 32;
	static const size_t BLOCK_BYTES = 16;
	static const size_t TAG_BYTES = 16;

	static BigUint getP() { return BigUint::pow2(130) - BigUint(5); }
	// true if the i-th bit of r is cleared by the clamp
	static bool isClamped(size_t i)
	{
		const size_t byte = i / 8, bit = i % 8;
		if ((byte & 3) == 3 && bit >= 4) return true;
		if (byte > 0 && (byte & 3) == 0 && bit < 2) return true;
		return false;
	}
	/*
		r of the boolean values bits[0..128) (the first 16 bytes of the key). The clamped bits are not used.
		4 constraints
	*/
	static void setR(CS& cs, Int& r, const L *bits)
	{
		L b[R_BITS];
		for (size_t i = 0; i < R_BITS; i++) {
			if (!isClamped(i)) b[i] = bits[i];
		}
		Big::fromBits(cs, r, b, R_BITS, W);
	}
	// h = 0
	static void init(Int& h)
	{
		Big::setConst(h, BigUint(), W);
	}
	/*
		h = (h + block) r mod p for the block of numBytes bytes (1 <= numBytes <= 16)
		bits[0..8 numBytes) : the boolean values of the bytes
		315 constraints for 16 bytes (312 for the first block : h is a constant)
	*/
	static bool update(CS& cs, Int& h, const Int& r, const L *bits, size_t numBytes)
	{
		if (numBytes == 0 || numBytes > BLOCK_BYTES) return false;
		std::vector<L> b(bits, bits + 8 * numBytes);
		b.push_back(CS::one());
		Int blk, s, p, t;
		Big::fromBits(cs, blk, b.data(), b.size(), W);
		Big::add(s, h, blk);
		Big::setConst(p, getP(), W);
		if (!Big::mulMod(cs, t, s, r, p, H_BITS)) return false;
		h = t;
		return true;
	}
	/*
		update for the bits of the message of len bytes (the blocks of 16 bytes and the rest)
	*/
	static bool updateBytes(CS& cs, Int& h, const Int& r, const L *bits, size_t len)
	{
		while (len > 0) {
			const size_t n = len < BLOCK_BYTES ? len : BLOCK_BYTES;
			if (!update(cs, h, r, bits, n)) return false;
			bits += 8 * n;
			len -= n;
		}
		return true;
	}
	/*
		tag[0..128) = the bits of (h + s) mod 2^128 for the canonical h (h < p is asserted)
		sBits[0..128) : the boolean values of the last 16 bytes of the key
		301 constraints
	*/
	static bool final(CS& cs, L tag[128], const Int& h, const L *sBits)
	{
		if (!h.c) {
			Int p;
			Big::setConst(p, getP(), W);
			if (!Big::assertLess(cs, h, p)) return false;
		}
		L sum = toElem(h);
		BigUint v = h.getValue();
		F pw = 1;
		for (size_t i = 0; i < 128; i++) {
			sum.addMul(sBits[i], pw);
			if (!sBits[i].value.isZero()) v += BigUint::pow2(i);
			pw += pw;
		}
		// sum = tag + 2^128 k (h + s < 2^131)
		L t;
		pw = 1;
		for (size_t i = 0; i < 131; i++) {
			const L b = cs.allocBit(v.testBit(i));
			if (i < 128) tag[i] = b;
			t.addMul(b, pw);
			pw += pw;
		}
		cs.assertEqual(sum, t);
		return true;
	}
	// h as one element (h < 2^130)
	static L toElem(const Int& h)
	{
		L x;
		F pw = 1;
		const F base = Big::toF(BigUint::pow2(W));
		for (size_t i = 0; i < h.size(); i++) {
			x.addMul(h.v[i], pw);
			pw *= base;
		}
		return x;
	}
	// h of the element x, which is checked to be less than 2^130 : 136 constraints
	static void fromElem(CS& cs, Int& h, const L& x)
	{
		std::vector<L> bits;
		cs.toBits(bits, x, H_BITS);
		Big::fromBits(cs, h, bits.data(), H_BITS, W);
	}
	// the value of 128 bits as bytes
	static void getBytes(uint8_t out[16], const L *bits)
	{
		memset(out, 0, 16);
		for (size_t i = 0; i < 128; i++) {
			if (!bits[i].value.isZero()) out[i / 8] |= uint8_t(1 << (i % 8));
		}
	}
};

} // mnova
