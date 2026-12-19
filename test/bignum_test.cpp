#include <mzkp/mzkp.hpp>
#include <mzkp/bignum.hpp>
#include <mzkp/direct.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef BigNumGadget<F> Big;
typedef Big::Int Int;

cybozu::XorShift g_rg;

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
}

// a random integer less than 2^bits
BigUint randBits(size_t bits)
{
	BigUint x;
	for (size_t i = 0; i < bits; i += 32) x = (x << 32) + BigUint(g_rg.get32());
	return x.lowBits(bits);
}

BigUint setBit(const BigUint& x, size_t pos)
{
	return x.testBit(pos) ? x : x + Big::pow2(pos);
}

BigUint flipBit(const BigUint& x, size_t pos)
{
	if (Big::testBit(x, pos)) return x - Big::pow2(pos);
	return x + Big::pow2(pos);
}

BigUint fromHex(const char *s)
{
	BigUint x;
	CYBOZU_TEST_ASSERT(x.setStr(s));
	return x;
}

// the matrices are also checked if cs records them. A wrong witness is detected by cs.ok without them, which is much faster.
bool isSat(const ConstraintSystem<F>& cs)
{
	if (!cs.ok) return false;
	if (!cs.recordShape) return true;
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	std::vector<F> W, X;
	cs.getWitness(W, X);
	const F one = 1;
	return S.isSatZ(W.data(), one, X.data(), 0);
}

// the modulus : a constant or an allocated integer
void makeMod(ConstraintSystem<F>& cs, Int& m, const BigUint& v, size_t bits, size_t w, bool isConst)
{
	if (isConst) {
		Big::setConst(m, v, w);
	} else {
		Big::alloc(cs, m, v, bits, w);
	}
}

CYBOZU_TEST_AUTO(BigUint)
{
	// the values are computed by Python
	const BigUint x = fromHex("f123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef");
	const BigUint y = fromHex("fedcba9876543210fedcba98765432100f");
	CYBOZU_TEST_EQUAL((x * y).getStr(), "f010e8ef9c66c6321369bb802f402a6354d2b63236c3d97547c2b63236c3d97547c2b63236c3d97546a0bc31894c02332347e9a0f6729e0101");
	CYBOZU_TEST_EQUAL((x / y).getStr(), "f236db6db6db6db4c5a0a72f0539782ad5d7a987172314");
	CYBOZU_TEST_EQUAL((x % y).getStr(), "24bbac2f5ed04f3d88b3ab04c7c3377fc3");
	CYBOZU_TEST_EQUAL((x + y).getStr(), "f123456789abcdef0123456789abcdef0123456789abceeddddddddddddddeedddddddddddddddfe");
	CYBOZU_TEST_EQUAL((x - y).getStr(), "f123456789abcdef0123456789abcdef0123456789abccf02468acf13579bcf02468acf13579bde0");
	CYBOZU_TEST_EQUAL((x << 37).getStr(), "1e2468acf13579bde02468acf13579bde02468acf13579bde02468acf13579bde02468acf13579bde000000000");
	CYBOZU_TEST_EQUAL((x >> 37).getStr(), "7891a2b3c4d5e6f78091a2b3c4d5e6f78091a2b3c4d5e6f78091a2b3c4d5e6f78091a2b");
	CYBOZU_TEST_EQUAL(x.bitLen(), 320u);
	CYBOZU_TEST_EQUAL(BigUint().bitLen(), 0u);
	CYBOZU_TEST_EQUAL(BigUint(1).bitLen(), 1u);
	CYBOZU_TEST_EQUAL(BigUint::pow2(64).getStr(), "10000000000000000");
	CYBOZU_TEST_ASSERT((y - x).isZero());
	CYBOZU_TEST_ASSERT(x.lowBits(36) == fromHex("789abcdef"));
	CYBOZU_TEST_ASSERT(x.lowBits(1000) == x);
	// x = q y + r, r < y
	const size_t tbl[] = { 1, 31, 32, 33, 63, 64, 65, 96, 130, 256, 1000, 2048, 4096 };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		for (size_t j = 0; j < CYBOZU_NUM_OF_ARRAY(tbl); j++) {
			for (int t = 0; t < 20; t++) {
				BigUint a = randBits(tbl[i]), b = randBits(tbl[j]);
				if (t == 0) a = Big::pow2(tbl[i]) - 1;
				if (t == 1) b = Big::pow2(tbl[j]) - 1;
				if (t == 2) b = Big::pow2(tbl[j] - 1);
				if (t == 3) {
					// the top limbs are the same (the correction of the quotient)
					b = setBit(b, tbl[j] - 1);
					a = (b << 64) + Big::pow2(64) - 1;
				}
				if (b.isZero()) b = 1;
				BigUint q, r;
				CYBOZU_TEST_ASSERT(BigUint::divMod(&q, r, a, b));
				CYBOZU_TEST_ASSERT(r < b);
				CYBOZU_TEST_ASSERT(q * b + r == a);
				CYBOZU_TEST_ASSERT((a + b) - b == a);
				CYBOZU_TEST_ASSERT(((a << 77) >> 77) == a);
			}
		}
	}
	BigUint q, r;
	CYBOZU_TEST_ASSERT(!BigUint::divMod(&q, r, x, BigUint()));
	// the field
	F f = -1;
#if MZKP_CURVE == 1
	CYBOZU_TEST_EQUAL((Big::fromF(f) + 1).getStr(), "30644e72e131a029b85045b68181585d2833e84879b9709143e1f593f0000001");
#elif MZKP_CURVE == 3
	CYBOZU_TEST_EQUAL((Big::fromF(f) + 1).getStr(), "73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001");
#else
	CYBOZU_TEST_EQUAL((Big::fromF(f) + 1).getStr(), "240026400f3d82b2e42de125b00158405b710818ac000007e0042f008e3e00000000001080046200000000000000000d");
#endif
	CYBOZU_TEST_EQUAL(Big::toF(Big::fromF(f)), f);
}

CYBOZU_TEST_AUTO(basic)
{
	ConstraintSystem<F> cs(true);
	Int x, y, z;
	const BigUint v = fromHex("123456789abcdef0fedcba9876543210ff");
	Big::setConst(x, v, 32);
	CYBOZU_TEST_EQUAL(x.size(), 5u);
	CYBOZU_TEST_ASSERT(x.getValue() == v);
	CYBOZU_TEST_ASSERT(x.c);
	Big::alloc(cs, y, v, 136, 32);
	CYBOZU_TEST_EQUAL(y.size(), 5u);
	CYBOZU_TEST_ASSERT(y.getValue() == v);
	CYBOZU_TEST_EQUAL(cs.numCons(), 136u + 5u);
	CYBOZU_TEST_EQUAL(y.bits.size(), 136u);
	CYBOZU_TEST_ASSERT(y.isNormalized());
	// only the lower bits are used
	Big::alloc(cs, z, v, 100, 32);
	CYBOZU_TEST_ASSERT(z.getValue() == v.lowBits(100));
	Big::add(z, x, y);
	CYBOZU_TEST_ASSERT(z.getValue() == v * 2);
	CYBOZU_TEST_ASSERT(!z.c);
	CYBOZU_TEST_ASSERT(!z.isNormalized());
	CYBOZU_TEST_ASSERT(z.maxVal == v + Big::pow2(136) - 1);
	// the limbs given as values
	{
		ConstraintSystem<F> cs2(true);
		L limbs[5];
		for (size_t i = 0; i < 5; i++) limbs[i] = cs2.allocLin(y.v[i].value);
		Int t;
		Big::fromLimbs(cs2, t, limbs, 5, 136, 32);
		CYBOZU_TEST_ASSERT(t.getValue() == v);
		CYBOZU_TEST_ASSERT(isSat(cs2));
		// the last limb is 8 bits
		ConstraintSystem<F> cs3(true);
		for (size_t i = 0; i < 5; i++) limbs[i] = cs3.allocLin(i == 4 ? F(256) : y.v[i].value);
		Big::fromLimbs(cs3, t, limbs, 5, 136, 32);
		CYBOZU_TEST_ASSERT(!isSat(cs3));
	}
	CYBOZU_TEST_ASSERT(isSat(cs));
}

void testMulMod(size_t bits, size_t w, bool isConst)
{
	uint32_t numCons = 0;
	for (int t = 0; t < 4; t++) {
		BigUint vm = setBit(setBit(randBits(bits), bits - 1), 0);
		BigUint va = randBits(bits), vb = randBits(bits);
		if (t == 1) va = BigUint();
		if (t == 2) {
			va = Big::pow2(bits) - 1;
			vb = va;
			if (!isConst) vm = Big::pow2(bits - 1); // the smallest modulus
		}
		ConstraintSystem<F> cs(true);
		Int a, b, m, r;
		Big::alloc(cs, a, va, bits, w);
		Big::alloc(cs, b, vb, bits, w);
		makeMod(cs, m, vm, bits, w, isConst);
		const uint32_t n0 = cs.numCons();
		CYBOZU_TEST_ASSERT(Big::mulMod(cs, r, a, b, m));
		const uint32_t n = cs.numCons() - n0;
		if (numCons == 0) numCons = n;
		CYBOZU_TEST_EQUAL(n, numCons);
		CYBOZU_TEST_ASSERT(r.getValue() == (va * vb) % vm);
		CYBOZU_TEST_ASSERT(isSat(cs));
		// the square
		Int r2;
		CYBOZU_TEST_ASSERT(Big::mulMod(cs, r2, a, a, m));
		CYBOZU_TEST_ASSERT(r2.getValue() == (va * va) % vm);
		// (a + b) r mod m without the reduction of a + b
		Int s, r3;
		Big::add(s, a, b);
		CYBOZU_TEST_ASSERT(Big::mulMod(cs, r3, s, r, m));
		CYBOZU_TEST_ASSERT(r3.getValue() == ((va + vb) * r.getValue()) % vm);
		CYBOZU_TEST_ASSERT(isSat(cs));
		// the witness without the shape is the same
		{
			ConstraintSystem<F> cs2(false);
			Int a2, b2, m2, t2;
			Big::alloc(cs2, a2, va, bits, w);
			Big::alloc(cs2, b2, vb, bits, w);
			makeMod(cs2, m2, vm, bits, w, isConst);
			CYBOZU_TEST_ASSERT(Big::mulMod(cs2, t2, a2, b2, m2));
			CYBOZU_TEST_ASSERT(cs2.ok);
			CYBOZU_TEST_ASSERT(t2.getValue() == r.getValue());
		}
		// wrong remainders
		const BigUint vr = (va * vb) % vm;
		for (int k = 0; k < 4; k++) {
			BigUint bad = vr;
			switch (k) {
			case 0: bad += 1; break;
			case 1: bad = flipBit(vr, bits - 2); break;
			case 2: bad = flipBit(vr, w); break;
			default: bad = vr + vm; break; // the same residue : accepted if it is less than 2^bits and the quotient is not negative
			}
			if (bad >= Big::pow2(bits)) continue;
			ConstraintSystem<F> cs2(false);
			Int a2, b2, m2, r4;
			Big::alloc(cs2, a2, va, bits, w);
			Big::alloc(cs2, b2, vb, bits, w);
			makeMod(cs2, m2, vm, bits, w, isConst);
			Big::alloc(cs2, r4, bad, bits, w);
			CYBOZU_TEST_ASSERT(Big::assertMulMod(cs2, a2, b2, m2, r4));
			const bool expected = k == 3 && va * vb >= bad;
			CYBOZU_TEST_EQUAL(isSat(cs2), expected);
		}
	}
	printf("mulMod %4zu bits w=%3zu %s modulus : %u constraints\n", bits, w, isConst ? "const" : "var  ", numCons);
}

CYBOZU_TEST_AUTO(mulMod)
{
	const size_t bitsTbl[] = { 130, 256, 2048 };
	const size_t wTbl[] = { 16, 32, 64, 100 };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(bitsTbl); i++) {
		for (size_t j = 0; j < CYBOZU_NUM_OF_ARRAY(wTbl); j++) {
			testMulMod(bitsTbl[i], wTbl[j], true);
			testMulMod(bitsTbl[i], wTbl[j], false);
		}
	}
	// too large limbs for the field
	{
		ConstraintSystem<F> cs(true);
		Int a, m, r;
		const size_t w = F::getBitSize() / 2 + 1; // 2 w bits do not fit in the field
		Big::alloc(cs, a, 1, 2048, w);
		Big::alloc(cs, m, 1, 2048, w);
		CYBOZU_TEST_ASSERT(!Big::mulMod(cs, r, a, a, m));
	}
	// a forged quotient is not possible : a b = r mod p of the field with small values is not a b = r mod m
	{
		ConstraintSystem<F> cs(true);
		Int a, b, m, r;
		Big::alloc(cs, a, 3, 64, 32);
		Big::alloc(cs, b, 5, 64, 32);
		Big::alloc(cs, m, 7, 64, 32);
		Big::alloc(cs, r, 2, 64, 32); // 15 mod 7 = 1
		CYBOZU_TEST_ASSERT(Big::assertMulMod(cs, a, b, m, r));
		CYBOZU_TEST_ASSERT(!isSat(cs));
	}
}

CYBOZU_TEST_AUTO(assertLess)
{
	const size_t bits = 130, w = 32;
	const BigUint p = Big::pow2(130) - 5;
	for (int isConst = 0; isConst < 2; isConst++) {
		const BigUint tbl[] = { 0, 1, p - 1, p, p + 1, Big::pow2(130) - 1, Big::pow2(32), Big::pow2(96) - 1, randBits(129), p - Big::pow2(64) };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
			ConstraintSystem<F> cs(true);
			Int a, m;
			Big::alloc(cs, a, tbl[i], bits, w);
			makeMod(cs, m, p, bits, w, isConst != 0);
			const uint32_t n0 = cs.numCons();
			CYBOZU_TEST_ASSERT(Big::assertLess(cs, a, m));
			if (i == 0 && isConst) printf("assertLess %zu bits w=%zu : %u constraints\n", bits, w, cs.numCons() - n0);
			CYBOZU_TEST_EQUAL(isSat(cs), tbl[i] < p);
		}
	}
	// random
	for (int t = 0; t < 30; t++) {
		const BigUint va = randBits(96), vm = (t % 3) == 0 ? va : randBits(96);
		ConstraintSystem<F> cs(true);
		Int a, m;
		Big::alloc(cs, a, va, 96, 24);
		Big::alloc(cs, m, vm, 96, 24);
		CYBOZU_TEST_ASSERT(Big::assertLess(cs, a, m));
		CYBOZU_TEST_EQUAL(isSat(cs), va < vm);
	}
	// not normalized
	{
		ConstraintSystem<F> cs(true);
		Int a, m, s;
		Big::alloc(cs, a, 1, 64, 32);
		Big::alloc(cs, m, 5, 64, 32);
		Big::add(s, a, a);
		CYBOZU_TEST_ASSERT(!Big::assertLess(cs, s, m));
	}
	/*
		the width of the limb: the largest one is (the bit size of F) - 2.
		For w = (the bit size of F) - 1, m - a - 1 < 0 wraps around to a value less than 2^w and a = 2^w - 1 < 5 is satisfied.
	*/
	{
		const size_t bitSize = F::getBitSize();
		for (int isConst = 0; isConst < 2; isConst++) {
			for (size_t w = bitSize - 3; w < bitSize; w++) {
				const BigUint tbl[] = { 0, 4, 5, 6, Big::pow2(w - 1), Big::pow2(w) - 2, Big::pow2(w) - 1 };
				for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
					ConstraintSystem<F> cs(true);
					Int a, m;
					Big::alloc(cs, a, tbl[i], w, w);
					makeMod(cs, m, 5, w, w, isConst != 0);
					CYBOZU_TEST_ASSERT(isSat(cs));
					const bool b = Big::assertLess(cs, a, m);
					CYBOZU_TEST_EQUAL(b, w + 2 <= bitSize);
					if (b) CYBOZU_TEST_EQUAL(isSat(cs), tbl[i] < 5);
				}
			}
		}
		// two limbs of the largest width
		const size_t w = bitSize - 2;
		const BigUint vm = Big::pow2(w) + 3;
		const BigUint tbl[] = { 0, Big::pow2(w) - 1, Big::pow2(w), vm - 1, vm, vm + 1, Big::pow2(2 * w) - 1 };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
			ConstraintSystem<F> cs(true);
			Int a, m;
			Big::alloc(cs, a, tbl[i], 2 * w, w);
			Big::alloc(cs, m, vm, 2 * w, w);
			CYBOZU_TEST_ASSERT(Big::assertLess(cs, a, m));
			CYBOZU_TEST_EQUAL(isSat(cs), tbl[i] < vm);
		}
	}
}

/*
	Poly1305 (RFC 8439 2.5) by the gadget : the tag of msg for the key (r, s)
	h = (h + block) r mod (2^130 - 5) for each block, tag = (h + s) mod 2^128 for the canonical h
*/
void poly1305(uint8_t tag[16], ConstraintSystem<F>& cs, const uint8_t key[32], const uint8_t *msg, size_t len, size_t w)
{
	const size_t bits = 130;
	Int p, r, h;
	Big::setConst(p, Big::pow2(130) - 5, w);
	// r with the clamp : the cleared bits are constants
	{
		std::vector<L> rb(128);
		for (size_t i = 0; i < 128; i++) {
			const size_t byte = i / 8, bit = i % 8;
			bool clear = false;
			if ((byte == 3 || byte == 7 || byte == 11 || byte == 15) && bit >= 4) clear = true;
			if ((byte == 4 || byte == 8 || byte == 12) && bit < 2) clear = true;
			if (clear) {
				rb[i] = L();
			} else {
				rb[i] = cs.allocBit((key[byte] >> bit) & 1);
			}
		}
		Big::fromBits(cs, r, rb.data(), 124, w);
	}
	Big::setConst(h, 0, w);
	const size_t numBlocks = (len + 15) / 16;
	for (size_t i = 0; i < numBlocks; i++) {
		const size_t n = len - 16 * i < 16 ? len - 16 * i : 16;
		// the block with the bit 1 after the bytes
		std::vector<L> mb(8 * n + 1);
		for (size_t j = 0; j < 8 * n; j++) mb[j] = cs.allocBit((msg[16 * i + j / 8] >> (j % 8)) & 1);
		mb[8 * n] = ConstraintSystem<F>::one();
		Int blk, s;
		Big::fromBits(cs, blk, mb.data(), mb.size(), w);
		Big::add(s, h, blk);
		Int t;
		CYBOZU_TEST_ASSERT(Big::mulMod(cs, t, s, r, p, bits));
		h = t;
	}
	CYBOZU_TEST_ASSERT(Big::assertLess(cs, h, p));
	// tag = (h + s) mod 2^128
	L sum;
	F pw = 1;
	BigUint v = h.getValue();
	for (size_t i = 0; i < 130; i++) {
		sum.addMul(h.bits[i], pw);
		if (i < 128) {
			const bool b = (key[16 + i / 8] >> (i % 8)) & 1;
			sum.addMul(cs.allocBit(b), pw);
			if (b) v += Big::pow2(i);
		}
		pw += pw;
	}
	// sum = t + 2^128 k (k < 8)
	L t2;
	pw = 1;
	memset(tag, 0, 16);
	for (size_t i = 0; i < 131; i++) {
		const bool b = Big::testBit(v, i);
		t2.addMul(cs.allocBit(b), pw);
		if (i < 128 && b) tag[i / 8] |= uint8_t(1 << (i % 8));
		pw += pw;
	}
	cs.assertEqual(sum, t2);
}

CYBOZU_TEST_AUTO(poly1305)
{
	// RFC 8439 2.5.2
	const uint8_t key[32] = {
		0x85, 0xd6, 0xbe, 0x78, 0x57, 0x55, 0x6d, 0x33, 0x7f, 0x44, 0x52, 0xfe, 0x42, 0xd5, 0x06, 0xa8,
		0x01, 0x03, 0x80, 0x8a, 0xfb, 0x0d, 0xb2, 0xfd, 0x4a, 0xbf, 0xf6, 0xaf, 0x41, 0x49, 0xf5, 0x1b,
	};
	const char *msg = "Cryptographic Forum Research Group";
	const uint8_t expected[16] = { 0xa8, 0x06, 0x1d, 0xc1, 0x30, 0x51, 0x36, 0xc6, 0xc2, 0x2b, 0x8b, 0xaf, 0x0c, 0x01, 0x27, 0xa9 };
	const size_t wTbl[] = { 26, 32, 44, 65 };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(wTbl); i++) {
		ConstraintSystem<F> cs(true);
		uint8_t tag[16];
		poly1305(tag, cs, key, reinterpret_cast<const uint8_t*>(msg), strlen(msg), wTbl[i]);
		CYBOZU_TEST_EQUAL_ARRAY(tag, expected, 16);
		CYBOZU_TEST_ASSERT(isSat(cs));
		const uint32_t n3 = cs.numCons();
		// one more full block
		ConstraintSystem<F> cs2(true);
		const std::string m2 = std::string(msg) + "0123456789abcdef";
		poly1305(tag, cs2, key, reinterpret_cast<const uint8_t*>(m2.data()), m2.size(), wTbl[i]);
		CYBOZU_TEST_ASSERT(isSat(cs2));
		printf("poly1305 w=%zu : %u constraints for 34 bytes, %u per full block (with 128 for the bits of the block)\n", wTbl[i], n3, cs2.numCons() - n3);
	}
}

const char *g_rsaN = "b97c4413839303cbf3dec874d37dcc8ac9ea545b96552e39808e95c486a5b4c882b0a5602f3954de502a593af51e4a2bf185e8c7d2384274e0f25f5d2a2e3f6b1e4da90e697e9ded48d66179d7e2fe5e2d7d37de00faeff78f19865b675b5e693315b487ea4b431ce9d779c8fcb499d851b4817fe2954bf9e4618f6e91ecf3b40f2878897141d029c21265bd09b32906b1d757bdc5d976a15e197fb8aac27dad202feef7b0e7f6a8e7109c695a16b4176116f3b735b7c02eede6c5bc88b257ae11e5f63fa8a451b12e00dcc947368db244776001b12edeba90af579879b5f4c4df55c32d18a6bd12be2623df3f6f6554b3ffd6bd2992d8b4e395df510bb6c617";
const char *g_rsaS = "a0f6e15b59f0a946debbfa0c0e8f4833d1f37be0ba22d79898a34bc2d620ec95023aaa61dda92887a05d5957f510f0448244ab2236a8b31b5e48fcc5c378e0df04cafcb79772f283fd0c22795d150a28219f40ba4ea9994411faed7717040370f34351b64a21a485a7f6e4645872ed6ca286c0c36df4dfcd3740a4e696114f1074d5ac0056f8a50c1c2e4ec20f8365eb644f879fbf9971f16b5b4ac41224ed662b06a4d49ba8daafdcf70bb67d97b52467972e3b6f9c862d7d846c0a0a58ef9e30c503b72c9169b187807f3cd707b773fc681921019558380850ed4f8d8601611fe6c7d8f06acd4b35731c025899718551f57fd7a681848395bedc963cd86d70";
const char *g_rsaEM = "1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff003031300d060960864801650304020105000420261c06481f8d190941f4e8e2c9b6b04208ea2f375254e1f27a3b7c4b4d489ae1";

/*
	"I know a signature s such that s^65537 = em mod n" (RSA-2048)
	X = (the limbs of n, the limbs of em) : em is the padded hash of the message (PKCS #1 v1.5)
*/
struct RsaCircuit : Circuit<F> {
	static const size_t BITS = 2048;
	size_t w;
	BigUint n, s, em;
	explicit RsaCircuit(size_t _w = 32) : w(_w) {}
	size_t numLimbs() const { return (BITS + w - 1) / w; }
	void getX(std::vector<F>& X) const
	{
		ConstraintSystem<F> cs(false);
		Int a, b;
		Big::setConst(a, n, w, numLimbs());
		Big::setConst(b, em, w, numLimbs());
		X.clear();
		for (size_t i = 0; i < numLimbs(); i++) X.push_back(a.v[i].value);
		for (size_t i = 0; i < numLimbs(); i++) X.push_back(b.v[i].value);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		std::vector<F> X;
		getX(X);
		std::vector<L> x(X.size());
		for (size_t i = 0; i < X.size(); i++) x[i] = cs.allocInputLin(X[i]);
		const size_t nl = numLimbs();
		Int N, EM, S;
		Big::fromLimbs(cs, N, x.data(), nl, BITS, w);
		Big::fromLimbs(cs, EM, x.data() + nl, nl, BITS, w);
		Big::alloc(cs, S, s, BITS, w);
		return Big::assertPowMod(cs, S, 65537, N, EM);
	}
};

CYBOZU_TEST_AUTO(rsa)
{
	const BigUint n = fromHex(g_rsaN), s = fromHex(g_rsaS), em = fromHex(g_rsaEM);
	const size_t wTbl[] = { 16, 24, 32, 48, 64, 100 };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(wTbl); i++) {
		RsaCircuit c(wTbl[i]);
		c.n = n;
		c.s = s;
		c.em = em;
		ConstraintSystem<F> cs(true);
		CYBOZU_TEST_ASSERT(c.synthesize(cs));
		CYBOZU_TEST_ASSERT(isSat(cs));
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(cs.getShape(S));
		printf("rsa2048 w=%3zu : %u constraints, %u variables, nnz A %zu B %zu C %zu\n", wTbl[i], S.numCons, S.numVars, S.A.nnz(), S.B.nnz(), S.C.nnz());
		if (i != 2) continue;
		// a wrong signature, a wrong hash, another exponent
		for (int k = 0; k < 3; k++) {
			RsaCircuit bad = c;
			if (k == 0) bad.s += 1;
			if (k == 1) bad.em += 1;
			ConstraintSystem<F> cs2(false);
			if (k == 2) {
				Int N, EM, Sg;
				Big::alloc(cs2, N, n, 2048, 32);
				Big::alloc(cs2, EM, em, 2048, 32);
				Big::alloc(cs2, Sg, s, 2048, 32);
				CYBOZU_TEST_ASSERT(Big::assertPowMod(cs2, Sg, 65539, N, EM));
			} else {
				CYBOZU_TEST_ASSERT(bad.synthesize(cs2));
			}
			CYBOZU_TEST_ASSERT(!isSat(cs2));
		}
	}
	// small exponents
	{
		const BigUint m = fromHex("fffffffffffffffffffffffffffffffeffffffffffffffff"), a = randBits(190);
		const int eTbl[] = { 2, 3, 5, 17, 255 };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(eTbl); i++) {
			BigUint r = 1;
			for (int j = 0; j < eTbl[i]; j++) r = (r * a) % m;
			ConstraintSystem<F> cs(true);
			Int A, M, R;
			Big::alloc(cs, A, a, 192, 32);
			Big::setConst(M, m, 32);
			Big::alloc(cs, R, r, 192, 32);
			CYBOZU_TEST_ASSERT(Big::assertPowMod(cs, A, eTbl[i], M, R));
			CYBOZU_TEST_ASSERT(isSat(cs));
		}
		ConstraintSystem<F> cs(true);
		Int A, M;
		Big::alloc(cs, A, a, 192, 32);
		Big::setConst(M, m, 32);
		CYBOZU_TEST_ASSERT(!Big::assertPowMod(cs, A, 1, M, A));
	}
}

template<class S>
void testSnark(const char *name, const KZGSRS *srs, size_t w)
{
	RsaCircuit vc(w);
	DirectPublicParams pp;
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	RsaCircuit c(w);
	c.n = fromHex(g_rsaN);
	c.s = fromHex(g_rsaS);
	c.em = fromHex(g_rsaEM);
	S snark;
	std::vector<F> X, X2;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
	clk.end();
	c.getX(X2);
	CYBOZU_TEST_ASSERT(X == X2);
	cybozu::CpuClock vclk;
	vclk.begin();
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, X));
	vclk.end();
	printf("%s w=%zu numCons=%u prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, w, pp.numCons(), msec(clk), msec(vclk), snark.getSerializedByteSize());
	X[X.size() - 1] += 1;
	CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, X));
	// a wrong signature
	c.s += 1;
	S bad;
	CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, c));
}

CYBOZU_TEST_AUTO(snark)
{
	const size_t wTbl[] = { 32, 64 };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(wTbl); i++) {
		testSnark<DirectSNARK>("rsa2048(IPA)", 0, wTbl[i]);
		RsaCircuit c(wTbl[i]);
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(c));
		KZGSRS srs;
		srs.setupInsecure(pp.keySize(false));
		testSnark<DirectSNARKKZG>("rsa2048(HyperKZG)", &srs, wTbl[i]);
	}
}
