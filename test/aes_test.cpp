#include <mzkp/mzkp.hpp>
#include <mzkp/aes.hpp>
#include <mzkp/direct.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>
#include <string>

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef AesGadget<F> Aes;
typedef Aes::T T;

cybozu::XorShift g_rg;

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

std::string toHex(const uint8_t *p, size_t n)
{
	static const char tbl[] = "0123456789abcdef";
	std::string s;
	for (size_t i = 0; i < n; i++) {
		s += tbl[p[i] >> 4];
		s += tbl[p[i] & 15];
	}
	return s;
}

std::vector<uint8_t> fromHex(const std::string& s)
{
	std::vector<uint8_t> v(s.size() / 2);
	for (size_t i = 0; i < v.size(); i++) v[i] = uint8_t(strtol(s.substr(i * 2, 2).c_str(), 0, 16));
	return v;
}

// made by cryptography of Python. The first three are FIPS 197 Appendix C
const struct BlockVec { const char *key, *pt, *ct; } g_blockVec[] = {
	{ "000102030405060708090a0b0c0d0e0f", "00112233445566778899aabbccddeeff", "69c4e0d86a7b0430d8cdb78070b4c55a" },
	{ "000102030405060708090a0b0c0d0e0f1011121314151617", "00112233445566778899aabbccddeeff", "dda97ca4864cdfe06eaf70a0ec0d7191" },
	{ "000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f", "00112233445566778899aabbccddeeff", "8ea2b7ca516745bfeafc49904b496089" },
	{ "00000000000000000000000000000000", "00000000000000000000000000000000", "66e94bd4ef8a2c3b884cfa59ca342b2e" },
	{ "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff", "ffffffffffffffffffffffffffffffff", "d5f93d6d3311cb309f23621b02fbd5e2" },
	{ "d1a5ac9a015fac2ef7b341673635512a", "169b5b823c62b64ca7e5f8456a13c8d5", "d6b8dc49a26d3c70cc9db8ef32546d2c" },
	{ "6ab9f1eb8f7d3388f4f9d586f66e99fd54080df2c446f0e5", "f64551fcd6f07823cb87971cfb914464", "64206414cb99c63ab69311800729f4ae" },
	{ "015f7e6bc5aeaf483724089e9252cc13b50951a6b69412522765cff4d780306e", "3946ca64ff78d93ca61090a437cbb6b3", "5c8997266ad63e6001d486d4f2766874" },
	{ "2f5052c9fd15b19a18c584d013635681", "43bb00d0ce7790a53b91256b370c887b", "f1a8a393e7d4e8db432d412d883add80" },
	{ "94091dd64a21ffe94214bc6d17deeb43873a5cf2f0a71b4b", "ab71fc4c8a1c4d62b9202b36ee7c07dd", "5089c27498e285af5667f8121198aafc" },
	{ "88dbf612972c594a2c2f6dde493ef1c4cd27adba8c36e6ebd00b89ff143aba61", "536c351ae15e5f5e3dc37bcc5dea8ab6", "e30b85fdeae65014a2ea2a1b6c10ff0f" },
};

const struct CtrVec { const char *key, *iv, *pt, *ct; } g_ctrVec[] = {
	{ "4ad0941f5ecee6004bf8e071bdf4abb6", "36710664d61b9295e5425ff00d65fbfa", "", "" },
	{ "584833e7585e9929bab095eb1fb01c1b", "d579f165d6e3669acd0e075cc2e47edf", "30", "b6" },
	{ "13d528e410a2c0766c0ea0aeedf58753", "c138675bd37c7e49318264abf3637942", "f8d5635289df23d34e3ac8e12342e8d0", "f63fc325d47b4d97dc3511114138a2a2" },
	{ "19a5860ffdfdaac50fe0e01009ec39ed", "ed434473ed2c4b2f3be57fb11d26a6df", "15fcbca373ac4001f6fd95867a8a1997e0", "5d5d4cc513af0e6676ca2d2840661b7376" },
	{ "6d64539368f1f99d114f83c3d4334aab", "9cf528d3add1d7e6e5c11eeab98cd5f7", "bd0025031d4a40ca7316715da312db483116de9ad150e22b438734abe4a0ee22bd0025031d4a40ca7316715da312db483116de9ad150e22b438734abe4a0ee22", "cc6755b99689749b57abfc723e1bdb62860ebf7e8dc7863d963c4422002f7701e1b4c03c471ef361a3a4bb63379464e7fa11411a552c915026ae9779af33736e" },
	{ "5032f3e6672ef5dd30101b30e30be588cde676b81b0398b1", "8e1e49cc338ef02971da6df6da034bc9", "0b782d87df1549986ca557aebe092bf96d942ecf45b822b87098f0aa523590070b", "632f0addbec23b766e489418366bd36bc6334a6bfbba59c572d084e5df14e04b09" },
	{ "2552074e276bfa9b7341f46148ef76db1e948544c7e7ed32663398fce4fd9dc3", "6af2d664545f563982ab8a6888137aff", "48a3957a63dc863c2e798264cda54dd033dea96e950d09fca19a309073c2183648a3957a63dc863c2e798264cda54dd033de", "fdcee7c64df560ac32e8d218904b19dbc1329fa95c851c01960b3b702830b05d8b8d38028687809f85696011c9ceb65ce844" },
	{ "4864e0f07408f650dae7f5c19887a2fa", "2be7c151bb790f65b3d23f9ce7755bbe", "d9a07becc191df9fce00e119c344fd6f6290affb613c7c882d9af0d887153a6cd9a07becc191df9fce00e119c344fd6f6290affb613c7c882d9af0d887153a6cd9a07becc191df9fce00e119c344fd6f6290affb613c7c882d9af0d887153a6cd9a07bec", "ed9aa84dd88951dad7f40261e2303d5b3fc0eb5c9adb79fba887bd2945c97f8e4e1db9e4d2fafafbff6f0dce3abe5262e5c5a2dbb9a16f1c343be6abbc605956e3051f4fd6748abd5d1cc456a44c48638332729b81a6ae358f83a876669b69fdcb44e147" },
	{ "000102030405060708090a0b0c0d0e0f", "0000000000000000ffffffffffffffff", "000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000", "39a7ef0a0a5852a8bfd2032344bf941213189a6ae4ab07ae70a3aabd30be99de8f9429444c8f4b3599421235b510df3d" },
	{ "000102030405060708090a0b0c0d0e0f", "ffffffffffffffffffffffffffffffff", "00000000000000000000000000000000000000000000000000000000000000000000000000000000", "3c441f32ce07822364d7a2990e50bb13c6a13b37878f5b826f4f8162a1c8d8797346139595c0b41e" },
};

CYBOZU_TEST_AUTO(native)
{
	// FIPS 197 : the S-box
	const uint8_t *sbox = local::getAesTbl().sbox;
	CYBOZU_TEST_EQUAL(sbox[0x00], 0x63);
	CYBOZU_TEST_EQUAL(sbox[0x01], 0x7c);
	CYBOZU_TEST_EQUAL(sbox[0x53], 0xed);
	CYBOZU_TEST_EQUAL(sbox[0xff], 0x16);
	CYBOZU_TEST_EQUAL(local::aesMul(0x57, 0x83), 0xc1);
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_blockVec); i++) {
		const std::vector<uint8_t> key = fromHex(g_blockVec[i].key), pt = fromHex(g_blockVec[i].pt);
		uint8_t rk[16 * 15], ct[16];
		const size_t rounds = aesKeyExpand(rk, key.data(), key.size());
		CYBOZU_TEST_EQUAL(rounds, key.size() / 4 + 6);
		aesEncryptBlock(ct, pt.data(), rk, rounds);
		CYBOZU_TEST_EQUAL(toHex(ct, 16), g_blockVec[i].ct);
	}
	// FIPS 197 A.1 : the last round key of AES-128
	{
		const std::vector<uint8_t> key = fromHex("2b7e151628aed2a6abf7158809cf4f3c");
		uint8_t rk[16 * 11];
		CYBOZU_TEST_EQUAL(aesKeyExpand(rk, key.data(), 16), 10u);
		CYBOZU_TEST_EQUAL(toHex(rk + 160, 16), "d014f9a8c9ee2589e13f0cc8b6630ca6");
	}
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_ctrVec); i++) {
		const std::vector<uint8_t> key = fromHex(g_ctrVec[i].key), iv = fromHex(g_ctrVec[i].iv), pt = fromHex(g_ctrVec[i].pt);
		std::vector<uint8_t> ct(pt.size()), dec(pt.size());
		CYBOZU_TEST_ASSERT(aesCtr(ct.data(), pt.data(), pt.size(), key.data(), key.size(), iv.data()));
		CYBOZU_TEST_EQUAL(toHex(ct.data(), ct.size()), g_ctrVec[i].ct);
		CYBOZU_TEST_ASSERT(aesCtr(dec.data(), ct.data(), ct.size(), key.data(), key.size(), iv.data()));
		CYBOZU_TEST_ASSERT(dec == pt);
	}
	uint8_t buf[16] = {};
	CYBOZU_TEST_ASSERT(!aesCtr(buf, buf, 16, buf, 15, buf));
	CYBOZU_TEST_EQUAL(aesGetRounds(20), 0u);
}

bool isSat(const ConstraintSystem<F>& cs, R1CSShape<F> *pS = 0)
{
	if (!cs.ok) return false;
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	if (pS) *pS = S;
	std::vector<F> W, X;
	cs.getWitness(W, X);
	const F one = 1;
	return S.isSatZ(W.data(), one, X.data(), 0);
}

CYBOZU_TEST_AUTO(parity)
{
	// all the patterns of n bits (n <= 8) with a constant, and 20 bits at random
	for (size_t n = 0; n <= 20; n++) {
		const size_t num = n <= 8 ? (size_t(1) << n) : 30;
		for (int c = 0; c < 2; c++) {
			uint32_t numCons = 0;
			for (size_t t = 0; t < num; t++) {
				const uint32_t v = n <= 8 ? uint32_t(t) : (t == 0 ? 0 : t == 1 ? 0xfffff : g_rg.get32());
				ConstraintSystem<F> cs(true);
				std::vector<T> terms;
				bool expected = c != 0;
				for (size_t i = 0; i < n; i++) {
					const bool b = (v >> i) & 1;
					terms.push_back(T(cs.allocBit(b)));
					expected = expected != b;
				}
				const uint32_t n0 = cs.numCons();
				const T x = Aes::parity(cs, terms, c != 0);
				CYBOZU_TEST_EQUAL(!x.isZero(), expected);
				CYBOZU_TEST_ASSERT(x.v.value.isZero() || x.v.value.isOne());
				CYBOZU_TEST_ASSERT(isSat(cs));
				if (t == 0) numCons = cs.numCons() - n0;
				CYBOZU_TEST_EQUAL(cs.numCons() - n0, numCons);
			}
			size_t cb = 0;
			while (((n + c) / 2) >> cb) cb++;
			CYBOZU_TEST_EQUAL(numCons, n <= 1 ? 0u : n == 2 ? 1u : uint32_t(1 + cb));
		}
	}
	// the constants in the terms
	{
		ConstraintSystem<F> cs(true);
		std::vector<T> terms;
		terms.push_back(Aes::Gadget::constBit(true));
		terms.push_back(T(cs.allocBit(true)));
		terms.push_back(Aes::Gadget::constBit(true));
		terms.push_back(Aes::Gadget::constBit(false));
		const uint32_t n0 = cs.numCons();
		const T x = Aes::parity(cs, terms, true);
		CYBOZU_TEST_ASSERT(x.isZero()); // 1 ^ 1 ^ 1 ^ 0 ^ 1
		CYBOZU_TEST_EQUAL(cs.numCons(), n0);
		terms.clear();
		terms.push_back(Aes::Gadget::constBit(true));
		const T y = Aes::parity(cs, terms, false);
		CYBOZU_TEST_ASSERT(y.c && !y.isZero());
	}
}

CYBOZU_TEST_AUTO(sboxInv)
{
	const uint8_t *inv = local::getAesTbl().inv;
	R1CSShape<F> S0;
	for (int x = 0; x < 256; x++) {
		CYBOZU_TEST_EQUAL(local::aesMul(uint8_t(x), inv[x]), x ? 1 : 0);
		ConstraintSystem<F> cs(true);
		std::vector<T> xb;
		const uint8_t xv = uint8_t(x);
		Aes::allocBytes(cs, xb, &xv, 1);
		const uint32_t n0 = cs.numCons();
		T z[8];
		Aes::sboxInv(cs, z, xb.data());
		CYBOZU_TEST_EQUAL(cs.numCons() - n0, 52u);
		CYBOZU_TEST_EQUAL(Aes::getByte(z), inv[x]);
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(isSat(cs, &S));
		if (x == 0) {
			S0 = S;
		} else {
			CYBOZU_TEST_ASSERT(S == S0);
		}
		// a constant
		ConstraintSystem<F> cs2(true);
		T cx[8], cz[8];
		Aes::setConstByte(cx, xv);
		Aes::sboxInv(cs2, cz, cx);
		CYBOZU_TEST_EQUAL(cs2.numCons(), 0u);
		CYBOZU_TEST_EQUAL(Aes::getByte(cz), inv[x]);
	}
	/*
		the constraints of sboxInv accept only z = x^-1 :
		for all (x, z), search (e, q, r) which satisfy x(16) z(16) + m(16) q(16) = (1 - e) + 2 r(16), e x = 0, e z = 0 as integers
		(the digits of the both sides are less than 16, so the equality is that of the digits)
	*/
	{
		static const int rBits[15] = { 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 2, 2, 2, 1, 1 };
		int numOk = 0;
		bool digitOk = true; // the digits of the left side are less than 16
		for (int x = 0; x < 256; x++) {
			for (int z = 0; z < 256; z++) {
				bool found = false;
				for (int e = 0; e < 2 && !found; e++) {
					if (e && (x || z)) continue;
					for (int q = 0; q < 128 && !found; q++) {
						int d[15] = {};
						for (int i = 0; i < 8; i++) {
							for (int j = 0; j < 8; j++) d[i + j] += ((x >> i) & 1) * ((z >> j) & 1);
						}
						for (int j = 0; j < 7; j++) {
							if ((q >> j) & 1) {
								d[j]++; d[j + 1]++; d[j + 3]++; d[j + 4]++; d[j + 8]++;
							}
						}
						d[0] -= 1 - e;
						bool ok = true;
						for (int k = 0; k < 15; k++) {
							if (d[k] + 1 >= 16) digitOk = false;
							if (d[k] < 0 || (d[k] & 1) || (d[k] >> 1) >= (1 << rBits[k])) ok = false;
						}
						if (ok) found = true;
					}
				}
				CYBOZU_TEST_EQUAL(found, z == inv[x]);
				if (found) numOk++;
			}
		}
		CYBOZU_TEST_EQUAL(numOk, 256);
		CYBOZU_TEST_ASSERT(digitOk);
	}
}

// the round keys by the gadget
size_t gadgetKeyExpand(ConstraintSystem<F>& cs, std::vector<T>& rk, const std::vector<uint8_t>& key, bool isConst = false)
{
	std::vector<T> kb;
	if (isConst) {
		Aes::setConstBytes(kb, key.data(), key.size());
	} else {
		Aes::allocBytes(cs, kb, key.data(), key.size());
	}
	return Aes::keyExpand(cs, rk, kb.data(), key.size());
}

CYBOZU_TEST_AUTO(block)
{
	R1CSShape<F> S[3];
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_blockVec); i++) {
		const std::vector<uint8_t> key = fromHex(g_blockVec[i].key), pt = fromHex(g_blockVec[i].pt);
		const size_t idx = key.size() / 8 - 2;
		ConstraintSystem<F> cs(true);
		std::vector<T> rk, in;
		const size_t rounds = gadgetKeyExpand(cs, rk, key);
		CYBOZU_TEST_EQUAL(rounds, key.size() / 4 + 6);
		const uint32_t nKey = cs.numCons() - uint32_t(8 * key.size());
		// the round keys
		uint8_t rkv[16 * 15], rkg[16 * 15];
		aesKeyExpand(rkv, key.data(), key.size());
		Aes::getBytes(rkg, rk.data(), 16 * (rounds + 1));
		CYBOZU_TEST_EQUAL_ARRAY(rkg, rkv, 16 * (rounds + 1));
		Aes::allocBytes(cs, in, pt.data(), 16);
		const uint32_t n0 = cs.numCons();
		T out[128];
		Aes::encryptBlock(cs, out, in.data(), rk.data(), rounds);
		const uint32_t nBlock = cs.numCons() - n0;
		uint8_t ct[16];
		Aes::getBytes(ct, out, 16);
		CYBOZU_TEST_EQUAL(toHex(ct, 16), g_blockVec[i].ct);
		R1CSShape<F> T0;
		CYBOZU_TEST_ASSERT(isSat(cs, &T0));
		if (S[idx].numCons == 0) {
			S[idx] = T0;
			printf("AES-%zu : keyExpand %u constraints, encryptBlock %u constraints (the block is not a constant)\n", key.size() * 8, nKey, nBlock);
		} else {
			CYBOZU_TEST_ASSERT(S[idx] == T0);
		}
		// the witness without the shape is the same
		{
			ConstraintSystem<F> cs2(false);
			std::vector<T> rk2, in2;
			gadgetKeyExpand(cs2, rk2, key);
			Aes::allocBytes(cs2, in2, pt.data(), 16);
			T out2[128];
			Aes::encryptBlock(cs2, out2, in2.data(), rk2.data(), rounds);
			CYBOZU_TEST_ASSERT(cs2.ok);
			std::vector<F> W, X, W2, X2;
			cs.getWitness(W, X);
			cs2.getWitness(W2, X2);
			CYBOZU_TEST_ASSERT(W == W2);
		}
		// a constant block (the CTR mode) and a constant key (no constraint)
		{
			ConstraintSystem<F> cs2(true);
			std::vector<T> rk2, in2;
			gadgetKeyExpand(cs2, rk2, key);
			Aes::setConstBytes(in2, pt.data(), 16);
			const uint32_t n1 = cs2.numCons();
			T out2[128];
			Aes::encryptBlock(cs2, out2, in2.data(), rk2.data(), rounds);
			CYBOZU_TEST_EQUAL(cs2.numCons() - n1, nBlock - 128);
			Aes::getBytes(ct, out2, 16);
			CYBOZU_TEST_EQUAL(toHex(ct, 16), g_blockVec[i].ct);
			CYBOZU_TEST_ASSERT(isSat(cs2));
			ConstraintSystem<F> cs3(true);
			std::vector<T> rk3;
			gadgetKeyExpand(cs3, rk3, key, true);
			Aes::encryptBlock(cs3, out2, in2.data(), rk3.data(), rounds);
			CYBOZU_TEST_EQUAL(cs3.numCons(), 0u);
			Aes::getBytes(ct, out2, 16);
			CYBOZU_TEST_EQUAL(toHex(ct, 16), g_blockVec[i].ct);
		}
	}
	// random
	for (int t = 0; t < 10; t++) {
		std::vector<uint8_t> key(16 + 8 * (t % 3)), pt(16);
		for (size_t i = 0; i < key.size(); i++) key[i] = uint8_t(g_rg.get32());
		for (size_t i = 0; i < 16; i++) pt[i] = uint8_t(g_rg.get32());
		ConstraintSystem<F> cs(true);
		std::vector<T> rk, in;
		const size_t rounds = gadgetKeyExpand(cs, rk, key);
		Aes::allocBytes(cs, in, pt.data(), 16);
		T out[128];
		Aes::encryptBlock(cs, out, in.data(), rk.data(), rounds);
		uint8_t ct[16], expected[16], rkv[16 * 15];
		aesKeyExpand(rkv, key.data(), key.size());
		aesEncryptBlock(expected, pt.data(), rkv, rounds);
		Aes::getBytes(ct, out, 16);
		CYBOZU_TEST_EQUAL_ARRAY(ct, expected, 16);
		CYBOZU_TEST_ASSERT(cs.ok);
	}
	std::vector<T> rk;
	ConstraintSystem<F> cs(true);
	CYBOZU_TEST_EQUAL(Aes::keyExpand(cs, rk, 0, 15), 0u);
}

CYBOZU_TEST_AUTO(ctr)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_ctrVec); i++) {
		const std::vector<uint8_t> key = fromHex(g_ctrVec[i].key), iv = fromHex(g_ctrVec[i].iv), pt = fromHex(g_ctrVec[i].pt), ct = fromHex(g_ctrVec[i].ct);
		ConstraintSystem<F> cs(true);
		std::vector<T> rk;
		const size_t rounds = gadgetKeyExpand(cs, rk, key);
		std::vector<L> in, out(8 * pt.size());
		Sha256Gadget<F>::allocBytes(cs, in, pt.data(), pt.size());
		const uint32_t n0 = cs.numCons();
		Aes::ctrXor(cs, out.data(), in.data(), pt.size(), rk.data(), rounds, iv.data());
		std::vector<uint8_t> got(pt.size());
		for (size_t j = 0; j < 8 * pt.size(); j++) {
			if (!out[j].value.isZero()) got[j / 8] |= uint8_t(1 << (j % 8));
		}
		CYBOZU_TEST_ASSERT(got == ct);
		CYBOZU_TEST_ASSERT(isSat(cs));
		printf("AES-%zu-CTR %3zu bytes : %u constraints\n", key.size() * 8, pt.size(), cs.numCons() - n0);
		// the decryption of the second block only
		if (pt.size() > 16) {
			const size_t n = pt.size() - 16 < 16 ? pt.size() - 16 : 16;
			ConstraintSystem<F> cs2(true);
			std::vector<T> rk2;
			gadgetKeyExpand(cs2, rk2, key);
			std::vector<L> in2, out2(8 * n);
			Sha256Gadget<F>::allocBytes(cs2, in2, ct.data() + 16, n);
			Aes::ctrXor(cs2, out2.data(), in2.data(), n, rk2.data(), rounds, iv.data(), 1);
			std::vector<uint8_t> dec(n);
			for (size_t j = 0; j < 8 * n; j++) {
				if (!out2[j].value.isZero()) dec[j / 8] |= uint8_t(1 << (j % 8));
			}
			CYBOZU_TEST_EQUAL_ARRAY(dec.data(), pt.data() + 16, n);
			CYBOZU_TEST_ASSERT(isSat(cs2));
		}
	}
}

/*
	"I know the key and the plaintext such that ct = AES-128-CTR(key, iv, pt)" for DirectSNARK (only for the test)
	X = the blocks of ct as little endian integers (16 bytes for a block). iv is a constant of the circuit
*/
struct CtrCircuit : Circuit<F> {
	uint8_t key[16], iv[16];
	std::vector<uint8_t> pt;
	explicit CtrCircuit(size_t len) : pt(len)
	{
		memset(key, 0, sizeof(key));
		memset(iv, 0, sizeof(iv));
	}
	static void getX(std::vector<F>& X, const std::vector<uint8_t>& ct)
	{
		X.clear();
		for (size_t pos = 0; pos < ct.size(); pos += 16) {
			F x;
			x.setLittleEndianMod(ct.data() + pos, ct.size() - pos < 16 ? ct.size() - pos : 16);
			X.push_back(x);
		}
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		std::vector<uint8_t> ct(pt.size());
		aesCtr(ct.data(), pt.data(), pt.size(), key, 16, iv);
		std::vector<F> X;
		getX(X, ct);
		std::vector<L> x(X.size());
		for (size_t i = 0; i < X.size(); i++) x[i] = cs.allocInputLin(X[i]);
		std::vector<T> kb, rk;
		Aes::allocBytes(cs, kb, key, 16);
		const size_t rounds = Aes::keyExpand(cs, rk, kb.data(), 16);
		std::vector<L> in, out(8 * pt.size());
		Sha256Gadget<F>::allocBytes(cs, in, pt.data(), pt.size());
		Aes::ctrXor(cs, out.data(), in.data(), pt.size(), rk.data(), rounds, iv);
		for (size_t pos = 0; pos < pt.size(); pos += 16) {
			const size_t n = pt.size() - pos < 16 ? pt.size() - pos : 16;
			L sum;
			F pw = 1;
			for (size_t i = 0; i < 8 * n; i++) {
				sum.addMul(out[8 * pos + i], pw);
				pw += pw;
			}
			cs.assertEqual(sum, x[pos / 16]);
		}
		return true;
	}
};

template<class S>
void testSnark(const char *name, const KZGSRS *srs, size_t len)
{
	uint8_t iv[16];
	for (size_t i = 0; i < 16; i++) iv[i] = uint8_t(i * 17 + 1);
	CtrCircuit vc(len);
	memcpy(vc.iv, iv, 16);
	DirectPublicParams pp;
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	CtrCircuit c(len);
	memcpy(c.iv, iv, 16);
	for (size_t i = 0; i < 16; i++) c.key[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < len; i++) c.pt[i] = uint8_t(g_rg.get32());
	// the public parameters do not depend on the key and the plaintext
	{
		DirectPublicParams pp2;
		CYBOZU_TEST_ASSERT(srs ? pp2.setupKZG(c, *srs) : pp2.setup(c));
		CYBOZU_TEST_EQUAL_ARRAY(pp2.digest, pp.digest, 32);
	}
	S snark;
	std::vector<F> X, X2;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
	clk.end();
	std::vector<uint8_t> ct(len);
	aesCtr(ct.data(), c.pt.data(), len, c.key, 16, iv);
	CtrCircuit::getX(X2, ct);
	CYBOZU_TEST_ASSERT(X == X2);
	cybozu::CpuClock vclk;
	vclk.begin();
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, X2));
	vclk.end();
	printf("%s %zu bytes numCons=%u prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, len, pp.numCons(), msec(clk), msec(vclk), snark.getSerializedByteSize());
	for (size_t i = 0; i < X2.size(); i += X2.size() / 4 + 1) {
		std::vector<F> bad = X2;
		bad[i] += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, bad));
	}
}

CYBOZU_TEST_AUTO(snark)
{
#ifdef NDEBUG
	const size_t tbl[] = { 100, 1024 };
#else
	// the large circuit is too slow for -O0 with the sanitizer (make test DEBUG=1)
	const size_t tbl[] = { 100 };
#endif
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		const size_t len = tbl[i];
		testSnark<DirectSNARK>("ctr(IPA)", 0, len);
		CtrCircuit c(len);
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(c));
		KZGSRS srs;
		srs.setupInsecure(pp.keySize(false));
		testSnark<DirectSNARKKZG>("ctr(HyperKZG)", &srs, len);
	}
}
