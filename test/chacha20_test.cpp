#include <mnova/mnova.hpp>
#include <mnova/chacha20.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>
#include <string>

using namespace mnova;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef ChaCha20Gadget<F> ChaCha;
typedef ChaCha::Word Word;
typedef ChaCha::T T;

cybozu::XorShift g_rg;

// CpuClock counts nanoseconds by CYBOZU_BENCH_CHRONO (the default is the TSC, whose frequency depends on the CPU)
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

// the key streams are made by openssl enc -chacha20 (the first two are those of RFC 8439 2.3.2 and the zero key)
struct Vec {
	const char *key;
	const char *nonce;
	uint32_t counter;
	const char *ks;
};

const Vec g_vec[] = {
	{
		"000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f", "000000090000004a00000000", 1,
		"10f1e7e4d13b5915500fdd1fa32071c4c7d1f4c733c068030422aa9ac3d46c4ed2826446079faa0914c2d705d98b02a2b5129cd1de164eb9cbd083e8a2503c4e"
	},
	{
		"0000000000000000000000000000000000000000000000000000000000000000", "000000000000000000000000", 0,
		"76b8e0ada0f13d90405d6ae55386bd28bdd219b8a08ded1aa836efcc8b770dc7da41597c5157488d7724e03fb8d84a376a43b8f41518a11cc387b669b2ee6586"
	},
	// two blocks (the counters 0xfffffffe and 0xffffffff)
	{
		"8254c329a92850f6d539dd376f4816ee2764517da5e0235514af433164480d7a", "1b16b1df538ba12dc3f97edb", 0xfffffffe,
		"4dca928a4a2cc757a1ededb5dda1a9b76919fa11ef8e04f3db8f95f7c727c4a2475833809e333349451a30a5e8e6175b3cd54d35b03644e707e212d5f8064ba2"
		"7b48d365d1bc6e96dd9766f7ef800e7b6612b7601002981c66b5ba6c56569d186d66fecc79a90f6b2a1aa2eef87f7e46b3844da88745c5b20e03e84d9ef8beeb"
	},
};

CYBOZU_TEST_AUTO(native)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const Vec& v = g_vec[i];
		const std::vector<uint8_t> key = fromHex(v.key), nonce = fromHex(v.nonce), ks = fromHex(v.ks);
		std::vector<uint8_t> zero(ks.size()), out(ks.size());
		chacha20Xor(out.data(), zero.data(), out.size(), key.data(), nonce.data(), v.counter);
		CYBOZU_TEST_EQUAL(toHex(out.data(), out.size()), v.ks);
		uint8_t blk[64];
		chacha20Block(blk, key.data(), v.counter, nonce.data());
		CYBOZU_TEST_EQUAL_ARRAY(blk, ks.data(), 64);
	}
	// RFC 8439 2.4.2
	{
		const char *pt = "Ladies and Gentlemen of the class of '99: If I could offer you only one tip for the future, sunscreen would be it.";
		const size_t n = strlen(pt);
		const std::vector<uint8_t> key = fromHex(g_vec[0].key), nonce = fromHex("000000000000004a00000000");
		std::vector<uint8_t> ct(n), dec(n);
		chacha20Xor(ct.data(), reinterpret_cast<const uint8_t*>(pt), n, key.data(), nonce.data());
		CYBOZU_TEST_EQUAL(toHex(ct.data(), n),
			"6e2e359a2568f98041ba0728dd0d6981e97e7aec1d4360c20a27afccfd9fae0bf91b65c5524733ab8f593dabcd62b3571639d624e65152ab8f530c359f0861d8"
			"07ca0dbf500d6a6156a38e088a22b65e52bc514d16ccf806818ce91ab77937365af90bbf74a35be6b40b8eedf2785e42874d");
		chacha20Xor(dec.data(), ct.data(), n, key.data(), nonce.data());
		CYBOZU_TEST_EQUAL_ARRAY(dec.data(), reinterpret_cast<const uint8_t*>(pt), n);
	}
}

bool isSat(const ConstraintSystem<F>& cs, R1CSShape<F> *pS = 0)
{
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	if (pS) *pS = S;
	std::vector<F> W, X;
	cs.getWitness(W, X);
	const F one = 1;
	return S.isSatZ(W.data(), one, X.data(), 0);
}

CYBOZU_TEST_AUTO(quarterRound)
{
	// RFC 8439 2.1.1
	ConstraintSystem<F> cs(true);
	const uint8_t in[16] = { 0x11, 0x11, 0x11, 0x11, 0x04, 0x03, 0x02, 0x01, 0x43, 0x6f, 0x8d, 0x9b, 0x67, 0x45, 0x23, 0x01 };
	Word w[4];
	ChaCha::allocWords(cs, w, in, 4);
	const size_t n0 = cs.numCons();
	ChaCha::quarterRound(cs, w[0], w[1], w[2], w[3]);
	CYBOZU_TEST_EQUAL(cs.numCons() - n0, 260u);
	const uint32_t expected[4] = { 0xea2a92f4, 0xcb1cf8ce, 0x4581472e, 0x5881c4bb };
	for (size_t i = 0; i < 4; i++) CYBOZU_TEST_EQUAL(ChaCha::Gadget::getValue(w[i]), expected[i]);
	CYBOZU_TEST_ASSERT(isSat(cs));
	// random values
	for (int t = 0; t < 10; t++) {
		ConstraintSystem<F> cs2(true);
		uint8_t b[16];
		uint32_t v[4];
		for (size_t i = 0; i < 16; i++) b[i] = uint8_t(g_rg.get32());
		for (size_t i = 0; i < 4; i++) v[i] = local::chacha20Get32(b + 4 * i);
		if (t == 0) v[0] = v[1] = 0xffffffff; // carry
		if (t == 0) memset(b, 0xff, 8);
		ChaCha::allocWords(cs2, w, b, 4);
		ChaCha::quarterRound(cs2, w[0], w[1], w[2], w[3]);
		local::chacha20QuarterRound(v[0], v[1], v[2], v[3]);
		for (size_t i = 0; i < 4; i++) CYBOZU_TEST_EQUAL(ChaCha::Gadget::getValue(w[i]), v[i]);
		CYBOZU_TEST_ASSERT(isSat(cs2));
	}
}

/*
	the block by the gadget. mode 0 : the counter and the nonce are allocated, 1 : constants, 2 : the counter is a value (toWord)
*/
void gadgetBlock(uint8_t out[64], ConstraintSystem<F>& cs, const uint8_t key[32], uint32_t counter, const uint8_t nonce[12], int mode)
{
	Word k[8], c, n[3], ks[16];
	ChaCha::allocWords(cs, k, key, 8);
	uint8_t cb[4];
	for (size_t i = 0; i < 4; i++) cb[i] = uint8_t(counter >> (8 * i));
	switch (mode) {
	case 0:
		ChaCha::allocWords(cs, &c, cb, 1);
		ChaCha::allocWords(cs, n, nonce, 3);
		break;
	case 1:
		ChaCha::setConstWords(&c, cb, 1);
		ChaCha::setConstWords(n, nonce, 3);
		break;
	default:
		ChaCha::toWord(cs, c, cs.allocLin(F(counter)));
		ChaCha::allocWords(cs, n, nonce, 3);
		break;
	}
	const size_t n0 = cs.numCons();
	ChaCha::block(cs, ks, k, c, n);
	// the first xor of each column is free if the counter and the nonce are constants
	CYBOZU_TEST_EQUAL(cs.numCons() - n0, mode == 1 ? 21200u : 21328u);
	ChaCha::getBytes(out, ks, 16);
}

CYBOZU_TEST_AUTO(block)
{
	R1CSShape<F> S[3];
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const Vec& v = g_vec[i];
		const std::vector<uint8_t> key = fromHex(v.key), nonce = fromHex(v.nonce), ks = fromHex(v.ks);
		for (size_t j = 0; j < ks.size() / 64; j++) {
			for (int mode = 0; mode < 3; mode++) {
				ConstraintSystem<F> cs(true);
				uint8_t out[64];
				gadgetBlock(out, cs, key.data(), v.counter + uint32_t(j), nonce.data(), mode);
				CYBOZU_TEST_EQUAL_ARRAY(out, ks.data() + 64 * j, 64);
				R1CSShape<F> T;
				CYBOZU_TEST_ASSERT(isSat(cs, &T));
				// the shape does not depend on the values (except the constants of mode 1)
				if (mode != 1) {
					if (S[mode].numCons == 0) {
						S[mode] = T;
					} else {
						CYBOZU_TEST_ASSERT(S[mode] == T);
					}
				}
				// the witness made without the shape is the same
				ConstraintSystem<F> cs2(false);
				uint8_t out2[64];
				gadgetBlock(out2, cs2, key.data(), v.counter + uint32_t(j), nonce.data(), mode);
				CYBOZU_TEST_EQUAL_ARRAY(out2, out, 64);
				CYBOZU_TEST_ASSERT(cs2.ok);
				std::vector<F> W, X, W2, X2;
				cs.getWitness(W, X);
				cs2.getWitness(W2, X2);
				CYBOZU_TEST_ASSERT(W == W2);
			}
		}
	}
	printf("block numCons=%u numVars=%u (with the allocation of the key, the counter and the nonce)\n", S[0].numCons, S[0].numVars);
	// random
	for (int t = 0; t < 5; t++) {
		uint8_t key[32], nonce[12], out[64], expected[64];
		for (size_t i = 0; i < 32; i++) key[i] = uint8_t(g_rg.get32());
		for (size_t i = 0; i < 12; i++) nonce[i] = uint8_t(g_rg.get32());
		const uint32_t counter = g_rg.get32();
		ConstraintSystem<F> cs(true);
		gadgetBlock(out, cs, key, counter, nonce, 0);
		chacha20Block(expected, key, counter, nonce);
		CYBOZU_TEST_EQUAL_ARRAY(out, expected, 64);
		CYBOZU_TEST_ASSERT(cs.ok);
	}
	// toWord rejects a value of more than 32 bits
	{
		ConstraintSystem<F> cs(true);
		Word c;
		ChaCha::toWord(cs, c, cs.allocLin(F(uint64_t(1) << 32)));
		CYBOZU_TEST_ASSERT(!cs.ok);
	}
}

/*
	"I know the key and the plaintext such that ct = pt xor (the key stream of the block)" for DirectSNARK
	X = (counter, nonce (96 bits), ct (4 elements of 128 bits)) : the bytes are little endian integers
	It is only for the test (a real circuit also shows something about pt).
*/
struct BlockCircuit : Circuit<F> {
	uint8_t key[32], nonce[12], pt[64];
	uint32_t counter;
	BlockCircuit() : counter(0)
	{
		memset(key, 0, sizeof(key));
		memset(nonce, 0, sizeof(nonce));
		memset(pt, 0, sizeof(pt));
	}
	void getCt(uint8_t ct[64]) const
	{
		uint8_t ks[64];
		chacha20Block(ks, key, counter, nonce);
		for (size_t i = 0; i < 64; i++) ct[i] = pt[i] ^ ks[i];
	}
	static void getX(std::vector<F>& X, uint32_t counter, const uint8_t nonce[12], const uint8_t ct[64])
	{
		X.resize(6);
		X[0] = counter;
		X[1].setLittleEndianMod(nonce, 12);
		for (size_t i = 0; i < 4; i++) X[2 + i].setLittleEndianMod(ct + 16 * i, 16);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		uint8_t ct[64];
		getCt(ct);
		std::vector<F> X;
		getX(X, counter, nonce, ct);
		L x[6];
		for (size_t i = 0; i < 6; i++) x[i] = cs.allocInputLin(X[i]);
		Word k[8], c, n[3], ks[16];
		ChaCha::toWord(cs, c, x[0]);
		std::vector<L> bits;
		cs.toBits(bits, x[1], 96);
		ChaCha::bitsToWords(n, bits.data(), 3);
		ChaCha::allocWords(cs, k, key, 8);
		ChaCha::block(cs, ks, k, c, n);
		std::vector<L> ptBits;
		ChaCha::Gadget::allocBytes(cs, ptBits, pt, 64);
		std::vector<T> in(512), out(512);
		for (size_t i = 0; i < 512; i++) in[i] = T(ptBits[i]);
		ChaCha::xorKeyStream(cs, out.data(), in.data(), ks, 512);
		for (size_t i = 0; i < 4; i++) {
			L sum;
			F pw = 1;
			for (size_t j = 0; j < 128; j++) {
				sum.addMul(out[128 * i + j].v, pw);
				pw += pw;
			}
			cs.assertEqual(sum, x[2 + i]);
		}
		return true;
	}
};

template<class S>
void testSnark(const char *name, const KZGSRS *srs)
{
	BlockCircuit vc;
	DirectPublicParams vpp;
	if (srs) {
		CYBOZU_TEST_ASSERT(vpp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(vpp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, vpp));
	BlockCircuit c;
	for (size_t i = 0; i < 32; i++) c.key[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < 12; i++) c.nonce[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < 64; i++) c.pt[i] = uint8_t(g_rg.get32());
	c.counter = 0xfffffff0;
	S snark;
	std::vector<F> X;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(snark.prove(vpp, pk, c, &X));
	clk.end();
	// the public inputs are made from the ciphertext of the native code
	uint8_t ct[64];
	chacha20Xor(ct, c.pt, 64, c.key, c.nonce, c.counter);
	std::vector<F> X2;
	BlockCircuit::getX(X2, c.counter, c.nonce, ct);
	CYBOZU_TEST_ASSERT(X == X2);
	cybozu::CpuClock vclk;
	vclk.begin();
	CYBOZU_TEST_ASSERT(snark.verify(vk, vpp, X2));
	vclk.end();
	printf("%s numCons=%u numVars=%u prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, vpp.numCons(), vpp.numVars(), msec(clk), msec(vclk), snark.getSerializedByteSize());
	for (size_t i = 0; i < X2.size(); i++) {
		std::vector<F> bad = X2;
		bad[i] += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, vpp, bad));
	}
}

CYBOZU_TEST_AUTO(snark)
{
	testSnark<DirectSNARK>("block(IPA)", 0);
	BlockCircuit c;
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testSnark<DirectSNARKKZG>("block(HyperKZG)", &srs);
}
