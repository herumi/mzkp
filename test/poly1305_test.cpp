#include <mnova/mnova.hpp>
#include <mnova/poly1305.hpp>
#include <mnova/sha256.hpp>
#include <mnova/direct.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>
#include <string>

using namespace mnova;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef Poly1305Gadget<F> Poly;
typedef Poly::Int Int;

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

// the tags are made by cryptography of Python (the first is RFC 8439 2.5.2, the next seven are the edge cases of RFC 8439 A.3)
const struct Vec { const char *key, *msg, *tag; } g_vec[] = {
	{ "85d6be7857556d337f4452fe42d506a80103808afb0db2fd4abff6af4149f51b", "43727970746f6772617068696320466f72756d2052657365617263682047726f7570", "a8061dc1305136c6c22b8baf0c0127a9" },
	{ "0200000000000000000000000000000000000000000000000000000000000000", "ffffffffffffffffffffffffffffffff", "03000000000000000000000000000000" },
	{ "02000000000000000000000000000000ffffffffffffffffffffffffffffffff", "02000000000000000000000000000000", "03000000000000000000000000000000" },
	{ "0100000000000000000000000000000000000000000000000000000000000000", "fffffffffffffffffffffffffffffffff0ffffffffffffffffffffffffffffff11000000000000000000000000000000", "05000000000000000000000000000000" },
	{ "0100000000000000000000000000000000000000000000000000000000000000", "fffffffffffffffffffffffffffffffffbfefefefefefefefefefefefefefefe01010101010101010101010101010101", "00000000000000000000000000000000" },
	{ "0200000000000000000000000000000000000000000000000000000000000000", "fdffffffffffffffffffffffffffffff", "faffffffffffffffffffffffffffffff" },
	{ "0100000000000000040000000000000000000000000000000000000000000000", "e33594d7505e43b900000000000000003394d7505e4379cd01000000000000000000000000000000000000000000000001000000000000000000000000000000", "14000000000000005500000000000000" },
	{ "0100000000000000040000000000000000000000000000000000000000000000", "e33594d7505e43b900000000000000003394d7505e4379cd010000000000000000000000000000000000000000000000", "13000000000000000000000000000000" },
	{ "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff", "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff", "5efc6a6b51fcec4c787c5075997c95e4" },
	{ "a819408ce5010ca2e09ef59ac3d89f5ff8595d02b524e61bf8afa894a95d594f", "42", "5c9ffd6a8c8500afba859a5d37ff67f6" },
	{ "8174099687a26621f4e2cdd7cc03b3dacedb3fb962255b1aafd033cabe831530", "289e5175e02c788c2d442cfe81d6be", "cd35ce35bc1767f75107d3db20d9b32f" },
	{ "b10253764c8b233fb37542e23401c7b450e5a6f9751f3b5a014f6f67e8bc999d", "a78521e49048b6e0d368d3fba417fc20", "9d2e1a0a5b005a338ac50df5a042cddb" },
	{ "f576104eebeab09651d83acffc77c8b8c6eaa4b767aeab24d7da80f83f51d865", "89da2bd31a5d008c84323c9693f12f09e6", "4548dc2fb671c18e71c7cffafc6fc44a" },
	{ "a4b3504c2769fce9547f6dda310dd8b094d630a044d65f5324d4b37310aab714", "51b5df22eaeaf7a6101b57cfb45084cb98864b1502c6ed1a692da604366a13", "04f748b6c3157824127c731ec9ce85ca" },
	{ "07e7394e0702340d9fd1d777fbbad2804a5188d1dd07ff580f473bd7645ff205", "92253243f3471651d425293dfe382cb9017fe15fc46b1deb79e561f5a38f7242", "829d455fec5512f515238973c1117579" },
	{ "8dfad052fee5c62957d3ebe1752219a02f45634b2c32a6ac408b26ffcedfb7da", "cd682266d91f196c09590f35c003fa8aaf01321dcb8cb675c6bc1d70c5b6822bcd", "a8487b796eb1d567eeebb28ddd11bdb7" },
	{ "1e3f92d0f678eb83b0bf93855d90699d8ae5dfb4ae023bdf352bd8d93f2060b1", "f6bca2ea669a35112ab2a8292f5a88c675cc265e0b7af2e0ae1b9fe080be108ff6bca2ea669a35112ab2a8292f5a88c675cc265e0b7af2e0ae1b9fe080be108f", "f1d3093c9867cde760c70a88d41fd90e" },
	{ "5bda7a9c0fb9e5102411342f9bedf63f37d8835ee6e903e95dd3050fd15af81c", "231cf49d59380f36c61d1a7b53e95b2cc337bb1c13a935a1e81951e22d248c43231cf49d59380f36c61d1a7b53e95b2cc337bb1c13a935a1e81951e22d248c43231cf49d59380f36c61d1a7b53e95b2cc337bb1c13a935a1e81951e22d248c43231cf49d", "966df4659fa69730fd413b9c55a349af" },
	{ "dd9d6e0266d0a3f9adf3748ba973419b373d33434f649276549a1963164e7e49", "7d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a52087d2e1591f4f2dbb0fe599d3078bb6f726551b746f1c73f579b3e323b321a5208", "ba59a12f8acd71077d955eb0a3970c57" },
};

CYBOZU_TEST_AUTO(native)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const std::vector<uint8_t> key = fromHex(g_vec[i].key), msg = fromHex(g_vec[i].msg);
		uint8_t tag[16];
		poly1305(tag, key.data(), msg.data(), msg.size());
		CYBOZU_TEST_EQUAL(toHex(tag, 16), g_vec[i].tag);
	}
	// the tag of the empty message is s
	const std::vector<uint8_t> key = fromHex(g_vec[0].key);
	uint8_t tag[16];
	poly1305(tag, key.data(), 0, 0);
	CYBOZU_TEST_EQUAL_ARRAY(tag, key.data() + 16, 16);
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

// the tag by the gadget (the key and the message are allocated)
bool gadgetTag(uint8_t tag[16], ConstraintSystem<F>& cs, const uint8_t key[32], const uint8_t *msg, size_t len)
{
	std::vector<L> kb, mb;
	Sha256Gadget<F>::allocBytes(cs, kb, key, 32);
	Sha256Gadget<F>::allocBytes(cs, mb, msg, len);
	Int r, h;
	Poly::setR(cs, r, kb.data());
	Poly::init(h);
	if (!Poly::updateBytes(cs, h, r, mb.data(), len)) return false;
	L t[128];
	if (!Poly::final(cs, t, h, kb.data() + 128)) return false;
	Poly::getBytes(tag, t);
	return true;
}

CYBOZU_TEST_AUTO(gadget)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const std::vector<uint8_t> key = fromHex(g_vec[i].key), msg = fromHex(g_vec[i].msg);
		ConstraintSystem<F> cs(true);
		uint8_t tag[16];
		CYBOZU_TEST_ASSERT(gadgetTag(tag, cs, key.data(), msg.data(), msg.size()));
		CYBOZU_TEST_EQUAL(toHex(tag, 16), g_vec[i].tag);
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(isSat(cs, &S));
		// the shape depends only on the length, and the witness without the shape is the same
		{
			std::vector<uint8_t> key2(32), msg2(msg.size());
			for (size_t j = 0; j < 32; j++) key2[j] = uint8_t(g_rg.get32());
			for (size_t j = 0; j < msg2.size(); j++) msg2[j] = uint8_t(g_rg.get32());
			ConstraintSystem<F> cs2(true);
			uint8_t tag2[16], expected[16];
			CYBOZU_TEST_ASSERT(gadgetTag(tag2, cs2, key2.data(), msg2.data(), msg2.size()));
			poly1305(expected, key2.data(), msg2.data(), msg2.size());
			CYBOZU_TEST_EQUAL_ARRAY(tag2, expected, 16);
			R1CSShape<F> S2;
			CYBOZU_TEST_ASSERT(isSat(cs2, &S2));
			CYBOZU_TEST_ASSERT(S == S2);
			ConstraintSystem<F> cs3(false);
			CYBOZU_TEST_ASSERT(gadgetTag(tag2, cs3, key.data(), msg.data(), msg.size()));
			CYBOZU_TEST_ASSERT(cs3.ok);
			CYBOZU_TEST_EQUAL_ARRAY(tag2, tag, 16);
			std::vector<F> W, X, W3, X3;
			cs.getWitness(W, X);
			cs3.getWitness(W3, X3);
			CYBOZU_TEST_ASSERT(W == W3);
		}
	}
	// the empty message
	{
		const std::vector<uint8_t> key = fromHex(g_vec[0].key);
		ConstraintSystem<F> cs(true);
		uint8_t tag[16];
		CYBOZU_TEST_ASSERT(gadgetTag(tag, cs, key.data(), 0, 0));
		CYBOZU_TEST_EQUAL_ARRAY(tag, key.data() + 16, 16);
		CYBOZU_TEST_ASSERT(isSat(cs));
	}
	// the numbers of the constraints
	{
		ConstraintSystem<F> cs(true);
		uint8_t key[32] = {}, msg[16] = {};
		std::vector<L> kb, mb;
		Sha256Gadget<F>::allocBytes(cs, kb, key, 32);
		Sha256Gadget<F>::allocBytes(cs, mb, msg, 16);
		Int r, h;
		uint32_t n0 = cs.numCons();
		Poly::setR(cs, r, kb.data());
		CYBOZU_TEST_EQUAL(cs.numCons() - n0, 4u);
		Poly::init(h);
		n0 = cs.numCons();
		CYBOZU_TEST_ASSERT(Poly::update(cs, h, r, mb.data(), 16));
		const uint32_t first = cs.numCons() - n0;
		n0 = cs.numCons();
		CYBOZU_TEST_ASSERT(Poly::update(cs, h, r, mb.data(), 16));
		const uint32_t second = cs.numCons() - n0;
		n0 = cs.numCons();
		L t[128];
		CYBOZU_TEST_ASSERT(Poly::final(cs, t, h, kb.data() + 128));
		const uint32_t fin = cs.numCons() - n0;
		printf("update %u constraints (the first block %u), final %u constraints\n", second, first, fin);
		CYBOZU_TEST_ASSERT(!Poly::update(cs, h, r, mb.data(), 0));
		CYBOZU_TEST_ASSERT(!Poly::update(cs, h, r, mb.data(), 17));
	}
}

CYBOZU_TEST_AUTO(elem)
{
	// h as an element of a state
	const std::vector<uint8_t> key = fromHex(g_vec[0].key), msg = fromHex(g_vec[0].msg);
	ConstraintSystem<F> cs(true);
	std::vector<L> kb, mb;
	Sha256Gadget<F>::allocBytes(cs, kb, key.data(), 32);
	Sha256Gadget<F>::allocBytes(cs, mb, msg.data(), msg.size());
	Int r, h, h2;
	Poly::setR(cs, r, kb.data());
	Poly::init(h);
	CYBOZU_TEST_ASSERT(Poly::updateBytes(cs, h, r, mb.data(), 32));
	const L x = Poly::toElem(h);
	CYBOZU_TEST_ASSERT(Poly::Big::fromF(x.value) == h.getValue());
	const uint32_t n0 = cs.numCons();
	Poly::fromElem(cs, h2, cs.allocLin(x.value));
	CYBOZU_TEST_EQUAL(cs.numCons() - n0, 136u);
	CYBOZU_TEST_ASSERT(h2.getValue() == h.getValue());
	CYBOZU_TEST_ASSERT(Poly::updateBytes(cs, h2, r, mb.data() + 8 * 32, msg.size() - 32));
	L t[128];
	CYBOZU_TEST_ASSERT(Poly::final(cs, t, h2, kb.data() + 128));
	uint8_t tag[16];
	Poly::getBytes(tag, t);
	CYBOZU_TEST_EQUAL(toHex(tag, 16), g_vec[0].tag);
	CYBOZU_TEST_ASSERT(isSat(cs));
	// an element of more than 130 bits
	{
		ConstraintSystem<F> cs2(true);
		Int t2;
		Poly::fromElem(cs2, t2, cs2.allocLin(Poly::Big::toF(BigUint::pow2(130))));
		CYBOZU_TEST_ASSERT(!cs2.ok);
	}
}

/*
	final rejects h which is not canonical : h + p (less than 2^130) is the same residue and gives another tag
*/
CYBOZU_TEST_AUTO(canonical)
{
	const BigUint p = Poly::getP();
	const BigUint tbl[] = { BigUint(), BigUint(4), p - BigUint(1), p, p + BigUint(4), BigUint::pow2(130) - BigUint(1) };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		ConstraintSystem<F> cs(true);
		uint8_t s[16] = {};
		std::vector<L> sb;
		Sha256Gadget<F>::allocBytes(cs, sb, s, 16);
		Int h;
		Poly::fromElem(cs, h, cs.allocLin(Poly::Big::toF(tbl[i])));
		L t[128];
		CYBOZU_TEST_ASSERT(Poly::final(cs, t, h, sb.data()));
		CYBOZU_TEST_EQUAL(isSat(cs), tbl[i] < p);
		if (tbl[i] < p) {
			uint8_t tag[16], expected[16];
			Poly::getBytes(tag, t);
			tbl[i].getBytes(expected, 16);
			CYBOZU_TEST_EQUAL_ARRAY(tag, expected, 16);
		}
	}
}

/*
	"I know the key such that tag = Poly1305(key, msg)" for DirectSNARK (only for the test)
	X = (the blocks of msg as little endian integers (16 bytes each), tag) ; msg is a multiple of 16 bytes
*/
struct TagCircuit : Circuit<F> {
	uint8_t key[32];
	std::vector<uint8_t> msg;
	explicit TagCircuit(size_t len) : msg(len) { memset(key, 0, sizeof(key)); }
	void getX(std::vector<F>& X) const
	{
		uint8_t tag[16];
		poly1305(tag, key, msg.data(), msg.size());
		X.resize(msg.size() / 16 + 1);
		for (size_t i = 0; i < msg.size() / 16; i++) X[i].setLittleEndianMod(msg.data() + 16 * i, 16);
		X.back().setLittleEndianMod(tag, 16);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		std::vector<F> X;
		getX(X);
		std::vector<L> x(X.size());
		for (size_t i = 0; i < X.size(); i++) x[i] = cs.allocInputLin(X[i]);
		std::vector<L> kb;
		Sha256Gadget<F>::allocBytes(cs, kb, key, 32);
		Int r, h;
		Poly::setR(cs, r, kb.data());
		Poly::init(h);
		for (size_t i = 0; i + 1 < X.size(); i++) {
			std::vector<L> bits;
			cs.toBits(bits, x[i], 128);
			if (!Poly::update(cs, h, r, bits.data(), 16)) return false;
		}
		L t[128];
		if (!Poly::final(cs, t, h, kb.data() + 128)) return false;
		L sum;
		F pw = 1;
		for (size_t i = 0; i < 128; i++) {
			sum.addMul(t[i], pw);
			pw += pw;
		}
		cs.assertEqual(sum, x.back());
		return true;
	}
};

template<class S>
void testSnark(const char *name, const KZGSRS *srs, size_t len)
{
	TagCircuit vc(len);
	DirectPublicParams pp;
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	TagCircuit c(len);
	for (size_t i = 0; i < 32; i++) c.key[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < len; i++) c.msg[i] = uint8_t(g_rg.get32());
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
	printf("%s %zu bytes numCons=%u prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, len, pp.numCons(), msec(clk), msec(vclk), snark.getSerializedByteSize());
	std::vector<F> bad = X;
	bad.back() += 1;
	CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, bad));
	bad = X;
	bad[0] += 1;
	CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, bad));
}

CYBOZU_TEST_AUTO(snark)
{
	const size_t len = 1024;
	testSnark<DirectSNARK>("tag(IPA)", 0, len);
	TagCircuit c(len);
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testSnark<DirectSNARKKZG>("tag(HyperKZG)", &srs, len);
}
