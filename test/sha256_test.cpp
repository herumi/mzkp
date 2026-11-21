#include <mnova/mnova.hpp>
#include <mnova/sha256.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO // CpuClock counts nanoseconds (the default is the TSC, whose frequency depends on the CPU)
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>

using namespace mnova;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef Sha256Gadget<F> Gadget;

cybozu::XorShift g_rg;

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

void setRandMsg(std::vector<uint8_t>& m, size_t len)
{
	m.resize(len);
	for (size_t i = 0; i < len; i++) m[i] = uint8_t(g_rg.get32());
}

// the digest computed by the gadget
void gadgetDigest(uint8_t h[32], ConstraintSystem<F>& cs, const std::vector<uint8_t>& m)
{
	std::vector<L> msg, digest;
	Gadget::allocBytes(cs, msg, m.data(), m.size());
	Gadget::hash(cs, digest, msg);
	CYBOZU_TEST_EQUAL(digest.size(), 256u);
	for (size_t i = 0; i < 32; i++) {
		uint8_t c = 0;
		for (size_t j = 0; j < 8; j++) {
			const F& v = digest[8 * i + j].value;
			CYBOZU_TEST_ASSERT(v.isZero() || v.isOne());
			if (v.isOne()) c |= uint8_t(1 << j);
		}
		h[i] = c;
	}
}

CYBOZU_TEST_AUTO(vector)
{
	// SHA-256("abc")
	const uint8_t expected[32] = {
		0xba, 0x78, 0x16, 0xbf, 0x8f, 0x01, 0xcf, 0xea, 0x41, 0x41, 0x40, 0xde, 0x5d, 0xae, 0x22, 0x23,
		0xb0, 0x03, 0x61, 0xa3, 0x96, 0x17, 0x7a, 0x9c, 0xb4, 0x10, 0xff, 0x61, 0xf2, 0x00, 0x15, 0xad,
	};
	const std::vector<uint8_t> m = { 'a', 'b', 'c' };
	for (int mode = 0; mode < 2; mode++) {
		ConstraintSystem<F> cs(mode == 0);
		uint8_t h[32];
		gadgetDigest(h, cs, m);
		CYBOZU_TEST_ASSERT(cs.ok);
		CYBOZU_TEST_EQUAL_ARRAY(h, expected, 32);
	}
	// the empty message
	{
		const uint8_t e0[4] = { 0xe3, 0xb0, 0xc4, 0x42 };
		ConstraintSystem<F> cs(true);
		uint8_t h[32];
		gadgetDigest(h, cs, std::vector<uint8_t>());
		CYBOZU_TEST_ASSERT(cs.ok);
		CYBOZU_TEST_EQUAL_ARRAY(h, e0, 4);
	}
}

// the gadget against cybozu::Sha256 around the block boundaries, and the number of the constraints
CYBOZU_TEST_AUTO(gadget)
{
	const size_t tbl[] = { 0, 1, 3, 31, 32, 55, 56, 63, 64, 65, 119, 120, 200 };
	uint32_t cons55 = 0, cons119 = 0;
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		const size_t len = tbl[ti];
		std::vector<uint8_t> m;
		setRandMsg(m, len);
		uint8_t expected[32];
		cybozu::Sha256().digest(expected, 32, m.data(), m.size());
		uint32_t numCons[2], numVars[2];
		for (int mode = 0; mode < 2; mode++) {
			// mode 1 : only the values (the prover). The same constraints and variables must be made.
			ConstraintSystem<F> cs(mode == 0);
			uint8_t h[32];
			gadgetDigest(h, cs, m);
			CYBOZU_TEST_ASSERT(cs.ok);
			CYBOZU_TEST_EQUAL_ARRAY(h, expected, 32);
			numCons[mode] = cs.numCons();
			numVars[mode] = cs.numVars();
		}
		CYBOZU_TEST_EQUAL(numCons[0], numCons[1]);
		CYBOZU_TEST_EQUAL(numVars[0], numVars[1]);
		CYBOZU_TEST_EQUAL(Gadget::getNumBlocks(len), (len + 9 + 63) / 64);
		printf("len %3zu blocks %zu cons %u vars %u\n", len, Gadget::getNumBlocks(len), numCons[0], numVars[0]);
		if (len == 55) cons55 = numCons[0];
		if (len == 119) cons119 = numCons[0];
	}
	// 64 bytes more of the message = one block more
	printf("constraints per block %u (incl. 512 for the bits of the message)\n", cons119 - cons55);
}

// the shape and the witness of the circuit
CYBOZU_TEST_AUTO(circuit)
{
	const size_t tbl[] = { 0, 3, 55, 56, 100 };
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		const size_t len = tbl[ti];
		Sha256PreimageCircuit c;
		setRandMsg(c.m, len);
		ConstraintSystem<F> cs(true);
		CYBOZU_TEST_ASSERT(c.synthesize(cs));
		CYBOZU_TEST_ASSERT(cs.ok);
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(cs.getShape(S));
		std::vector<F> W, X;
		cs.getWitness(W, X);
		CYBOZU_TEST_EQUAL(X.size(), 2u);
		uint8_t h[32];
		c.getDigest(h);
		std::vector<F> X2;
		Gadget::digestToX(X2, h);
		CYBOZU_TEST_ASSERT(X == X2);
		const F one = 1;
		CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), one, X.data(), 0));
		// the shape depends only on the length
		{
			Sha256PreimageCircuit c2;
			setRandMsg(c2.m, len);
			ConstraintSystem<F> cs2(true);
			CYBOZU_TEST_ASSERT(c2.synthesize(cs2));
			R1CSShape<F> S2;
			CYBOZU_TEST_ASSERT(cs2.getShape(S2));
			CYBOZU_TEST_ASSERT(S2 == S);
			Sha256PreimageCircuit c3(len); // zeros
			ConstraintSystem<F> cs3(true);
			CYBOZU_TEST_ASSERT(c3.synthesize(cs3));
			R1CSShape<F> S3;
			CYBOZU_TEST_ASSERT(cs3.getShape(S3));
			CYBOZU_TEST_ASSERT(S3 == S);
			// the witness made without the shape is the same
			ConstraintSystem<F> cs4(false);
			CYBOZU_TEST_ASSERT(c.synthesize(cs4));
			std::vector<F> W4, X4;
			cs4.getWitness(W4, X4);
			CYBOZU_TEST_ASSERT(W4 == W);
			CYBOZU_TEST_ASSERT(X4 == X);
			// the witness of another message does not satisfy with this digest
			if (len > 0) {
				std::vector<F> Wo, Xo;
				cs2.getWitness(Wo, Xo);
				CYBOZU_TEST_ASSERT(S.isSatZ(Wo.data(), one, Xo.data(), 0));
				CYBOZU_TEST_ASSERT(!S.isSatZ(Wo.data(), one, X.data(), 0));
			}
		}
		// a wrong digest
		for (size_t k = 0; k < 2; k++) {
			std::vector<F> Xb = X;
			Xb[k] += 1;
			CYBOZU_TEST_ASSERT(!S.isSatZ(W.data(), one, Xb.data(), 0));
		}
		// a tampered witness (any variable)
		for (size_t i = 0; i < W.size(); i += W.size() / 97 + 1) {
			std::vector<F> Wb = W;
			Wb[i] += 1;
			CYBOZU_TEST_ASSERT(!S.isSatZ(Wb.data(), one, X.data(), 0));
		}
		// a non boolean bit of the message : the bits are the first variables
		if (len > 0) {
			std::vector<F> Wb = W;
			Wb[0] = 2;
			CYBOZU_TEST_ASSERT(!S.isSatZ(Wb.data(), one, X.data(), 0));
		}
	}
	// a different length gives a different shape
	{
		R1CSShape<F> S[2];
		for (int i = 0; i < 2; i++) {
			Sha256PreimageCircuit c(3 + i);
			ConstraintSystem<F> cs(true);
			CYBOZU_TEST_ASSERT(c.synthesize(cs));
			CYBOZU_TEST_ASSERT(cs.getShape(S[i]));
		}
		CYBOZU_TEST_ASSERT(!(S[0] == S[1]));
	}
}

template<class DS>
void testSnark(const char *name, const DirectPublicParams& pp, const Sha256PreimageCircuit& c)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp));
	DS ds;
	std::vector<F> X;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, c, &X));
	clk.end();
	const double tProve = msec(clk);
	// the verifier makes X from the digest only
	uint8_t h[32];
	c.getDigest(h);
	std::vector<F> Xv;
	Gadget::digestToX(Xv, h);
	CYBOZU_TEST_ASSERT(X == Xv);
	clk.clear();
	clk.begin();
	const bool ok = ds.verify(vk, pp, Xv);
	clk.end();
	CYBOZU_TEST_ASSERT(ok);
	printf("%-10s len %3zu : numCons %u prove %.1f msec verify %.2f msec proof %zu bytes\n", name, c.m.size(), pp.numCons(), tProve, msec(clk), ds.getSerializedByteSize());
	h[31] ^= 1;
	Gadget::digestToX(Xv, h);
	CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, Xv));
	h[31] ^= 1;
	h[0] ^= 0x80;
	Gadget::digestToX(Xv, h);
	CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, Xv));
}

CYBOZU_TEST_AUTO(snark)
{
	const size_t tbl[] = { 32, 100 }; // 1 block and 2 blocks
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		Sha256PreimageCircuit c;
		setRandMsg(c.m, tbl[ti]);
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(c));
		testSnark<DirectSNARK>("IPA", pp, c);
		KZGSRS srs;
		srs.setupInsecure(pp.keySize(false));
		DirectPublicParams ppk;
		CYBOZU_TEST_ASSERT(ppk.setupKZG(c, srs));
		testSnark<DirectSNARKKZGc2>("HyperKZGc2", ppk, c);
		testSnark<DirectSNARKKZGc1>("HyperKZGc1", ppk, c);
		// the public parameters of another length do not verify
		{
			Sha256PreimageCircuit c2;
			setRandMsg(c2.m, tbl[ti] + 1);
			DirectPublicParams pp2;
			CYBOZU_TEST_ASSERT(pp2.setup(c2));
			DirectSNARK::ProverKey pk, pk2;
			DirectSNARK::VerifierKey vk, vk2;
			CYBOZU_TEST_ASSERT(DirectSNARK::setup(pk, vk, pp));
			CYBOZU_TEST_ASSERT(DirectSNARK::setup(pk2, vk2, pp2));
			DirectSNARK ds;
			std::vector<F> X;
			CYBOZU_TEST_ASSERT(ds.prove(pp, pk, c, &X));
			CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
			CYBOZU_TEST_ASSERT(!ds.verify(vk2, pp2, X));
		}
	}
}
