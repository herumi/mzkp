#include <mnova/mnova.hpp>
#include <cybozu/test.hpp>
#include <cybozu/benchmark.hpp>
#include <stdio.h>

using namespace mnova;
typedef mcl::Fr F;
typedef Lin<F> L;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

struct CubicCircuit : StepCircuit<F> {
	size_t arity() const override { return 1; }
	bool synthesize(ConstraintSystem<F>& cs, const L *zIn, L *zOut) const override
	{
		L x2, x3;
		cs.sqr(x2, zIn[0]);
		cs.mul(x3, x2, zIn[0]);
		zOut[0] = x3 + zIn[0] + F(5);
		return true;
	}
};

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 3e6; }

CYBOZU_TEST_AUTO(compressed)
{
	CubicCircuit step;
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	CompressedSNARK::ProverKey pk;
	CompressedSNARK::VerifierKey vk;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(CompressedSNARK::setup(pk, vk, pp));
	clk.end();
	printf("compressed setup %.1f msec\n", msec(clk));
	std::vector<F> z0(1, 3);
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	const uint64_t numSteps = 3;
	for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	std::vector<F> zIVC;
	CYBOZU_TEST_ASSERT(snark.verify(zIVC, pp, numSteps, z0));
	CompressedSNARK cs;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.prove(pp, pk, snark));
	clk.end();
	printf("compressed prove %.1f msec\n", msec(clk));
	std::vector<F> zOut;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.verify(zOut, vk, pp, numSteps, z0));
	clk.end();
	printf("compressed verify %.1f msec\n", msec(clk));
	CYBOZU_TEST_ASSERT(zOut == zIVC);
	printf("compressed proof size=%zu (IVC proof %zu)\n", cs.getSerializedByteSize(), snark.getSerializedByteSize());
	// wrong public inputs
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps + 1, z0));
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps - 1, z0));
	{
		std::vector<F> bad = z0;
		bad[0] += 1;
		CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps, bad));
	}
	// tampered proof
	{
		CompressedSNARK bad = cs;
		bad.zn[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.blindW1 += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.rU1.u += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.lur2.X[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.snark2.evalW += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
	}
	// another proof of the same IVC proof differs (randomized) and verifies
	{
		CompressedSNARK cs2;
		CYBOZU_TEST_ASSERT(cs2.prove(pp, pk, snark));
		CYBOZU_TEST_ASSERT(!(cs2 == cs));
		CYBOZU_TEST_ASSERT(!(cs2.lur1 == cs.lur1));
		CYBOZU_TEST_ASSERT(cs2.verify(zOut, vk, pp, numSteps, z0));
	}
	// serialize
	{
		std::vector<uint8_t> buf(cs.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(cs.serialize(buf.data(), buf.size()), buf.size());
		CompressedSNARK cs3;
		CYBOZU_TEST_EQUAL(cs3.deserialize(buf.data(), buf.size()), buf.size());
		CYBOZU_TEST_ASSERT(cs3 == cs);
		CYBOZU_TEST_ASSERT(cs3.verify(zOut, vk, pp, numSteps, z0));
		CYBOZU_TEST_EQUAL(cs3.deserialize(buf.data(), buf.size() - 1), 0u);
		std::vector<uint8_t> bad = buf;
		bad[buf.size() / 2] ^= 1;
		CompressedSNARK cs4;
		if (cs4.deserialize(bad.data(), bad.size()) != 0) {
			CYBOZU_TEST_ASSERT(!cs4.verify(zOut, vk, pp, numSteps, z0));
		}
	}
	// a proof from a tampered IVC proof is rejected
	{
		RecursiveSNARK badIVC = snark;
		badIVC.zi[0] += 1;
		CompressedSNARK cs5;
		CYBOZU_TEST_ASSERT(cs5.prove(pp, pk, badIVC));
		CYBOZU_TEST_ASSERT(!cs5.verify(zOut, vk, pp, numSteps, z0));
		badIVC = snark;
		badIVC.rW1.W[0] += 1;
		CYBOZU_TEST_ASSERT(cs5.prove(pp, pk, badIVC));
		CYBOZU_TEST_ASSERT(!cs5.verify(zOut, vk, pp, numSteps, z0));
	}
}
