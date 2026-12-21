#include <type_traits>
#include <mzkp/mzkp.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <stdio.h>

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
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

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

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
	// the precomputed random pairs
	{
		static_assert(!std::is_copy_constructible<CompressedSNARK::Precomputed>::value, "Precomputed must not be copyable");
		static_assert(!std::is_copy_assignable<CompressedSNARK::Precomputed>::value, "Precomputed must not be copyable");
		CompressedSNARK::Precomputed pre;
		CYBOZU_TEST_ASSERT(!pre.isReady());
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(CompressedSNARK::precompute(pre, pp));
		clk.end();
		const double preMsec = msec(clk);
		CYBOZU_TEST_ASSERT(pre.isReady());
		const RelaxedR1CSInstance<BnEngine> U1 = pre.pair1.U;
		const RelaxedR1CSInstance<GrumpkinEngine> U2 = pre.pair2.U;
		CompressedSNARK cs2;
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(cs2.prove(pp, pk, snark, &pre));
		clk.end();
		printf("compressed precompute %.1f msec, prove with it %.1f msec\n", preMsec, msec(clk));
		CYBOZU_TEST_ASSERT(cs2.lur1 == U1);
		CYBOZU_TEST_ASSERT(cs2.lur2 == U2);
		CYBOZU_TEST_ASSERT(!pre.isReady()); // only once
		std::vector<F> z2;
		CYBOZU_TEST_ASSERT(cs2.verify(z2, vk, pp, numSteps, z0));
		CYBOZU_TEST_ASSERT(z2 == zIVC);
		// a used one : prove samples new pairs
		CompressedSNARK cs3;
		CYBOZU_TEST_ASSERT(cs3.prove(pp, pk, snark, &pre));
		CYBOZU_TEST_ASSERT(!(cs3.lur1 == U1));
		CYBOZU_TEST_ASSERT(cs3.verify(z2, vk, pp, numSteps, z0));
		// pairs for other parameters are rejected
		CYBOZU_TEST_ASSERT(CompressedSNARK::precompute(pre, pp));
		pre.digest1 += 1;
		CYBOZU_TEST_ASSERT(!cs3.prove(pp, pk, snark, &pre));
		CYBOZU_TEST_ASSERT(pre.isReady());
	}
	printf("compressed proof size=%zu (IVC proof %zu)\n", cs.getSerializedByteSize(), snark.getSerializedByteSize());
	// wrong public inputs
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps + 1, z0));
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps - 1, z0));
	{
		std::vector<F> bad = z0;
		bad[0] += 1;
		CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps, bad));
	}
	/*
		u of the instances of the secondary curve must be less than r (it is hashed as an element of Fr).
		The random pair scaled by s = uBig / u, (s W, s u, s X, s^2 E), satisfies the relaxed R1CS with u = uBig >= r.
		prove and verify reject it (u and u R^-1 mod r gave the same challenge with NDEBUG and the proof was accepted).
	*/
	{
		typedef GrumpkinEngine E2;
		typedef E2::Scalar F2;
		F2 uBig;
		uBig.setMpz(F::getOp().mp + 5);
		CompressedSNARK::Precomputed pre;
		CYBOZU_TEST_ASSERT(CompressedSNARK::precompute(pre, pp));
		RelaxedR1CSInstance<E2>& U = pre.pair2.U;
		RelaxedR1CSWitness<E2>& W = pre.pair2.W;
		const F2 s = uBig / U.u;
		const F2 s2 = s * s;
		for (size_t i = 0; i < W.W.size(); i++) W.W[i] *= s;
		for (size_t i = 0; i < W.E_.size(); i++) W.E_[i] *= s2;
		W.rW *= s;
		W.rE *= s2;
		U.commW *= s;
		U.commE *= s2;
		for (size_t i = 0; i < U.X.size(); i++) U.X[i] *= s;
		U.u *= s;
		CYBOZU_TEST_EQUAL(U.u, uBig);
		CYBOZU_TEST_ASSERT(R1CS<E2>::isSatRelaxed(pp.shape2, pp.ck2, U, W));
		CompressedSNARK bad;
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, snark, &pre));
		bad = cs;
		bad.lur2.u = uBig;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.rU2.u = uBig;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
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
		CYBOZU_TEST_ASSERT(cs3.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(cs3 == cs);
		CYBOZU_TEST_ASSERT(cs3.verify(zOut, vk, pp, numSteps, z0));
		CYBOZU_TEST_ASSERT(!cs3.deserialize(buf.data(), buf.size() - 1));
		{
			// an extra byte is rejected
			std::vector<uint8_t> b = buf;
			b.push_back(0);
			CYBOZU_TEST_ASSERT(!cs3.deserialize(b.data(), b.size()));
		}
		std::vector<uint8_t> bad = buf;
		bad[buf.size() / 2] ^= 1;
		CompressedSNARK cs4;
		if (cs4.deserialize(bad.data(), bad.size())) {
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
		// with the stale cache of Az, Bz, Cz (copied from snark), and without it
		CYBOZU_TEST_ASSERT(!badIVC.rABC1.empty());
		CYBOZU_TEST_ASSERT(cs5.prove(pp, pk, badIVC));
		CYBOZU_TEST_ASSERT(!cs5.verify(zOut, vk, pp, numSteps, z0));
		badIVC.clearCache();
		CYBOZU_TEST_ASSERT(cs5.prove(pp, pk, badIVC));
		CYBOZU_TEST_ASSERT(!cs5.verify(zOut, vk, pp, numSteps, z0));
		badIVC = snark;
		badIVC.rW2.W[0] += 1;
		CYBOZU_TEST_ASSERT(!badIVC.rABC2.empty());
		CYBOZU_TEST_ASSERT(cs5.prove(pp, pk, badIVC));
		CYBOZU_TEST_ASSERT(!cs5.verify(zOut, vk, pp, numSteps, z0));
		badIVC.clearCache();
		CYBOZU_TEST_ASSERT(cs5.prove(pp, pk, badIVC));
		CYBOZU_TEST_ASSERT(!cs5.verify(zOut, vk, pp, numSteps, z0));
	}
	// the cache of rs is optional : a proof from an IVC proof without it is accepted
	{
		CYBOZU_TEST_ASSERT(!snark.rABC1.empty() && !snark.rABC2.empty());
		RecursiveSNARK noCache = snark;
		noCache.clearCache();
		CompressedSNARK cs6;
		CYBOZU_TEST_ASSERT(cs6.prove(pp, pk, noCache));
		std::vector<F> z6;
		CYBOZU_TEST_ASSERT(cs6.verify(z6, vk, pp, numSteps, z0));
		CYBOZU_TEST_ASSERT(z6 == zIVC);
	}
}

// HyperKZG on the BN254 side
/*
	the step with a secret witness x (x^2 = 9): x = 3 and x = -3 give the same statement
*/
struct SecretSignCircuit : StepCircuit<F> {
	F x = F(3);
	size_t arity() const override { return 1; }
	bool synthesize(ConstraintSystem<F>& cs, const L *zIn, L *zOut) const override
	{
		const L a = cs.allocLin(x);
		cs.enforce(a, a, L(F(9)));
		zOut[0] = zIn[0] + F(1);
		return true;
	}
};

/*
	the instances of the IVC proof (rU1, lu1, rU2) are put into the proof of CompressedSNARK as they are,
	so their commitments must be blinded at each step: otherwise they are deterministic in the witness and
	a candidate witness is checked by computing the IVC proof again
*/
CYBOZU_TEST_AUTO(compressedHidesWitness)
{
	SecretSignCircuit step;
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	CompressedSNARK::ProverKey pk;
	CompressedSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(CompressedSNARK::setup(pk, vk, pp));
	const std::vector<F> z0(1, F(0));
	const uint64_t numSteps = 4;
	const size_t N = 3; // 0 and 1: the same witness, 2: the other witness
	RecursiveSNARK ivc[N];
	CompressedSNARK proof[N];
	for (size_t j = 0; j < N; j++) {
		step.x = j < 2 ? F(3) : F(-3);
		CYBOZU_TEST_ASSERT(ivc[j].init(pp, step, z0));
		for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_ASSERT(ivc[j].proveStep(pp, step));
		std::vector<F> z;
		CYBOZU_TEST_ASSERT(ivc[j].verify(z, pp, numSteps, z0));
		CYBOZU_TEST_EQUAL(z[0], F(numSteps));
		// all the blinding factors of the IVC proof are set
		CYBOZU_TEST_ASSERT(!ivc[j].lw1.rW.isZero());
		CYBOZU_TEST_ASSERT(!ivc[j].rW1.rW.isZero());
		CYBOZU_TEST_ASSERT(!ivc[j].rW1.rE.isZero());
		CYBOZU_TEST_ASSERT(!ivc[j].rW2.rW.isZero());
		CYBOZU_TEST_ASSERT(!ivc[j].rW2.rE.isZero());
		CYBOZU_TEST_ASSERT(proof[j].prove(pp, pk, ivc[j]));
		CYBOZU_TEST_ASSERT(proof[j].verify(z, vk, pp, numSteps, z0));
		CYBOZU_TEST_EQUAL(z[0], F(numSteps));
	}
	// the same witness does not give the same commitments (the distinguisher compares them with those of a candidate witness)
	for (size_t j = 1; j < N; j++) {
		CYBOZU_TEST_ASSERT(proof[0].rU1.commW != proof[j].rU1.commW);
		CYBOZU_TEST_ASSERT(proof[0].rU1.commE != proof[j].rU1.commE);
		CYBOZU_TEST_ASSERT(proof[0].lu1.commW != proof[j].lu1.commW);
		CYBOZU_TEST_ASSERT(proof[0].rU2.commW != proof[j].rU2.commW);
		CYBOZU_TEST_ASSERT(proof[0].rU2.commE != proof[j].rU2.commE);
	}
	// two proofs made from the same IVC proof share its instances (documented: they are linkable)
	CompressedSNARK again;
	CYBOZU_TEST_ASSERT(again.prove(pp, pk, ivc[0]));
	CYBOZU_TEST_ASSERT(again.rU1 == proof[0].rU1);
}

/*
	The hash of the first step is X[0] / u of the running instance of the proof of two steps
	(the default instance is folded with that of the first step), and X and u are in the proof of CompressedSNARK.
	It must have the random element of the step, otherwise a candidate of z_1 is tested by one hash.
*/
CYBOZU_TEST_AUTO(compressedHidesIntermediateState)
{
	SecretSignCircuit step;
	step.x = F(3);
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	CompressedSNARK::ProverKey pk;
	CompressedSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(CompressedSNARK::setup(pk, vk, pp));
	const std::vector<F> z0(1, F(0));
	RelaxedR1CSInstance<BnEngine> Udef;
	Udef.setDefault(NUM_IO);
	RelaxedR1CSInstance<GrumpkinEngine> UecDef;
	UecDef.setDefault(PublicParams::Circuit2::NUM_IO);
	F h1[2];
	for (size_t j = 0; j < 2; j++) {
		RecursiveSNARK rs;
		CYBOZU_TEST_ASSERT(rs.init(pp, step, z0));
		CYBOZU_TEST_ASSERT(rs.proveStep(pp, step));
		const std::vector<F> z1 = rs.zi;
		const F r1 = rs.ri;
		h1[j] = rs.lu1.X[0];
		F h;
		CYBOZU_TEST_ASSERT((ivcHash<BnEngine, GrumpkinEngine>(h, pp.digest1, 1, z0, z1, Udef, UecDef, r1)));
		CYBOZU_TEST_EQUAL(h, h1[j]);
		// the candidate of z_1 is right, but the hash is not computed without r1
		CYBOZU_TEST_ASSERT((ivcHash<BnEngine, GrumpkinEngine>(h, pp.digest1, 1, z0, z1, Udef, UecDef, F(0))));
		CYBOZU_TEST_ASSERT(h != h1[j]);
		CYBOZU_TEST_ASSERT(rs.proveStep(pp, step));
		// a new random element for each step
		CYBOZU_TEST_ASSERT(rs.ri != r1);
		CompressedSNARK cs;
		CYBOZU_TEST_ASSERT(cs.prove(pp, pk, rs));
		std::vector<F> z;
		CYBOZU_TEST_ASSERT(cs.verify(z, vk, pp, 2, z0));
		CYBOZU_TEST_EQUAL(z[0], F(2));
		CYBOZU_TEST_EQUAL(cs.rU1.X[0], cs.rU1.u * h1[j]);
		// only the random element of the latest step is in the proof
		CYBOZU_TEST_EQUAL(cs.ri, rs.ri);
		CYBOZU_TEST_ASSERT(cs.ri != r1);
		CompressedSNARK bad = cs;
		bad.ri += F(1);
		CYBOZU_TEST_ASSERT(!bad.verify(z, vk, pp, 2, z0));
		RecursiveSNARK badRs = rs;
		badRs.ri += F(1);
		CYBOZU_TEST_ASSERT(!badRs.verify(z, pp, 2, z0));
	}
	// the same witness does not give the same hash
	CYBOZU_TEST_ASSERT(h1[0] != h1[1]);
}

CYBOZU_TEST_AUTO(compressedKZG)
{
	CubicCircuit step;
	// the SRS must cover the padded primary circuit
	PublicParams pp0;
	CYBOZU_TEST_ASSERT(pp0.setup(step));
	const size_t n1 = pp0.ck1.size();
	KZGSRS srs;
	cybozu::CpuClock clk;
	clk.begin();
	srs.setupInsecure(n1);
	clk.end();
	printf("insecure SRS (%zu points) %.1f msec\n", n1, msec(clk));
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setupKZG(step, srs));
	CYBOZU_TEST_ASSERT(pp.isKZG());
	CYBOZU_TEST_ASSERT(!pp0.isKZG());
	CYBOZU_TEST_ASSERT(pp.digest1 != pp0.digest1);
	// too short SRS
	{
		KZGSRS small;
		small.setupInsecure(16);
		PublicParams bad;
		CYBOZU_TEST_ASSERT(!bad.setupKZG(step, small));
	}
	CompressedSNARKKZGc2::ProverKey pk;
	CompressedSNARKKZGc2::VerifierKey vk;
	CYBOZU_TEST_ASSERT(CompressedSNARKKZGc2::setup(pk, vk, pp));
	// the KZG engine needs a KZG key
	{
		CompressedSNARKKZGc2::ProverKey pk0;
		CompressedSNARKKZGc2::VerifierKey vk0;
		CYBOZU_TEST_ASSERT(!CompressedSNARKKZGc2::setup(pk0, vk0, pp0));
	}
	std::vector<F> z0(1, 3);
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	const uint64_t numSteps = 3;
	for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	std::vector<F> zIVC;
	CYBOZU_TEST_ASSERT(snark.verify(zIVC, pp, numSteps, z0));
	CompressedSNARKKZGc2 cs;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.prove(pp, pk, snark));
	clk.end();
	printf("compressed(KZG) prove %.1f msec\n", msec(clk));
	std::vector<F> zOut;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.verify(zOut, vk, pp, numSteps, z0));
	clk.end();
	printf("compressed(KZG) verify %.1f msec\n", msec(clk));
	CYBOZU_TEST_ASSERT(zOut == zIVC);
	printf("compressed(KZG) proof size=%zu\n", cs.getSerializedByteSize());
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps + 1, z0));
	{
		CompressedSNARKKZGc2 bad = cs;
		bad.snark1.ee.v[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.zn[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
	}
	// serialize round trip of the proof and of the KZG public parameters
	{
		std::vector<uint8_t> buf(cs.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(cs.serialize(buf.data(), buf.size()), buf.size());
		CompressedSNARKKZGc2 cs2;
		CYBOZU_TEST_ASSERT(cs2.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(cs2 == cs);
		std::vector<uint8_t> pbuf(pp.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(pp.serialize(pbuf.data(), pbuf.size()), pbuf.size());
		PublicParams pp2;
		CYBOZU_TEST_ASSERT(pp2.deserialize(pbuf.data(), pbuf.size()));
		CYBOZU_TEST_ASSERT(pp2.isKZG());
		CompressedSNARKKZGc2::ProverKey pk2;
		CompressedSNARKKZGc2::VerifierKey vk2;
		CYBOZU_TEST_ASSERT(CompressedSNARKKZGc2::setup(pk2, vk2, pp2));
		CYBOZU_TEST_ASSERT(cs2.verify(zOut, vk2, pp2, numSteps, z0));
	}
	// HyperKZGc1 (the opening by one commitment) on the same public parameters
	{
		CompressedSNARKKZGc1::ProverKey pk1;
		CompressedSNARKKZGc1::VerifierKey vk1;
		CYBOZU_TEST_ASSERT(CompressedSNARKKZGc1::setup(pk1, vk1, pp));
		CompressedSNARKKZGc1 c1;
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(c1.prove(pp, pk1, snark));
		clk.end();
		printf("compressed(KZGc1) prove %.1f msec\n", msec(clk));
		std::vector<F> z1;
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(c1.verify(z1, vk1, pp, numSteps, z0));
		clk.end();
		printf("compressed(KZGc1) verify %.1f msec\n", msec(clk));
		CYBOZU_TEST_ASSERT(z1 == zIVC);
		printf("compressed(KZGc1) proof size=%zu\n", c1.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(c1.getSerializedByteSize() + FIELD_BYTE, cs.getSerializedByteSize());
		CYBOZU_TEST_ASSERT(!c1.verify(z1, vk1, pp, numSteps + 1, z0));
		{
			CompressedSNARKKZGc1 bad = c1;
			bad.snark1.ee.v[0] += 1;
			CYBOZU_TEST_ASSERT(!bad.verify(z1, vk1, pp, numSteps, z0));
			bad = c1;
			bad.snark1.ee.w += pp.ck1.h;
			CYBOZU_TEST_ASSERT(!bad.verify(z1, vk1, pp, numSteps, z0));
		}
		std::vector<uint8_t> buf(c1.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(c1.serialize(buf.data(), buf.size()), buf.size());
		CompressedSNARKKZGc1 c2;
		CYBOZU_TEST_ASSERT(c2.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(c2 == c1);
		// the keys converted from those of two commitments
		CompressedSNARKKZGc2::ProverKey pkTmp;
		CompressedSNARKKZGc2::VerifierKey vkTmp;
		CYBOZU_TEST_ASSERT(CompressedSNARKKZGc2::setup(pkTmp, vkTmp, pp));
		CompressedSNARKKZGc1::ProverKey pk3;
		CompressedSNARKKZGc1::VerifierKey vk3;
		CYBOZU_TEST_ASSERT(CompressedSNARKKZGc1::convertKeys(pk3, vk3, pkTmp, vkTmp, pp));
		CYBOZU_TEST_ASSERT(c2.verify(z1, vk3, pp, numSteps, z0));
		CompressedSNARKKZGc1 c3;
		CYBOZU_TEST_ASSERT(c3.prove(pp, pk3, snark));
		CYBOZU_TEST_ASSERT(c3.verify(z1, vk1, pp, numSteps, z0));
	}
	// the IPA version also works on the KZG key (any generators are fine for Pedersen)
	{
		CompressedSNARK::ProverKey ipk;
		CompressedSNARK::VerifierKey ivk;
		CYBOZU_TEST_ASSERT(CompressedSNARK::setup(ipk, ivk, pp));
		CompressedSNARK ics;
		CYBOZU_TEST_ASSERT(ics.prove(pp, ipk, snark));
		CYBOZU_TEST_ASSERT(ics.verify(zOut, ivk, pp, numSteps, z0));
	}
}

// the preprocessing SNARK with HyperKZG on the BN254 side
CYBOZU_TEST_AUTO(compressedPP)
{
	CubicCircuit step;
	PublicParams pp0;
	CYBOZU_TEST_ASSERT(pp0.setup(step));
	const size_t N = pp0.primaryKeySizeForPreprocessing();
	KZGSRS srs;
	cybozu::CpuClock clk;
	clk.begin();
	srs.setupInsecure(N);
	clk.end();
	printf("insecure SRS (%zu points) %.1f msec\n", N, msec(clk));
	PublicParams pp;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(pp.setupKZG(step, srs, true));
	clk.end();
	printf("pp setupKZG(preprocessing) %.1f msec (ck1 %zu)\n", msec(clk), pp.ck1.size());
	CYBOZU_TEST_EQUAL(pp.ck1.size(), N);
	CompressedSNARKPPc2::ProverKey pk;
	CompressedSNARKPPc2::VerifierKey vk;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(CompressedSNARKPPc2::setup(pk, vk, pp));
	clk.end();
	printf("compressed(PP) setup %.1f msec\n", msec(clk));
	// the key without preprocessing is too small
	{
		PublicParams small;
		CYBOZU_TEST_ASSERT(small.setupKZG(step, srs, false));
		CompressedSNARKPPc2::ProverKey pk0;
		CompressedSNARKPPc2::VerifierKey vk0;
		CYBOZU_TEST_ASSERT(!CompressedSNARKPPc2::setup(pk0, vk0, small));
	}
	std::vector<F> z0(1, 3);
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	const uint64_t numSteps = 3;
	for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	std::vector<F> zIVC;
	CYBOZU_TEST_ASSERT(snark.verify(zIVC, pp, numSteps, z0));
	CompressedSNARKPPc2 cs;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.prove(pp, pk, snark));
	clk.end();
	printf("compressed(PP) prove %.1f msec\n", msec(clk));
	std::vector<F> zOut;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.verify(zOut, vk, pp, numSteps, z0));
	clk.end();
	printf("compressed(PP) verify %.1f msec\n", msec(clk));
	CYBOZU_TEST_ASSERT(zOut == zIVC);
	printf("compressed(PP) proof size=%zu\n", cs.getSerializedByteSize());
	// the breakdown of the verification : hashes + foldings, the primary SNARK, the secondary SNARK
	{
		clk.clear();
		clk.begin();
		F h1;
		ivcHash<BnEngine, GrumpkinEngine>(h1, pp.digest1, numSteps, z0, cs.zn, cs.rU1, cs.rU2, cs.ri);
		CYBOZU_TEST_EQUAL(h1, cs.lu1.X[0]);
		RelaxedR1CSInstance<BnEngine> Uf1, Un1;
		CompressedSNARKPPc2::NIFS1::verify(Uf1, pp.digest1, cs.rU1, cs.lu1, cs.T1);
		CompressedSNARKPPc2::NIFSRelaxed1::verify(Un1, pp.digest1, Uf1, cs.lur1, cs.Tn1);
		RelaxedR1CSInstance<GrumpkinEngine> Un2;
		CompressedSNARKPPc2::NIFSRelaxed2::verify(Un2, pp.digest2, cs.rU2, cs.lur2, cs.Tn2);
		Un1.derandomize(pp.ck1.h, cs.blindW1, cs.blindE1);
		Un2.derandomize(pp.ck2.h, cs.blindW2, cs.blindE2);
		clk.end();
		printf("  hashes + foldings %.1f msec\n", msec(clk));
		clk.clear();
		clk.begin();
		typedef PreprocessedR1CSSNARK<BnEngine, HyperKZGc2<BnEngine> > PPS;
		CYBOZU_TEST_ASSERT(PPS::verify(cs.snark1, vk.vk1, pp.ck1, Un1));
		clk.end();
		printf("  primary (preprocessing + HyperKZG) %.1f msec\n", msec(clk));
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(RelaxedR1CSSNARK<GrumpkinEngine>::verify(cs.snark2, vk.vk2, pp.ck2, Un2));
		clk.end();
		printf("  secondary (Spartan + IPA) %.1f msec\n", msec(clk));
	}
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps + 1, z0));
	{
		CompressedSNARKPPc2 bad = cs;
		bad.snark1.evals[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
		bad = cs;
		bad.zn[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, vk, pp, numSteps, z0));
	}
	// serialize
	{
		std::vector<uint8_t> buf(cs.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(cs.serialize(buf.data(), buf.size()), buf.size());
		CompressedSNARKPPc2 cs2;
		CYBOZU_TEST_ASSERT(cs2.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(cs2 == cs);
		CYBOZU_TEST_ASSERT(cs2.verify(zOut, vk, pp, numSteps, z0));
	}
	// the non-preprocessing KZG SNARK also works with the larger key
	{
		CompressedSNARKKZGc2::ProverKey kpk;
		CompressedSNARKKZGc2::VerifierKey kvk;
		CYBOZU_TEST_ASSERT(CompressedSNARKKZGc2::setup(kpk, kvk, pp));
		CompressedSNARKKZGc2 kcs;
		CYBOZU_TEST_ASSERT(kcs.prove(pp, kpk, snark));
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(kcs.verify(zOut, kvk, pp, numSteps, z0));
		clk.end();
		printf("compressed(KZG, no preprocessing) verify %.1f msec for comparison\n", msec(clk));
	}
}
