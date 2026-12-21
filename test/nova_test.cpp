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

// z_{i+1} = z_i^3 + z_i + 5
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

F cubic(const F& x) { return x * x * x + x + 5; }

/*
	MinRoot-like : (x, y) -> (y, x + y) with x' = (x + y)^(1/5) requires the 5th root ; use the simpler (x, y) -> (x^2 + y, x) with n iterations per step
*/
struct TwoArityCircuit : StepCircuit<F> {
	size_t n;
	explicit TwoArityCircuit(size_t _n) : n(_n) {}
	size_t arity() const override { return 2; }
	bool synthesize(ConstraintSystem<F>& cs, const L *zIn, L *zOut) const override
	{
		L x = zIn[0], y = zIn[1];
		for (size_t k = 0; k < n; k++) {
			L x2;
			cs.sqr(x2, x);
			L nx = x2 + y;
			y = x;
			x = nx;
		}
		zOut[0] = x;
		zOut[1] = y;
		return true;
	}
	void native(F& x, F& y) const
	{
		for (size_t k = 0; k < n; k++) {
			F nx = x * x + y;
			y = x;
			x = nx;
		}
	}
};

CYBOZU_TEST_AUTO(cubic)
{
	CubicCircuit step;
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	printf("primary numCons=%u numVars=%u, secondary numCons=%u numVars=%u\n", pp.shape1.numCons, pp.shape1.numVars, pp.shape2.numCons, pp.shape2.numVars);
	std::vector<F> z0(1);
	z0[0] = 3;
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	// verify fails before any step
	std::vector<F> zOut;
	CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, 0, z0));
	F expect = z0[0];
	const size_t numSteps = 3;
	for (size_t s = 0; s < numSteps; s++) {
		CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
		expect = cubic(expect);
		CYBOZU_TEST_EQUAL(snark.numSteps(), s + 1);
		CYBOZU_TEST_ASSERT(snark.verify(zOut, pp, s + 1, z0));
		CYBOZU_TEST_EQUAL(zOut.size(), 1u);
		CYBOZU_TEST_EQUAL(zOut[0], expect);
	}
	// wrong numSteps
	CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps + 1, z0));
	CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps - 1, z0));
	// wrong z0
	std::vector<F> badZ0(1);
	badZ0[0] = 4;
	CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps, badZ0));
	// tampered output
	{
		RecursiveSNARK bad = snark;
		bad.zi[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	// u of the EC instance which is not less than r is not hashed
	{
		F h;
		CYBOZU_TEST_ASSERT((ivcHash<BnEngine, GrumpkinEngine>(h, pp.digest1, numSteps, z0, snark.zi, snark.rU1, snark.rU2, snark.ri)));
		RecursiveSNARK bad = snark;
		bad.rU2.u.setMpz(F::getOp().mp + 5);
		CYBOZU_TEST_ASSERT(!(ivcHash<BnEngine, GrumpkinEngine>(h, pp.digest1, numSteps, z0, bad.zi, bad.rU1, bad.rU2, bad.ri)));
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	// tampered running instance
	{
		RecursiveSNARK bad = snark;
		bad.rU1.u += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	{
		RecursiveSNARK bad = snark;
		bad.rW2.W[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	{
		RecursiveSNARK bad = snark;
		bad.lu1.X[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	{
		RecursiveSNARK bad = snark;
		bad.lw1.W[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	{
		RecursiveSNARK bad = snark;
		bad.rU2.X[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(zOut, pp, numSteps, z0));
	}
	// another public parameter
	{
		TwoArityCircuit step2(1);
		PublicParams pp2;
		CYBOZU_TEST_ASSERT(pp2.setup(step2));
		CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp2, numSteps, z0));
	}
}

CYBOZU_TEST_AUTO(serialize)
{
	CubicCircuit step;
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	// PublicParams
	std::vector<uint8_t> buf(pp.getSerializedByteSize());
	CYBOZU_TEST_ASSERT(buf.size() > 0);
	CYBOZU_TEST_EQUAL(pp.serialize(buf.data(), buf.size()), buf.size());
	CYBOZU_TEST_EQUAL(pp.serialize(buf.data(), buf.size() - 1), 0u); // too small
	printf("PublicParams serialized size=%zu\n", buf.size());
	PublicParams pp2;
	CYBOZU_TEST_ASSERT(pp2.deserialize(buf.data(), buf.size()));
	CYBOZU_TEST_ASSERT(pp == pp2);
	CYBOZU_TEST_EQUAL(pp2.digest1, pp.digest1);
	// truncated / tampered
	CYBOZU_TEST_ASSERT(!pp2.deserialize(buf.data(), buf.size() - 1));
	{
		// an extra byte is rejected
		std::vector<uint8_t> b = buf;
		b.push_back(0);
		CYBOZU_TEST_ASSERT(!pp2.deserialize(b.data(), b.size()));
	}
	{
		std::vector<uint8_t> bad = buf;
		bad[100] ^= 1;
		CYBOZU_TEST_ASSERT(!pp2.deserialize(bad.data(), bad.size()));
	}
	{
		// arity with a consistent digest: it must fit the primary shape
		PublicParams t = pp;
		const size_t tbl[] = { pp.shape1.numVars / 2 + 1, size_t(1) << 40 };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
			t.arity = tbl[i];
			t.computeDigest();
			std::vector<uint8_t> b(t.getSerializedByteSize());
			CYBOZU_TEST_EQUAL(t.serialize(b.data(), b.size()), b.size());
			CYBOZU_TEST_ASSERT(!pp2.deserialize(b.data(), b.size()));
		}
	}
	// RecursiveSNARK : save after 2 steps, continue from the loaded one
	std::vector<F> z0(1);
	z0[0] = 3;
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	std::vector<uint8_t> sbuf(snark.getSerializedByteSize());
	CYBOZU_TEST_EQUAL(snark.serialize(sbuf.data(), sbuf.size()), sbuf.size());
	printf("RecursiveSNARK serialized size=%zu\n", sbuf.size());
	RecursiveSNARK snark2;
	CYBOZU_TEST_ASSERT(snark2.deserialize(sbuf.data(), sbuf.size()));
	CYBOZU_TEST_ASSERT(snark == snark2);
	std::vector<F> zOut, zOut2;
	CYBOZU_TEST_ASSERT(snark2.verify(zOut, pp2, 2, z0));
	// continue with the loaded pp and proof
	CYBOZU_TEST_ASSERT(snark2.proveStep(pp2, step));
	CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	CYBOZU_TEST_ASSERT(snark2.verify(zOut2, pp, 3, z0));
	CYBOZU_TEST_ASSERT(snark.verify(zOut, pp2, 3, z0));
	CYBOZU_TEST_EQUAL(zOut[0], zOut2[0]);
	// the commitments of a step are blinded, so the two proofs are different
	CYBOZU_TEST_ASSERT(!(snark == snark2));
	// broken proof data
	CYBOZU_TEST_ASSERT(!snark2.deserialize(sbuf.data(), sbuf.size() - 1));
	{
		// an extra byte is rejected
		std::vector<uint8_t> b = sbuf;
		b.push_back(0);
		CYBOZU_TEST_ASSERT(!snark2.deserialize(b.data(), b.size()));
	}
	{
		std::vector<uint8_t> bad = sbuf;
		bad[8] ^= 1; // i
		RecursiveSNARK s3;
		if (s3.deserialize(bad.data(), bad.size())) {
			CYBOZU_TEST_ASSERT(!s3.verify(zOut, pp, 2, z0));
		}
	}
}

/*
	a deterministic random source only for the tests which compare two runs of the prover
	(the blinding factors of a step are random)
*/
struct FixedRng {
	uint64_t state;
	static uint32_t read(void *self, void *out, uint32_t n)
	{
		uint64_t& s = static_cast<FixedRng *>(self)->state;
		uint8_t *p = static_cast<uint8_t *>(out);
		for (uint32_t i = 0; i < n; i++) {
			s ^= s << 13;
			s ^= s >> 7;
			s ^= s << 17;
			p[i] = uint8_t(s >> 24);
		}
		return n;
	}
	void set(uint64_t seed)
	{
		state = seed;
		mcl::fp::RandGen::setRandFunc(this, read);
	}
	~FixedRng() { mcl::fp::RandGen::setRandFunc(0, 0); }
};

// Az, Bz, Cz of the running pairs carried over the steps are those of the pairs, and the proof does not depend on the cache
template<class E, class FF>
void checkCache(const R1CSProducts<FF>& abc, const R1CSShape<FF>& S, const RelaxedR1CSInstance<E>& U, const RelaxedR1CSWitness<E>& W)
{
	R1CSProducts<FF> ok;
	S.mulVec(ok, W.W.data(), U.u, U.X.data());
	CYBOZU_TEST_ASSERT(abc.isSize(S.numCons));
	CYBOZU_TEST_ASSERT(abc.Az == ok.Az);
	CYBOZU_TEST_ASSERT(abc.Bz == ok.Bz);
	CYBOZU_TEST_ASSERT(abc.Cz == ok.Cz);
}

CYBOZU_TEST_AUTO(cache)
{
	TwoArityCircuit step(3);
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	std::vector<F> z0(2);
	z0[0] = 2;
	z0[1] = 7;
	RecursiveSNARK a, b; // a : with the cache, b : the cache is cleared before each step
	FixedRng rng;
	rng.set(1);
	CYBOZU_TEST_ASSERT(a.init(pp, step, z0));
	rng.set(1);
	CYBOZU_TEST_ASSERT(b.init(pp, step, z0));
	CYBOZU_TEST_ASSERT(a.rABC1.empty() && a.rABC2.empty());
	const size_t N = 5;
	for (size_t i = 0; i < N; i++) {
		rng.set(i + 2);
		CYBOZU_TEST_ASSERT(a.proveStep(pp, step));
		b.clearCache();
		rng.set(i + 2);
		CYBOZU_TEST_ASSERT(b.proveStep(pp, step));
		CYBOZU_TEST_ASSERT(a == b);
		if (i == 0) {
			CYBOZU_TEST_ASSERT(a.rABC1.empty() && a.rABC2.empty()); // the first call does not fold
			continue;
		}
		checkCache(a.rABC1, pp.shape1, a.rU1, a.rW1);
		checkCache(a.rABC2, pp.shape2, a.rU2, a.rW2);
	}
	std::vector<F> zOut;
	CYBOZU_TEST_ASSERT(a.verify(zOut, pp, N, z0));
	// a failed step drops the cache and keeps the proof
	{
		struct Bad : StepCircuit<F> {
			size_t arity() const override { return 2; }
			bool synthesize(ConstraintSystem<F>&, const L *, L *) const override { return false; }
		} bad;
		RecursiveSNARK c = a;
		CYBOZU_TEST_ASSERT(!c.proveStep(pp, bad));
		CYBOZU_TEST_ASSERT(c == a);
		CYBOZU_TEST_ASSERT(c.rABC1.empty() && c.rABC2.empty());
		rng.set(100);
		CYBOZU_TEST_ASSERT(c.proveStep(pp, step));
		rng.set(100);
		CYBOZU_TEST_ASSERT(a.proveStep(pp, step));
		CYBOZU_TEST_ASSERT(c == a);
		CYBOZU_TEST_ASSERT(c.verify(zOut, pp, N + 1, z0));
	}
}

CYBOZU_TEST_AUTO(twoArity)
{
	const size_t n = 1000;
	TwoArityCircuit step(n);
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	printf("step n=%zu primary numCons=%u\n", n, pp.shape1.numCons);
	std::vector<F> z0(2);
	z0[0] = 1;
	z0[1] = 2;
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	F x = z0[0], y = z0[1];
	const size_t numSteps = 4;
	for (size_t s = 0; s < numSteps; s++) {
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
		clk.end();
		printf("proveStep %zu : %.2f msec\n", s, clk.getClock() / 1e6);
		step.native(x, y);
	}
	std::vector<F> zOut;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(snark.verify(zOut, pp, numSteps, z0));
	clk.end();
	printf("verify : %.2f msec\n", clk.getClock() / 1e6);
	CYBOZU_TEST_EQUAL(zOut[0], x);
	CYBOZU_TEST_EQUAL(zOut[1], y);
}
