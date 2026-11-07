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
		bad.lu2.X[0] += 1;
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
		printf("proveStep %zu : %.2f msec\n", s, clk.getClock() / 3e6);
		step.native(x, y);
	}
	std::vector<F> zOut;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(snark.verify(zOut, pp, numSteps, z0));
	clk.end();
	printf("verify : %.2f msec\n", clk.getClock() / 3e6);
	CYBOZU_TEST_EQUAL(zOut[0], x);
	CYBOZU_TEST_EQUAL(zOut[1], y);
}
