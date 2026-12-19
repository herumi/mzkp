/*
	test of the C API (this file uses only mzkp.h)
*/
#include <new>
#include <mzkp/mzkp.h>
#include <cybozu/test.hpp>
#include <stdio.h>
#include <string.h>
#include <vector>

/*
	z_{i+1} = z_i^3 + z_i + 5
	variables : 1 = x (in), 2 = x2, 3 = x3, 4 = y (out)
	x * x = x2 ; x2 * x = x3 ; (x3 + x + 5) * 1 = y
*/
static int cubicWitness(mclBnFr *W, const mclBnFr *zIn, void *userData)
{
	int *count = (int*)userData;
	(*count)++;
	mclBnFr x2, x3, five;
	mclBnFr_sqr(&x2, &zIn[0]);
	mclBnFr_mul(&x3, &x2, &zIn[0]);
	mclBnFr_setInt(&five, 5);
	W[0] = zIn[0];
	W[1] = x2;
	W[2] = x3;
	mclBnFr_add(&W[3], &x3, &zIn[0]);
	mclBnFr_add(&W[3], &W[3], &five);
	return 1;
}

static void cubic(mclBnFr *y, const mclBnFr *x)
{
	mclBnFr t, five;
	mclBnFr_sqr(&t, x);
	mclBnFr_mul(&t, &t, x);
	mclBnFr_add(&t, &t, x);
	mclBnFr_setInt(&five, 5);
	mclBnFr_add(y, &t, &five);
}

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_EQUAL(mzkpInit(MCLBN_COMPILED_TIME_VAR), 1);
}

// a witness callback written in C++ which throws an exception
static int throwWitness(mclBnFr *, const mclBnFr *, void *userData)
{
	int *mode = static_cast<int*>(userData);
	if (*mode) throw std::bad_alloc();
	return 0;
}

CYBOZU_TEST_AUTO(cubic)
{
	const uint32_t Arow[] = { 0, 1, 2, 2, 2 };
	const uint32_t Acol[] = { 1, 2, 3, 1, 0 };
	mclBnFr Aval[5];
	const int AvalInt[] = { 1, 1, 1, 1, 5 };
	for (int i = 0; i < 5; i++) mclBnFr_setInt(&Aval[i], AvalInt[i]);
	const uint32_t Brow[] = { 0, 1, 2 };
	const uint32_t Bcol[] = { 1, 1, 0 };
	mclBnFr Bval[3];
	for (int i = 0; i < 3; i++) mclBnFr_setInt(&Bval[i], 1);
	const uint32_t Crow[] = { 0, 1, 2 };
	const uint32_t Ccol[] = { 2, 3, 4 };
	mclBnFr Cval[3];
	for (int i = 0; i < 3; i++) mclBnFr_setInt(&Cval[i], 1);
	const uint32_t zInIdx[] = { 1 };
	const uint32_t zOutIdx[] = { 4 };
	int count = 0;
	mzkpStepCircuitR1CS c;
	memset(&c, 0, sizeof(c));
	c.numCons = 3;
	c.numVars = 4;
	c.arity = 1;
	c.Arow = Arow; c.Acol = Acol; c.Aval = Aval; c.Annz = 5;
	c.Brow = Brow; c.Bcol = Bcol; c.Bval = Bval; c.Bnnz = 3;
	c.Crow = Crow; c.Ccol = Ccol; c.Cval = Cval; c.Cnnz = 3;
	c.zInIdx = zInIdx;
	c.zOutIdx = zOutIdx;
	c.witness = cubicWitness;
	c.userData = &count;
	mzkpStepCircuit *step = mzkpStepCircuitCreate(&c);
	CYBOZU_TEST_ASSERT(step != 0);
	// no exception goes out of the C API : an exception of the callback is a failure
	{
		int mode = 1;
		mzkpStepCircuitR1CS t = c;
		t.witness = throwWitness;
		t.userData = &mode;
		mzkpStepCircuit *ts = mzkpStepCircuitCreate(&t);
		CYBOZU_TEST_ASSERT(ts != 0);
		CYBOZU_TEST_ASSERT(mzkpPublicParamsCreate(ts) == 0);
		CYBOZU_TEST_ASSERT(mzkpPublicParamsCreateKZG(ts, 0) == 0);
		mzkpStepCircuitDestroy(ts);
	}
	CYBOZU_TEST_EQUAL(mzkpStepCircuitGetArity(step), 1u);
	// an invalid index
	{
		mzkpStepCircuitR1CS bad = c;
		const uint32_t badIdx[] = { 5 };
		bad.zOutIdx = badIdx;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
	}
	// numCons + 1 and numVars + 1 must not wrap around, the arrays must not be null
	{
		mzkpStepCircuitR1CS bad = c;
		bad.numCons = 0xffffffff;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
		bad.Annz = 0;
		bad.Bnnz = 0;
		bad.Cnnz = 0;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
		bad = c;
		bad.numVars = 0xffffffff;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
		bad = c;
		bad.Arow = 0;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
		bad = c;
		bad.zInIdx = 0;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
		bad = c;
		bad.zOutIdx = 0;
		CYBOZU_TEST_ASSERT(mzkpStepCircuitCreate(&bad) == 0);
	}
	// the getters return 0 for a null handle
	{
		CYBOZU_TEST_EQUAL(mzkpStepCircuitGetArity(0), 0u);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsKZG(0), 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsPreprocessing(0), 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetArity(0), 0u);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetNumCons(0, 1), 0u);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetNumVars(0, 0), 0u);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetSerializedByteSize(0), 0u);
		CYBOZU_TEST_EQUAL(mzkpGetNumSteps(0), 0u);
		CYBOZU_TEST_EQUAL(mzkpRecursiveSNARKGetArity(0), 0u);
		CYBOZU_TEST_EQUAL(mzkpRecursiveSNARKGetSerializedByteSize(0), 0u);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKGetSerializedByteSize(0), 0u);
		mclBnFr t;
		mclBnFr_setInt(&t, 123);
		mzkpPublicParamsGetDigest(&t, 0);
		mzkpGetOutputs(&t, 0);
		mclBnFr e;
		mclBnFr_setInt(&e, 123);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&t, &e)); // not changed
	}
	mzkpPublicParams *pp = mzkpPublicParamsCreate(step);
	CYBOZU_TEST_ASSERT(pp != 0);
	CYBOZU_TEST_EQUAL(mzkpPublicParamsGetArity(pp), 1u);
	printf("numCons primary=%u secondary=%u\n", mzkpPublicParamsGetNumCons(pp, 1), mzkpPublicParamsGetNumCons(pp, 0));
	CYBOZU_TEST_ASSERT(mzkpPublicParamsGetNumCons(pp, 1) > 10000);
	mclBnFr digest;
	mzkpPublicParamsGetDigest(&digest, pp);
	CYBOZU_TEST_ASSERT(!mclBnFr_isZero(&digest));

	mclBnFr z0, expect, zOut;
	mclBnFr_setInt(&z0, 3);
	mzkpRecursiveSNARK *s = mzkpRecursiveSNARKCreate(pp, step, &z0);
	CYBOZU_TEST_ASSERT(s != 0);
	CYBOZU_TEST_EQUAL(mzkpGetNumSteps(s), 0u);
	CYBOZU_TEST_EQUAL(mzkpRecursiveSNARKGetArity(s), 1u);
	expect = z0;
	const uint64_t numSteps = 3;
	for (uint64_t i = 0; i < numSteps; i++) {
		CYBOZU_TEST_EQUAL(mzkpProveStep(s, pp, step), 1);
		cubic(&expect, &expect);
		CYBOZU_TEST_EQUAL(mzkpGetNumSteps(s), i + 1);
		mzkpGetOutputs(&zOut, s);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
	}
	CYBOZU_TEST_EQUAL(mzkpVerify(&zOut, s, pp, numSteps, &z0), 1);
	// the result does not depend on the number of threads (0 : back to the default)
	{
		const uint32_t tbl[] = { 1, 3, 0 };
		for (size_t i = 0; i < sizeof(tbl) / sizeof(tbl[0]); i++) {
			mzkpSetNumThreads(tbl[i]);
			mclBnFr z;
			CYBOZU_TEST_EQUAL(mzkpVerify(&z, s, pp, numSteps, &z0), 1);
			CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zOut));
		}
	}
	// the kept buffers may be freed at any time between the calls
	mzkpFreeBuffers();
	{
		mclBnFr z;
		CYBOZU_TEST_EQUAL(mzkpVerify(&z, s, pp, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zOut));
	}
	CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
	CYBOZU_TEST_EQUAL(mzkpVerify(&zOut, s, pp, numSteps + 1, &z0), 0);
	mclBnFr badZ0;
	mclBnFr_setInt(&badZ0, 4);
	CYBOZU_TEST_EQUAL(mzkpVerify(&zOut, s, pp, numSteps, &badZ0), 0);
	// serialize / deserialize
	{
		mclSize n = mzkpPublicParamsGetSerializedByteSize(pp);
		CYBOZU_TEST_ASSERT(n > 0);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSerialize(buf.data(), n, pp), n);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSerialize(buf.data(), n - 1, pp), 0u);
		mzkpPublicParams *pp2 = mzkpPublicParamsDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(pp2 != 0);
		mclBnFr d2;
		mzkpPublicParamsGetDigest(&d2, pp2);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&digest, &d2));
		CYBOZU_TEST_ASSERT(mzkpPublicParamsDeserialize(buf.data(), n - 1) == 0);
		buf.push_back(0); // an extra byte is rejected
		CYBOZU_TEST_ASSERT(mzkpPublicParamsDeserialize(buf.data(), buf.size()) == 0);
		buf.pop_back();
		mclSize m = mzkpRecursiveSNARKGetSerializedByteSize(s);
		std::vector<uint8_t> sbuf(m);
		CYBOZU_TEST_EQUAL(mzkpRecursiveSNARKSerialize(sbuf.data(), m, s), m);
		mzkpRecursiveSNARK *s2 = mzkpRecursiveSNARKDeserialize(sbuf.data(), m);
		CYBOZU_TEST_ASSERT(s2 != 0);
		CYBOZU_TEST_EQUAL(mzkpRecursiveSNARKGetArity(s2), 1u);
		CYBOZU_TEST_EQUAL(mzkpGetNumSteps(s2), numSteps);
		CYBOZU_TEST_EQUAL(mzkpVerify(&zOut, s2, pp2, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
		// continue
		CYBOZU_TEST_EQUAL(mzkpProveStep(s2, pp2, step), 1);
		cubic(&expect, &expect);
		CYBOZU_TEST_EQUAL(mzkpVerify(&zOut, s2, pp, numSteps + 1, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
		CYBOZU_TEST_ASSERT(mzkpRecursiveSNARKDeserialize(sbuf.data(), m - 1) == 0);
		sbuf.push_back(0); // an extra byte is rejected
		CYBOZU_TEST_ASSERT(mzkpRecursiveSNARKDeserialize(sbuf.data(), sbuf.size()) == 0);
		sbuf.pop_back();
		mzkpRecursiveSNARKDestroy(s2);
		mzkpPublicParamsDestroy(pp2);
	}
	// compressed SNARK
	{
		mzkpCompressedSNARK *c = mzkpCompressedSNARKProve(pp, s);
		CYBOZU_TEST_ASSERT(c != 0);
		mclBnFr z, zIVC;
		CYBOZU_TEST_EQUAL(mzkpVerify(&zIVC, s, pp, numSteps, &z0), 1); // expect was advanced by s2 above
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, pp, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, pp, numSteps + 1, &z0), 0);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, pp, numSteps, &badZ0), 0);
		mclSize n = mzkpCompressedSNARKGetSerializedByteSize(c);
		CYBOZU_TEST_ASSERT(n > 0 && n < 20000);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKSerialize(buf.data(), n, c), n);
		mzkpCompressedSNARK *c2 = mzkpCompressedSNARKDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(c2 != 0);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, pp, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mzkpCompressedSNARKDeserialize(buf.data(), n - 1) == 0);
		buf.push_back(0); // an extra byte is rejected
		CYBOZU_TEST_ASSERT(mzkpCompressedSNARKDeserialize(buf.data(), buf.size()) == 0);
		buf.pop_back();
		mzkpCompressedSNARKDestroy(c2);
		mzkpCompressedSNARKDestroy(c);
	}
	// KZG public parameters (insecure SRS) and the HyperKZG compressed SNARK
	{
		mzkpPublicParams *ppk = mzkpPublicParamsCreateKZG(step, 0);
		CYBOZU_TEST_ASSERT(ppk != 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsKZG(ppk), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsKZG(pp), 0);
		mzkpRecursiveSNARK *sk = mzkpRecursiveSNARKCreate(ppk, step, &z0);
		CYBOZU_TEST_ASSERT(sk != 0);
		for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_EQUAL(mzkpProveStep(sk, ppk, step), 1);
		mclBnFr zIVC, z;
		CYBOZU_TEST_EQUAL(mzkpVerify(&zIVC, sk, ppk, numSteps, &z0), 1);
		mzkpCompressedSNARK *c = mzkpCompressedSNARKProve(ppk, sk);
		CYBOZU_TEST_ASSERT(c != 0);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, ppk, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
		// a proof of another kind is rejected
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, pp, numSteps, &z0), 0);
		mclSize n = mzkpCompressedSNARKGetSerializedByteSize(c);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKSerialize(buf.data(), n, c), n);
		CYBOZU_TEST_EQUAL(buf[0], 3);
		mzkpCompressedSNARK *c2 = mzkpCompressedSNARKDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(c2 != 0);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, ppk, numSteps, &z0), 1);
		// the default is the opening by one commitment. switch to two commitments
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetKZGOpening(ppk), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetKZGOpening(pp), 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(pp, 2), 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(ppk, 3), 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(ppk, 1), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(ppk, 2), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetKZGOpening(ppk), 2);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsKZG(ppk), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsPreprocessing(ppk), 0);
		// the proof by one commitment is rejected now
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, ppk, numSteps, &z0), 0);
		{
			mzkpCompressedSNARK *c1 = mzkpCompressedSNARKProve(ppk, sk);
			CYBOZU_TEST_ASSERT(c1 != 0);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c1, ppk, numSteps, &z0), 1);
			CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
			mclSize n1 = mzkpCompressedSNARKGetSerializedByteSize(c1);
			CYBOZU_TEST_EQUAL(n1, n + sizeof(mclBnFr)); // one more field element
			std::vector<uint8_t> buf1(n1);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKSerialize(buf1.data(), n1, c1), n1);
			CYBOZU_TEST_EQUAL(buf1[0], 1);
			mzkpCompressedSNARK *c3 = mzkpCompressedSNARKDeserialize(buf1.data(), n1);
			CYBOZU_TEST_ASSERT(c3 != 0);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c3, ppk, numSteps, &z0), 1);
			// back to one commitment
			CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(ppk, 1), 1);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c3, ppk, numSteps, &z0), 0);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, ppk, numSteps, &z0), 1);
			mzkpCompressedSNARKDestroy(c3);
			mzkpCompressedSNARKDestroy(c1);
			buf1[0] = 5;
			CYBOZU_TEST_ASSERT(mzkpCompressedSNARKDeserialize(buf1.data(), n1) == 0);
		}
		mzkpCompressedSNARKDestroy(c2);
		mzkpCompressedSNARKDestroy(c);
		mzkpRecursiveSNARKDestroy(sk);
		mzkpPublicParamsDestroy(ppk);
		// a missing ptau file fails
		CYBOZU_TEST_ASSERT(mzkpPublicParamsCreateKZG(step, "/nonexistent/file.ptau") == 0);
	}
	// the preprocessing SNARK (insecure SRS of sparkSize points)
	{
		mzkpPublicParams *ppp = mzkpPublicParamsCreateKZGEx(step, 0, 1);
		CYBOZU_TEST_ASSERT(ppp != 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsKZG(ppp), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsPreprocessing(ppp), 1);
		mzkpRecursiveSNARK *sp = mzkpRecursiveSNARKCreate(ppp, step, &z0);
		CYBOZU_TEST_ASSERT(sp != 0);
		for (uint64_t i = 0; i < 2; i++) CYBOZU_TEST_EQUAL(mzkpProveStep(sp, ppp, step), 1);
		mclBnFr zIVC, z;
		CYBOZU_TEST_EQUAL(mzkpVerify(&zIVC, sp, ppp, 2, &z0), 1);
		mzkpCompressedSNARK *c = mzkpCompressedSNARKProve(ppp, sp);
		CYBOZU_TEST_ASSERT(c != 0);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c, ppp, 2, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
		mclSize n = mzkpCompressedSNARKGetSerializedByteSize(c);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKSerialize(buf.data(), n, c), n);
		CYBOZU_TEST_EQUAL(buf[0], 4);
		mzkpCompressedSNARK *c2 = mzkpCompressedSNARKDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(c2 != 0);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, ppp, 2, &z0), 1);
		// the pp round trip keeps the kind
		mclSize m = mzkpPublicParamsGetSerializedByteSize(ppp);
		std::vector<uint8_t> pbuf(m);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSerialize(pbuf.data(), m, ppp), m);
		mzkpPublicParams *ppp2 = mzkpPublicParamsDeserialize(pbuf.data(), m);
		CYBOZU_TEST_ASSERT(ppp2 != 0);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsPreprocessing(ppp2), 1);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, ppp2, 2, &z0), 1);
		// the opening by two commitments (the keys are converted without the preprocessing)
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetKZGOpening(ppp2), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(ppp2, 2), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsIsPreprocessing(ppp2), 1);
		CYBOZU_TEST_EQUAL(mzkpPublicParamsGetKZGOpening(ppp2), 2);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, ppp2, 2, &z0), 0);
		{
			mzkpCompressedSNARK *c1 = mzkpCompressedSNARKProve(ppp2, sp);
			CYBOZU_TEST_ASSERT(c1 != 0);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c1, ppp2, 2, &z0), 1);
			CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
			mclSize n1 = mzkpCompressedSNARKGetSerializedByteSize(c1);
			CYBOZU_TEST_EQUAL(n1, n + sizeof(mclBnFr)); // one more field element
			std::vector<uint8_t> buf1(n1);
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKSerialize(buf1.data(), n1, c1), n1);
			CYBOZU_TEST_EQUAL(buf1[0], 2);
			// the other pp is still for one commitment
			CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c1, ppp, 2, &z0), 0);
			mzkpCompressedSNARKDestroy(c1);
		}
		CYBOZU_TEST_EQUAL(mzkpPublicParamsSetKZGOpening(ppp2, 1), 1);
		CYBOZU_TEST_EQUAL(mzkpCompressedSNARKVerify(&z, c2, ppp2, 2, &z0), 1);
		mzkpPublicParamsDestroy(ppp2);
		mzkpCompressedSNARKDestroy(c2);
		mzkpCompressedSNARKDestroy(c);
		mzkpRecursiveSNARKDestroy(sp);
		mzkpPublicParamsDestroy(ppp);
	}
	// the witness callback was called at the base step and at each step
	// setup + init + (numSteps - 1) + the step of s2 ; KZG : 2 setups + init + (numSteps - 1) ; the failing CreateKZG : 1 setup ; PP : 2 setups + init + 1 step
	CYBOZU_TEST_EQUAL(count, int(numSteps) + 2 + 2 + int(numSteps) + 1 + 4);
	mzkpRecursiveSNARKDestroy(s);
	mzkpPublicParamsDestroy(pp);
	mzkpStepCircuitDestroy(step);
}
