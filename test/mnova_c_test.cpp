/*
	test of the C API (this file uses only mnova.h)
*/
#include <mnova/mnova.h>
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
	CYBOZU_TEST_EQUAL(mnovaInit(MCLBN_COMPILED_TIME_VAR), 1);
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
	mnovaStepCircuitR1CS c;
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
	mnovaStepCircuit *step = mnovaStepCircuitCreate(&c);
	CYBOZU_TEST_ASSERT(step != 0);
	CYBOZU_TEST_EQUAL(mnovaStepCircuitGetArity(step), 1u);
	// an invalid index
	{
		mnovaStepCircuitR1CS bad = c;
		const uint32_t badIdx[] = { 5 };
		bad.zOutIdx = badIdx;
		CYBOZU_TEST_ASSERT(mnovaStepCircuitCreate(&bad) == 0);
	}
	mnovaPublicParams *pp = mnovaPublicParamsCreate(step);
	CYBOZU_TEST_ASSERT(pp != 0);
	CYBOZU_TEST_EQUAL(mnovaPublicParamsGetArity(pp), 1u);
	printf("numCons primary=%u secondary=%u\n", mnovaPublicParamsGetNumCons(pp, 1), mnovaPublicParamsGetNumCons(pp, 0));
	CYBOZU_TEST_ASSERT(mnovaPublicParamsGetNumCons(pp, 1) > 10000);
	mclBnFr digest;
	mnovaPublicParamsGetDigest(&digest, pp);
	CYBOZU_TEST_ASSERT(!mclBnFr_isZero(&digest));

	mclBnFr z0, expect, zOut;
	mclBnFr_setInt(&z0, 3);
	mnovaRecursiveSNARK *s = mnovaRecursiveSNARKCreate(pp, step, &z0);
	CYBOZU_TEST_ASSERT(s != 0);
	CYBOZU_TEST_EQUAL(mnovaGetNumSteps(s), 0u);
	expect = z0;
	const uint64_t numSteps = 3;
	for (uint64_t i = 0; i < numSteps; i++) {
		CYBOZU_TEST_EQUAL(mnovaProveStep(s, pp, step), 1);
		cubic(&expect, &expect);
		CYBOZU_TEST_EQUAL(mnovaGetNumSteps(s), i + 1);
		mnovaGetOutputs(&zOut, s);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
	}
	CYBOZU_TEST_EQUAL(mnovaVerify(&zOut, s, pp, numSteps, &z0), 1);
	// the result does not depend on the number of threads (0 : back to the default)
	{
		const uint32_t tbl[] = { 1, 3, 0 };
		for (size_t i = 0; i < sizeof(tbl) / sizeof(tbl[0]); i++) {
			mnovaSetNumThreads(tbl[i]);
			mclBnFr z;
			CYBOZU_TEST_EQUAL(mnovaVerify(&z, s, pp, numSteps, &z0), 1);
			CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zOut));
		}
	}
	// the kept buffers may be freed at any time between the calls
	mnovaFreeBuffers();
	{
		mclBnFr z;
		CYBOZU_TEST_EQUAL(mnovaVerify(&z, s, pp, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zOut));
	}
	CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
	CYBOZU_TEST_EQUAL(mnovaVerify(&zOut, s, pp, numSteps + 1, &z0), 0);
	mclBnFr badZ0;
	mclBnFr_setInt(&badZ0, 4);
	CYBOZU_TEST_EQUAL(mnovaVerify(&zOut, s, pp, numSteps, &badZ0), 0);
	// serialize / deserialize
	{
		mclSize n = mnovaPublicParamsGetSerializedByteSize(pp);
		CYBOZU_TEST_ASSERT(n > 0);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSerialize(buf.data(), n, pp), n);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSerialize(buf.data(), n - 1, pp), 0u);
		mnovaPublicParams *pp2 = mnovaPublicParamsDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(pp2 != 0);
		mclBnFr d2;
		mnovaPublicParamsGetDigest(&d2, pp2);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&digest, &d2));
		CYBOZU_TEST_ASSERT(mnovaPublicParamsDeserialize(buf.data(), n - 1) == 0);
		mclSize m = mnovaRecursiveSNARKGetSerializedByteSize(s);
		std::vector<uint8_t> sbuf(m);
		CYBOZU_TEST_EQUAL(mnovaRecursiveSNARKSerialize(sbuf.data(), m, s), m);
		mnovaRecursiveSNARK *s2 = mnovaRecursiveSNARKDeserialize(sbuf.data(), m);
		CYBOZU_TEST_ASSERT(s2 != 0);
		CYBOZU_TEST_EQUAL(mnovaGetNumSteps(s2), numSteps);
		CYBOZU_TEST_EQUAL(mnovaVerify(&zOut, s2, pp2, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
		// continue
		CYBOZU_TEST_EQUAL(mnovaProveStep(s2, pp2, step), 1);
		cubic(&expect, &expect);
		CYBOZU_TEST_EQUAL(mnovaVerify(&zOut, s2, pp, numSteps + 1, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&zOut, &expect));
		CYBOZU_TEST_ASSERT(mnovaRecursiveSNARKDeserialize(sbuf.data(), m - 1) == 0);
		mnovaRecursiveSNARKDestroy(s2);
		mnovaPublicParamsDestroy(pp2);
	}
	// compressed SNARK
	{
		mnovaCompressedSNARK *c = mnovaCompressedSNARKProve(pp, s);
		CYBOZU_TEST_ASSERT(c != 0);
		mclBnFr z, zIVC;
		CYBOZU_TEST_EQUAL(mnovaVerify(&zIVC, s, pp, numSteps, &z0), 1); // expect was advanced by s2 above
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, pp, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, pp, numSteps + 1, &z0), 0);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, pp, numSteps, &badZ0), 0);
		mclSize n = mnovaCompressedSNARKGetSerializedByteSize(c);
		CYBOZU_TEST_ASSERT(n > 0 && n < 20000);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKSerialize(buf.data(), n, c), n);
		mnovaCompressedSNARK *c2 = mnovaCompressedSNARKDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(c2 != 0);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, pp, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mnovaCompressedSNARKDeserialize(buf.data(), n - 1) == 0);
		mnovaCompressedSNARKDestroy(c2);
		mnovaCompressedSNARKDestroy(c);
	}
	// KZG public parameters (insecure SRS) and the HyperKZG compressed SNARK
	{
		mnovaPublicParams *ppk = mnovaPublicParamsCreateKZG(step, 0);
		CYBOZU_TEST_ASSERT(ppk != 0);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsKZG(ppk), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsKZG(pp), 0);
		mnovaRecursiveSNARK *sk = mnovaRecursiveSNARKCreate(ppk, step, &z0);
		CYBOZU_TEST_ASSERT(sk != 0);
		for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_EQUAL(mnovaProveStep(sk, ppk, step), 1);
		mclBnFr zIVC, z;
		CYBOZU_TEST_EQUAL(mnovaVerify(&zIVC, sk, ppk, numSteps, &z0), 1);
		mnovaCompressedSNARK *c = mnovaCompressedSNARKProve(ppk, sk);
		CYBOZU_TEST_ASSERT(c != 0);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, ppk, numSteps, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
		// a proof of another kind is rejected
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, pp, numSteps, &z0), 0);
		mclSize n = mnovaCompressedSNARKGetSerializedByteSize(c);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKSerialize(buf.data(), n, c), n);
		CYBOZU_TEST_EQUAL(buf[0], 3);
		mnovaCompressedSNARK *c2 = mnovaCompressedSNARKDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(c2 != 0);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, ppk, numSteps, &z0), 1);
		// the default is the opening by one commitment. switch to two commitments
		CYBOZU_TEST_EQUAL(mnovaPublicParamsGetKZGOpening(ppk), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsGetKZGOpening(pp), 0);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(pp, 2), 0);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(ppk, 3), 0);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(ppk, 1), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(ppk, 2), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsGetKZGOpening(ppk), 2);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsKZG(ppk), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsPreprocessing(ppk), 0);
		// the proof by one commitment is rejected now
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, ppk, numSteps, &z0), 0);
		{
			mnovaCompressedSNARK *c1 = mnovaCompressedSNARKProve(ppk, sk);
			CYBOZU_TEST_ASSERT(c1 != 0);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c1, ppk, numSteps, &z0), 1);
			CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
			mclSize n1 = mnovaCompressedSNARKGetSerializedByteSize(c1);
			CYBOZU_TEST_EQUAL(n1, n + sizeof(mclBnFr)); // one more field element
			std::vector<uint8_t> buf1(n1);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKSerialize(buf1.data(), n1, c1), n1);
			CYBOZU_TEST_EQUAL(buf1[0], 1);
			mnovaCompressedSNARK *c3 = mnovaCompressedSNARKDeserialize(buf1.data(), n1);
			CYBOZU_TEST_ASSERT(c3 != 0);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c3, ppk, numSteps, &z0), 1);
			// back to one commitment
			CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(ppk, 1), 1);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c3, ppk, numSteps, &z0), 0);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, ppk, numSteps, &z0), 1);
			mnovaCompressedSNARKDestroy(c3);
			mnovaCompressedSNARKDestroy(c1);
			buf1[0] = 5;
			CYBOZU_TEST_ASSERT(mnovaCompressedSNARKDeserialize(buf1.data(), n1) == 0);
		}
		mnovaCompressedSNARKDestroy(c2);
		mnovaCompressedSNARKDestroy(c);
		mnovaRecursiveSNARKDestroy(sk);
		mnovaPublicParamsDestroy(ppk);
		// a missing ptau file fails
		CYBOZU_TEST_ASSERT(mnovaPublicParamsCreateKZG(step, "/nonexistent/file.ptau") == 0);
	}
	// the preprocessing SNARK (insecure SRS of sparkSize points)
	{
		mnovaPublicParams *ppp = mnovaPublicParamsCreateKZGEx(step, 0, 1);
		CYBOZU_TEST_ASSERT(ppp != 0);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsKZG(ppp), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsPreprocessing(ppp), 1);
		mnovaRecursiveSNARK *sp = mnovaRecursiveSNARKCreate(ppp, step, &z0);
		CYBOZU_TEST_ASSERT(sp != 0);
		for (uint64_t i = 0; i < 2; i++) CYBOZU_TEST_EQUAL(mnovaProveStep(sp, ppp, step), 1);
		mclBnFr zIVC, z;
		CYBOZU_TEST_EQUAL(mnovaVerify(&zIVC, sp, ppp, 2, &z0), 1);
		mnovaCompressedSNARK *c = mnovaCompressedSNARKProve(ppp, sp);
		CYBOZU_TEST_ASSERT(c != 0);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c, ppp, 2, &z0), 1);
		CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
		mclSize n = mnovaCompressedSNARKGetSerializedByteSize(c);
		std::vector<uint8_t> buf(n);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKSerialize(buf.data(), n, c), n);
		CYBOZU_TEST_EQUAL(buf[0], 4);
		mnovaCompressedSNARK *c2 = mnovaCompressedSNARKDeserialize(buf.data(), n);
		CYBOZU_TEST_ASSERT(c2 != 0);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, ppp, 2, &z0), 1);
		// the pp round trip keeps the kind
		mclSize m = mnovaPublicParamsGetSerializedByteSize(ppp);
		std::vector<uint8_t> pbuf(m);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSerialize(pbuf.data(), m, ppp), m);
		mnovaPublicParams *ppp2 = mnovaPublicParamsDeserialize(pbuf.data(), m);
		CYBOZU_TEST_ASSERT(ppp2 != 0);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsPreprocessing(ppp2), 1);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, ppp2, 2, &z0), 1);
		// the opening by two commitments (the keys are converted without the preprocessing)
		CYBOZU_TEST_EQUAL(mnovaPublicParamsGetKZGOpening(ppp2), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(ppp2, 2), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsIsPreprocessing(ppp2), 1);
		CYBOZU_TEST_EQUAL(mnovaPublicParamsGetKZGOpening(ppp2), 2);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, ppp2, 2, &z0), 0);
		{
			mnovaCompressedSNARK *c1 = mnovaCompressedSNARKProve(ppp2, sp);
			CYBOZU_TEST_ASSERT(c1 != 0);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c1, ppp2, 2, &z0), 1);
			CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z, &zIVC));
			mclSize n1 = mnovaCompressedSNARKGetSerializedByteSize(c1);
			CYBOZU_TEST_EQUAL(n1, n + sizeof(mclBnFr)); // one more field element
			std::vector<uint8_t> buf1(n1);
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKSerialize(buf1.data(), n1, c1), n1);
			CYBOZU_TEST_EQUAL(buf1[0], 2);
			// the other pp is still for one commitment
			CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c1, ppp, 2, &z0), 0);
			mnovaCompressedSNARKDestroy(c1);
		}
		CYBOZU_TEST_EQUAL(mnovaPublicParamsSetKZGOpening(ppp2, 1), 1);
		CYBOZU_TEST_EQUAL(mnovaCompressedSNARKVerify(&z, c2, ppp2, 2, &z0), 1);
		mnovaPublicParamsDestroy(ppp2);
		mnovaCompressedSNARKDestroy(c2);
		mnovaCompressedSNARKDestroy(c);
		mnovaRecursiveSNARKDestroy(sp);
		mnovaPublicParamsDestroy(ppp);
	}
	// the witness callback was called at the base step and at each step
	// setup + init + (numSteps - 1) + the step of s2 ; KZG : 2 setups + init + (numSteps - 1) ; the failing CreateKZG : 1 setup ; PP : 2 setups + init + 1 step
	CYBOZU_TEST_EQUAL(count, int(numSteps) + 2 + 2 + int(numSteps) + 1 + 4);
	mnovaRecursiveSNARKDestroy(s);
	mnovaPublicParamsDestroy(pp);
	mnovaStepCircuitDestroy(step);
}
