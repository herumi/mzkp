#include <mnova/nova.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <stdio.h>

using namespace mnova;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	bool b;
	init(&b);
	CYBOZU_TEST_ASSERT(b);
	CYBOZU_TEST_ASSERT(initPoseidon());
}

// the recorded shape is satisfied by the recorded witness
template<class F>
void checkShape(const ConstraintSystem<F>& cs)
{
	CYBOZU_TEST_ASSERT(cs.ok);
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	std::vector<F> W, X;
	cs.getWitness(W, X);
	CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), F(1), X.data(), 0));
}

template<class F>
void testPoseidon()
{
	typedef typename PoseidonOf<F>::type P;
	const size_t ns[] = { 0, 1, 2, 8, 9, 20, 33 };
	for (size_t k = 0; k < sizeof(ns) / sizeof(ns[0]); k++) {
		const size_t n = ns[k];
		ConstraintSystem<F> cs(true);
		std::vector<F> in(n);
		std::vector<Lin<F> > inL(n);
		for (size_t i = 0; i < n; i++) {
			setRand(in[i]);
			inL[i] = cs.allocLin(in[i]);
		}
		Lin<F> out;
		PoseidonGadget<F>::hash(cs, out, inL);
		F expect;
		P::hash(expect, in.data(), n);
		CYBOZU_TEST_EQUAL(out.value, expect);
		checkShape(cs);
		if (n == 20) printf("poseidon n=%zu numCons=%u\n", n, cs.numCons() - uint32_t(n) * 0);
	}
}

CYBOZU_TEST_AUTO(poseidon)
{
	testPoseidon<mcl::Fr>();
	testPoseidon<mcl::Fp>();
}

template<class E>
void randPoint(typename E::Point& P)
{
	typename E::Scalar s;
	setRand(s);
	E::Point::mul(P, E::getBasePoint(), s);
}

// 128-bit random scalar as bits and as a field element of S
template<class F, class S>
void randChallenge(ConstraintSystem<F>& cs, std::vector<Lin<F> >& bits, S& r, uint8_t buf[32])
{
	memset(buf, 0, 32);
	for (size_t i = 0; i < CHALLENGE_BIT / 8; i++) buf[i] = uint8_t(g_rg.get32());
	bits.resize(CHALLENGE_BIT);
	for (size_t i = 0; i < CHALLENGE_BIT; i++) {
		bits[i] = cs.allocBit((buf[i / 8] >> (i % 8)) & 1);
	}
	bool b;
	r.setArray(&b, buf, CHALLENGE_BIT / 8);
	CYBOZU_TEST_ASSERT(b);
}

template<class E>
void testPoint()
{
	typedef typename E::Base F;
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	typedef PointGadget<G> PG;
	typedef typename PG::Point Point;
	ConstraintSystem<F> cs(true);
	G P, Q, R;
	randPoint<E>(P);
	randPoint<E>(Q);
	Point pP, pQ, pR;
	PG::alloc(cs, pP, P);
	PG::alloc(cs, pQ, Q);
	G t;
	PG::toNative(t, pP);
	CYBOZU_TEST_EQUAL(t, P);
	// dbl
	PG::dbl(cs, pR, pP);
	PG::toNative(t, pR);
	G::dbl(R, P);
	CYBOZU_TEST_EQUAL(t, R);
	// incomplete add
	PG::addIncomplete(cs, pR, pP, pQ);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, P + Q);
	// complete add : all cases
	uint32_t c0 = cs.numCons();
	PG::addComplete(cs, pR, pP, pQ);
	printf("addComplete numCons=%u\n", cs.numCons() - c0);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, P + Q);
	PG::addComplete(cs, pR, pP, pP);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, P + P);
	Point pNegP;
	PG::neg(pNegP, pP);
	PG::addComplete(cs, pR, pP, pNegP);
	PG::toNative(t, pR);
	CYBOZU_TEST_ASSERT(t.isZero());
	Point pInf;
	G inf;
	inf.clear();
	PG::alloc(cs, pInf, inf);
	PG::addComplete(cs, pR, pInf, pQ);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, Q);
	PG::addComplete(cs, pR, pP, pInf);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, P);
	PG::addComplete(cs, pR, pInf, pInf);
	PG::toNative(t, pR);
	CYBOZU_TEST_ASSERT(t.isZero());
	// aliasing
	pR = pP;
	PG::addComplete(cs, pR, pR, pQ);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, P + Q);
	// scalar mul
	std::vector<Lin<F> > bits;
	S r;
	uint8_t buf[32];
	randChallenge(cs, bits, r, buf);
	c0 = cs.numCons();
	PG::scalarMul(cs, pR, pP, bits);
	printf("scalarMul numCons=%u\n", cs.numCons() - c0);
	PG::toNative(t, pR);
	G::mul(R, P, r);
	CYBOZU_TEST_EQUAL(t, R);
	// k = 0, 1, 2^128 - 1
	std::vector<Lin<F> > zeroBits(CHALLENGE_BIT), oneBits(CHALLENGE_BIT), maxBits(CHALLENGE_BIT);
	for (size_t i = 0; i < CHALLENGE_BIT; i++) {
		zeroBits[i] = cs.allocBit(false);
		oneBits[i] = cs.allocBit(i == 0);
		maxBits[i] = cs.allocBit(true);
	}
	PG::scalarMul(cs, pR, pP, zeroBits);
	PG::toNative(t, pR);
	CYBOZU_TEST_ASSERT(t.isZero());
	PG::scalarMul(cs, pR, pP, oneBits);
	PG::toNative(t, pR);
	CYBOZU_TEST_EQUAL(t, P);
	PG::scalarMul(cs, pR, pP, maxBits);
	PG::toNative(t, pR);
	S maxS;
	memset(buf, 0xff, CHALLENGE_BIT / 8);
	{
		bool b;
		maxS.setArray(&b, buf, CHALLENGE_BIT / 8);
		CYBOZU_TEST_ASSERT(b);
	}
	G::mul(R, P, maxS);
	CYBOZU_TEST_EQUAL(t, R);
	// P = infinity
	PG::scalarMul(cs, pR, pInf, bits);
	PG::toNative(t, pR);
	CYBOZU_TEST_ASSERT(t.isZero());
	// scalar mul with the GLV endomorphism : R = [(2 k1 + 1) + lambda (2 k2 + 1)] P for the challenge c = k1 + 2^64 k2
	{
		const size_t n = CHALLENGE_BIT / 2;
		std::vector<Lin<F> > cBits;
		S c, rg;
		randChallenge(cs, cBits, c, buf);
		c0 = cs.numCons();
		PG::scalarMulGLV(cs, pR, pP, cBits.data(), n, E::glvBeta());
		printf("scalarMulGLV numCons=%u\n", cs.numCons() - c0);
		PG::toNative(t, pR);
		mnova::local::challengeToGLVScalar<E>(rg, c);
		G::mul(R, P, rg);
		CYBOZU_TEST_EQUAL(t, R);
		// with the shared products
		std::vector<Lin<F> > andBits(n);
		for (size_t i = 0; i < n; i++) cs.mul(andBits[i], cBits[i], cBits[n + i]);
		c0 = cs.numCons();
		PG::scalarMulGLV(cs, pR, pP, cBits.data(), n, E::glvBeta(), andBits.data());
		printf("scalarMulGLV (shared andBits) numCons=%u\n", cs.numCons() - c0);
		PG::toNative(t, pR);
		CYBOZU_TEST_EQUAL(t, R);
		// c = 0 (r = 1 + lambda), c = 1 (r = 3 + lambda), c = 2^128 - 1 (r = (2^65 - 1)(1 + lambda))
		PG::scalarMulGLV(cs, pR, pP, zeroBits.data(), n, E::glvBeta());
		PG::toNative(t, pR);
		S e = E::glvLambda() + 1;
		G::mul(R, P, e);
		CYBOZU_TEST_EQUAL(t, R);
		PG::scalarMulGLV(cs, pR, pP, oneBits.data(), n, E::glvBeta());
		PG::toNative(t, pR);
		G::mul(R, P, e + 2);
		CYBOZU_TEST_EQUAL(t, R);
		PG::scalarMulGLV(cs, pR, pP, maxBits.data(), n, E::glvBeta());
		PG::toNative(t, pR);
		mnova::local::challengeToGLVScalar<E>(rg, maxS);
		S e2 = 1;
		for (size_t i = 0; i < 65; i++) e2 += e2;
		e2 -= 1;
		CYBOZU_TEST_EQUAL(rg, e2 * e);
		G::mul(R, P, rg);
		CYBOZU_TEST_EQUAL(t, R);
		// P = infinity
		PG::scalarMulGLV(cs, pR, pInf, cBits.data(), n, E::glvBeta());
		PG::toNative(t, pR);
		CYBOZU_TEST_ASSERT(t.isZero());
	}
	checkShape(cs);
	// a point not on the curve is rejected
	{
		ConstraintSystem<F> cs2(false);
		G bad;
		bad.x = 1;
		bad.y = 3;
		bad.z = 1;
		Point pBad;
		PG::alloc(cs2, pBad, bad);
		CYBOZU_TEST_ASSERT(!cs2.ok);
	}
}

CYBOZU_TEST_AUTO(point)
{
	testPoint<GrumpkinEngine>(); // GG in the circuit over Fr
	testPoint<BnEngine>(); // G1 in the circuit over Fp
}

template<class E>
void testLimbs()
{
	typedef typename E::Base F;
	typedef typename E::Scalar S;
	typedef LimbsGadget<F> LG;
	typedef typename LG::Limbs Limbs;
	typedef typename LG::Chunks Chunks;
	const mcl::Vint& q = S::getOp().mp;
	for (int cases = 0; cases < 6; cases++) {
		ConstraintSystem<F> cs(true);
		S X, x, r;
		setRand(X);
		setRand(x);
		if (cases == 1) X.clear();
		if (cases == 2) x.clear();
		if (cases == 4) { X = -1; x = -1; }
		Chunks lX, lN;
		Limbs lx;
		LG::allocChunks(cs, lX, X, true);
		LG::alloc(cs, lx, x);
		S back;
		LG::toNative(back, lX);
		CYBOZU_TEST_EQUAL(back, X);
		// chunks <-> limbs
		{
			Limbs t;
			LG::limbsFromChunks(cs, t, lX);
			LG::toNative(back, t);
			CYBOZU_TEST_EQUAL(back, X);
			Chunks c;
			LG::toChunks(c, t);
			CYBOZU_TEST_EQUAL(c.c[0].value, lX.c[0].value);
			CYBOZU_TEST_EQUAL(c.c[1].value, lX.c[1].value);
		}
		std::vector<Lin<F> > bits;
		uint8_t buf[32];
		randChallenge(cs, bits, r, buf);
		if (cases == 3) {
			for (size_t i = 0; i < CHALLENGE_BIT; i++) bits[i] = cs.allocBit(false);
			r.clear();
		}
		if (cases == 4) {
			for (size_t i = 0; i < CHALLENGE_BIT; i++) bits[i] = cs.allocBit(true);
			memset(buf, 0xff, CHALLENGE_BIT / 8);
			bool b;
			r.setArray(&b, buf, CHALLENGE_BIT / 8);
		}
		uint32_t c0 = cs.numCons();
		LG::foldMod(cs, lN, lX, lx, bits.data(), q);
		if (cases == 0) printf("foldMod numCons=%u\n", cs.numCons() - c0);
		LG::toNative(back, lN);
		CYBOZU_TEST_EQUAL(back, X + r * x);
		// toLin is the value mod p
		Lin<F> v;
		LG::toLin(v, lx);
		F expect;
		{
			mcl::Vint t;
			LG::toVint(t, lx);
			t %= F::getOp().mp;
			bool b;
			expect.setMpz(&b, t);
			CYBOZU_TEST_ASSERT(b);
		}
		CYBOZU_TEST_EQUAL(v.value, expect);
		checkShape(cs);
	}
}

CYBOZU_TEST_AUTO(limbs)
{
	testLimbs<GrumpkinEngine>();
	testLimbs<BnEngine>();
}

template<class E>
void randRelaxed(RelaxedR1CSInstance<E>& U)
{
	randPoint<E>(U.commW);
	randPoint<E>(U.commE);
	U.X.resize(2);
	setRand(U.X[0]);
	setRand(U.X[1]);
	uint8_t buf[32];
	memset(buf, 0, 32);
	for (int i = 0; i < 12; i++) buf[i] = uint8_t(g_rg.get32()); // u < 2^96
	bool b;
	U.u.setArray(&b, buf, 32);
	assert(b);
}

template<class E>
void randStrict(R1CSInstance<E>& u)
{
	randPoint<E>(u.commW);
	u.X.resize(2);
	setRand(u.X[0]);
	setRand(u.X[1]);
}

template<class E>
void testInstance()
{
	typedef typename E::Base F;
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	typedef InstanceGadget<E> IG;
	typedef typename IG::Relaxed Relaxed;
	typedef typename IG::Strict Strict;
	typedef typename IG::Point Point;
	ConstraintSystem<F> cs(true);
	RelaxedR1CSInstance<E> U;
	R1CSInstance<E> u;
	G T;
	randRelaxed(U);
	randStrict(u);
	randPoint<E>(T);
	S ppDigest;
	setRand(ppDigest);
	ppDigest.setArrayMask(ppDigest.getUnit(), ppDigest.getUnitSize()); // any value < 2^254 ; make it < 2^HASH_BIT
	{
		uint8_t buf[FIELD_BYTE];
		local::toLE(buf, ppDigest);
		buf[31] &= HASH_TOP_MASK;
		bool b;
		ppDigest.setArray(&b, buf, 32);
		assert(b);
	}
	Relaxed cU;
	Strict cu;
	Point cT;
	IG::alloc(cs, cU, U);
	IG::alloc(cs, cu, u);
	IG::PG::alloc(cs, cT, T);
	F d;
	CYBOZU_TEST_ASSERT(local::convertField(d, ppDigest));
	Lin<F> cd = cs.allocLin(d);
	// round trip
	RelaxedR1CSInstance<E> U2;
	IG::toNative(U2, cU);
	CYBOZU_TEST_ASSERT(U == U2);
	// the challenge agrees with the native one
	std::vector<Lin<F> > rBits;
	uint32_t c0 = cs.numCons();
	IG::computeChallenge(cs, rBits, cd, cU, cu, cT);
	printf("computeChallenge numCons=%u\n", cs.numCons() - c0);
	S r;
	NIFS<E>::computeChallenge(r, ppDigest, U, u, T);
	{
		uint8_t buf[32];
		memset(buf, 0, 32);
		for (size_t i = 0; i < CHALLENGE_BIT; i++) {
			if (!rBits[i].value.isZero()) buf[i / 8] |= uint8_t(1 << (i % 8));
		}
		S r2;
		bool b;
		r2.setArray(&b, buf, 32);
		CYBOZU_TEST_ASSERT(b);
		CYBOZU_TEST_EQUAL(r, r2);
	}
	// fold agrees with the native one
	c0 = cs.numCons();
	Relaxed cOut;
	IG::fold(cs, cOut, cU, cu, cT, rBits);
	printf("fold numCons=%u\n", cs.numCons() - c0);
	RelaxedR1CSInstance<E> expect = U;
	expect.fold(u, T, r);
	IG::toNative(U2, cOut);
	CYBOZU_TEST_ASSERT(U2 == expect);
	// nifsVerify
	c0 = cs.numCons();
	IG::nifsVerify(cs, cOut, cd, cU, cu, cT);
	printf("nifsVerify numCons=%u\n", cs.numCons() - c0);
	NIFS<E>::verify(expect, ppDigest, U, u, T);
	IG::toNative(U2, cOut);
	CYBOZU_TEST_ASSERT(U2 == expect);
	// fold from the default instance (W = E = infinity, u = 0, X = 0)
	Relaxed cDef;
	IG::setDefault(cDef, 2);
	RelaxedR1CSInstance<E> def;
	def.commW.clear();
	def.commE.clear();
	def.u.clear();
	def.X.resize(2);
	def.X[0].clear();
	def.X[1].clear();
	IG::nifsVerify(cs, cOut, cd, cDef, cu, cT);
	NIFS<E>::verify(expect, ppDigest, def, u, T);
	IG::toNative(U2, cOut);
	CYBOZU_TEST_ASSERT(U2 == expect);
	// select
	Lin<F> one = cs.allocBit(true);
	IG::select(cs, cOut, one, cDef, cU);
	IG::toNative(U2, cOut);
	CYBOZU_TEST_ASSERT(U2 == def);
	checkShape(cs);
	printf("total numCons=%u numVars=%u\n", cs.numCons(), cs.numVars());
}

CYBOZU_TEST_AUTO(instance)
{
	testInstance<GrumpkinEngine>();
	testInstance<BnEngine>();
}

/*
	ScalarInstanceGadget<E> : the instances of E in the circuit over E::Scalar
	the challenge and the folding agree with NIFS<E, ROScalar<E> >
*/
template<class E>
void testScalarInstance()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef ScalarInstanceGadget<E> SG;
	typedef typename SG::Relaxed Relaxed;
	typedef typename SG::Strict Strict;
	typedef typename SG::PointL PointL;
	typedef typename SG::PointC PointC;
	typedef NIFS<E, ROScalar<E> > N;
	ConstraintSystem<F> cs(true);
	RelaxedR1CSInstance<E> U;
	R1CSInstance<E> u;
	G T;
	randRelaxed(U);
	randStrict(u);
	randPoint<E>(T);
	F ppDigest;
	setRand(ppDigest);
	Relaxed cU;
	Strict cu;
	PointL cT;
	SG::alloc(cs, cU, U);
	SG::alloc(cs, cu, u);
	SG::allocPoint(cs, cT, T);
	Lin<F> cd = cs.allocLin(ppDigest);
	// round trip
	RelaxedR1CSInstance<E> U2;
	SG::toNative(U2, cU);
	CYBOZU_TEST_ASSERT(U == U2);
	// the challenge agrees with the native one
	std::vector<Lin<F> > rBits;
	uint32_t c0 = cs.numCons();
	SG::computeChallenge(cs, rBits, cd, cU, cu, cT);
	printf("scalar computeChallenge numCons=%u\n", cs.numCons() - c0);
	F c;
	N::computeChallenge(c, ppDigest, U, u, T);
	Lin<F> cLin;
	ConstraintSystem<F>::fromBits(cLin, rBits.data(), CHALLENGE_BIT);
	CYBOZU_TEST_EQUAL(c, cLin.value);
	// the folding scalar (GLV form) agrees with the native one
	F r;
	N::RO::toScalar(r, c);
	Lin<F> rLin;
	SG::challengeToScalar(rLin, rBits.data());
	CYBOZU_TEST_EQUAL(r, rLin.value);
	CYBOZU_TEST_ASSERT(r != c);
	// fold agrees with the native one (the commitments are given)
	RelaxedR1CSInstance<E> expect = U;
	expect.fold(u, T, r);
	PointL Wl, El;
	SG::allocPoint(cs, Wl, expect.commW);
	SG::allocPoint(cs, El, expect.commE);
	PointC Wc, Ec;
	SG::toChunks(Wc, Wl);
	SG::toChunks(Ec, El);
	c0 = cs.numCons();
	Relaxed cOut;
	SG::fold(cs, cOut, cU, cu, rBits, Wc, Ec);
	printf("scalar fold numCons=%u\n", cs.numCons() - c0);
	SG::toNative(U2, cOut);
	CYBOZU_TEST_ASSERT(U2 == expect);
	// infinity as (0, 0)
	{
		G Z;
		Z.clear();
		PointC cZ;
		SG::allocPoint(cs, cZ, Z, true);
		G back;
		SG::toNative(back, cZ);
		CYBOZU_TEST_ASSERT(back.isZero());
	}
	// select
	Relaxed cDef;
	SG::setDefault(cDef, 2);
	Lin<F> one = cs.allocBit(true);
	SG::select(cs, cOut, one, cDef, cU);
	SG::toNative(U2, cOut);
	RelaxedR1CSInstance<E> def;
	def.setDefault(2);
	CYBOZU_TEST_ASSERT(U2 == def);
	checkShape(cs);
	printf("total numCons=%u numVars=%u\n", cs.numCons(), cs.numVars());
}

CYBOZU_TEST_AUTO(scalarInstance)
{
	testScalarInstance<BnEngine>(); // G1 as chunks in the circuit over Fr
	testScalarInstance<GrumpkinEngine>();
}

// ECCircuit<E> : R1 = P1 + r Q1, R2 = P2 + r Q2 and the public IO
template<class E>
void testECCircuit()
{
	typedef typename E::Base F;
	typedef typename E::Point G;
	typedef ECCircuit<E> EC;
	for (int cases = 0; cases < 4; cases++) {
		typename EC::Inputs in;
		randPoint<E>(in.P1);
		randPoint<E>(in.Q1);
		randPoint<E>(in.P2);
		randPoint<E>(in.Q2);
		{
			uint8_t buf[32];
			memset(buf, 0, 32);
			for (int i = 0; i < 16; i++) buf[i] = uint8_t(g_rg.get32());
			bool b;
			in.c.setArray(&b, buf, 32);
			CYBOZU_TEST_ASSERT(b);
		}
		if (cases == 1) in.setDummy();
		if (cases == 2) { in.P1.clear(); in.Q2.clear(); }
		if (cases == 3) { in.c.clear(); in.P2 = -in.Q2; } // c = 0 (r = 1 + lambda)
		ConstraintSystem<F> cs(true);
		G R1, R2;
		CYBOZU_TEST_ASSERT(EC::synthesize(cs, in, R1, R2));
		G eR1, eR2;
		CYBOZU_TEST_ASSERT(EC::compute(eR1, eR2, in));
		CYBOZU_TEST_EQUAL(R1, eR1);
		CYBOZU_TEST_EQUAL(R2, eR2);
		std::vector<F> X;
		EC::makeIO(X, in, R1, R2);
		CYBOZU_TEST_EQUAL(X.size(), EC::NUM_IO);
		CYBOZU_TEST_EQUAL(cs.numIO(), EC::NUM_IO);
		CYBOZU_TEST_ASSERT(cs.getInputs() == X);
		if (cases == 0) printf("ECCircuit numCons=%u numVars=%u\n", cs.numCons(), cs.numVars());
		checkShape(cs);
	}
	// the special cases of the complete addition : R1 = P1 + r Q1 = infinity (P1 = -r Q1), R2 = 2 r Q2 (P2 = r Q2)
	{
		typename EC::Inputs in;
		randPoint<E>(in.Q1);
		randPoint<E>(in.Q2);
		in.c = 12345;
		typename E::Scalar c, r;
		CYBOZU_TEST_ASSERT(mnova::local::convertField(c, in.c));
		mnova::local::challengeToGLVScalar<E>(r, c);
		G::mul(in.P1, in.Q1, r);
		G::neg(in.P1, in.P1);
		G::mul(in.P2, in.Q2, r);
		ConstraintSystem<F> cs(true);
		G R1, R2;
		CYBOZU_TEST_ASSERT(EC::synthesize(cs, in, R1, R2));
		CYBOZU_TEST_ASSERT(R1.isZero());
		G D;
		G::dbl(D, in.P2);
		CYBOZU_TEST_EQUAL(R2, D);
		checkShape(cs);
	}
}

CYBOZU_TEST_AUTO(ecCircuit)
{
	testECCircuit<BnEngine>(); // G1 in the circuit over Fp
}

// the GLV endomorphism [lambda] (x, y) = (beta x, y) and the folding scalar of the challenge
template<class E>
void testGLV()
{
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	CYBOZU_TEST_ASSERT(mnova::local::checkGLV<E>());
	const S& lambda = E::glvLambda();
	CYBOZU_TEST_ASSERT(lambda * lambda * lambda == 1 && lambda != 1);
	CYBOZU_TEST_ASSERT(E::glvBeta() * E::glvBeta() * E::glvBeta() == 1 && E::glvBeta() != 1);
	for (int i = 0; i < 4; i++) {
		G P, Q, R;
		randPoint<E>(P);
		G::mul(Q, P, lambda);
		P.normalize();
		R = P;
		R.x *= E::glvBeta();
		CYBOZU_TEST_EQUAL(Q, R);
	}
	// r = (2 k1 + 1) + lambda (2 k2 + 1) for c = k1 + 2^64 k2
	S c, r;
	c = 0;
	mnova::local::challengeToGLVScalar<E>(r, c);
	CYBOZU_TEST_EQUAL(r, lambda + 1);
	c = 5;
	mnova::local::challengeToGLVScalar<E>(r, c);
	CYBOZU_TEST_EQUAL(r, lambda + 11);
	S two64 = 1;
	for (size_t i = 0; i < 64; i++) two64 += two64;
	c = two64 * 3 + 1; // k1 = 1, k2 = 3
	mnova::local::challengeToGLVScalar<E>(r, c);
	CYBOZU_TEST_EQUAL(r, lambda * 7 + 3);
	// the scalars of distinct challenges are distinct (a sample)
	S r2;
	c = two64 * 3 + 2;
	mnova::local::challengeToGLVScalar<E>(r2, c);
	CYBOZU_TEST_ASSERT(r != r2);
}

CYBOZU_TEST_AUTO(glv)
{
	testGLV<BnEngine>();
	testGLV<GrumpkinEngine>();
}
