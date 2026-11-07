#include <mnova/nifs.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>

using namespace mnova;

cybozu::XorShift g_rg;

template<class F>
void setRand(F& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	bool b;
	init(&b);
	CYBOZU_TEST_ASSERT(b);
	CYBOZU_TEST_ASSERT(initPoseidon());
}

CYBOZU_TEST_AUTO(convert)
{
	using namespace mcl;
	// Fr -> Fp -> Fr for a 250-bit value
	Fr x;
	x.setStr("0x3ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff");
	Fp y;
	CYBOZU_TEST_ASSERT(mnova::local::convertField(y, x));
	Fr z;
	CYBOZU_TEST_ASSERT(mnova::local::convertField(z, y));
	CYBOZU_TEST_EQUAL(x, z);
	// r - 1 (the modulus of Fr is less than that of Fp) : Fr -> Fp ok, Fp(p - 1) -> Fr fails
	x = -1;
	CYBOZU_TEST_ASSERT(mnova::local::convertField(y, x));
	y = -1;
	CYBOZU_TEST_ASSERT(!mnova::local::convertField(z, y));
	// limbs
	Fp limbs[N_LIMBS];
	x.setStr("0x0123456789abcdeffedcba987654321000112233445566778899aabbccddeeff");
	mnova::local::toLimbs(limbs, x);
	CYBOZU_TEST_EQUAL(limbs[0], Fp("0x8899aabbccddeeff"));
	CYBOZU_TEST_EQUAL(limbs[1], Fp("0x0011223344556677"));
	CYBOZU_TEST_EQUAL(limbs[2], Fp("0xfedcba9876543210"));
	CYBOZU_TEST_EQUAL(limbs[3], Fp("0x0123456789abcdef"));
	// challenge : the lowest 128 bits
	Fr r;
	mnova::local::toChallenge(r, x);
	CYBOZU_TEST_EQUAL(r, Fr("0x00112233445566778899aabbccddeeff"));
}

// x^3 + x + 5 = y (the same as r1cs_test.cpp)
template<class F>
void makeCubicShape(R1CSShape<F>& S)
{
	const uint32_t Arow[] = { 0, 1, 2, 2, 2 };
	const uint32_t Acol[] = { 0, 1, 2, 0, 3 };
	const F Aval[] = { 1, 1, 1, 1, 5 };
	const uint32_t Brow[] = { 0, 1, 2 };
	const uint32_t Bcol[] = { 0, 0, 3 };
	const F Bval[] = { 1, 1, 1 };
	const uint32_t Crow[] = { 0, 1, 2 };
	const uint32_t Ccol[] = { 1, 2, 4 };
	const F Cval[] = { 1, 1, 1 };
	bool b = S.set(3, 3, 1, Arow, Acol, Aval, 5, Brow, Bcol, Bval, 3, Crow, Ccol, Cval, 3);
	CYBOZU_TEST_ASSERT(b);
}

template<class E>
void makeCubicPair(R1CSInstance<E>& U, R1CSWitness<E>& w, const CommitmentKey<typename E::Point>& ck, const typename E::Scalar& x)
{
	w.W.resize(3);
	w.W[0] = x;
	w.W[1] = x * x;
	w.W[2] = w.W[1] * x;
	setRand(w.rW);
	U.X.resize(1);
	U.X[0] = w.W[2] + x + 5;
	CYBOZU_TEST_ASSERT(w.commit(U.commW, ck));
}

template<class E>
void testNIFS()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	typedef NIFS<E> N;
	R1CSShape<F> S;
	makeCubicShape(S);
	F ppDigest;
	S.getDigest(ppDigest);
	CommitmentKey<G> ck;
	ck.setup("nifs", 3);
	// start from the default pair
	RelaxedR1CSInstance<E> U;
	RelaxedR1CSWitness<E> w;
	U.setDefault(S);
	w.setDefault(S);
	for (int step = 0; step < 5; step++) {
		R1CSInstance<E> u;
		R1CSWitness<E> wi;
		F x;
		setRand(x);
		makeCubicPair(u, wi, ck, x);
		CYBOZU_TEST_ASSERT(R::isSat(S, ck, u, wi));
		F rT;
		setRand(rT);
		G commT;
		RelaxedR1CSInstance<E> U2;
		RelaxedR1CSWitness<E> w2;
		CYBOZU_TEST_ASSERT(N::prove(commT, U2, w2, ck, ppDigest, S, U, w, u, wi, rT));
		CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, U2, w2));
		// the verifier gets the same instance
		RelaxedR1CSInstance<E> U3;
		N::verify(U3, ppDigest, U, u, commT);
		CYBOZU_TEST_ASSERT(U2 == U3);
		// a different digest / commT / u gives a different instance
		N::verify(U3, ppDigest + 1, U, u, commT);
		CYBOZU_TEST_ASSERT(!(U2 == U3));
		N::verify(U3, ppDigest, U, u, commT + ck.h);
		CYBOZU_TEST_ASSERT(!(U2 == U3));
		{
			R1CSInstance<E> u2 = u;
			u2.X[0] += 1;
			N::verify(U3, ppDigest, U, u2, commT);
			CYBOZU_TEST_ASSERT(!(U2 == U3));
		}
		// folding an unsatisfiable instance breaks the relaxed one
		{
			R1CSInstance<E> u2 = u;
			u2.X[0] += 1;
			RelaxedR1CSInstance<E> U4;
			RelaxedR1CSWitness<E> w4;
			CYBOZU_TEST_ASSERT(N::prove(commT, U4, w4, ck, ppDigest, S, U, w, u2, wi, rT));
			CYBOZU_TEST_ASSERT(!R::isSatRelaxed(S, ck, U4, w4));
		}
		// size mismatch
		{
			R1CSWitness<E> bad = wi;
			bad.W.resize(2);
			CYBOZU_TEST_ASSERT(!N::prove(commT, U2, w2, ck, ppDigest, S, U, w, u, bad, rT));
		}
		U = U2;
		w = w2;
	}
	// the challenge is at most CHALLENGE_BITS bits
	{
		R1CSInstance<E> u;
		R1CSWitness<E> wi;
		makeCubicPair(u, wi, ck, F(3));
		G commT = ck.h;
		F r;
		N::computeChallenge(r, ppDigest, U, u, commT);
		uint8_t buf[32];
		mnova::local::toLE32(buf, r);
		for (size_t i = CHALLENGE_BITS / 8; i < 32; i++) CYBOZU_TEST_EQUAL(buf[i], 0);
		CYBOZU_TEST_ASSERT(!r.isZero());
	}
}

CYBOZU_TEST_AUTO(nifs)
{
	testNIFS<BnEngine>();
	testNIFS<GrumpkinEngine>();
}

template<class E>
void testNIFSRelaxed()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	typedef NIFSRelaxed<E> N;
	R1CSShape<F> S;
	makeCubicShape(S);
	F ppDigest;
	S.getDigest(ppDigest);
	CommitmentKey<G> ck;
	ck.setup("nifsr", 3);
	// a running pair from a strict pair
	R1CSInstance<E> u;
	R1CSWitness<E> wi;
	makeCubicPair(u, wi, ck, F(3));
	RelaxedR1CSInstance<E> U1;
	RelaxedR1CSWitness<E> w1;
	U1.setFromR1CS(u);
	w1.setFromR1CS(S, wi);
	// a random relaxed pair
	RelaxedR1CSInstance<E> U2;
	RelaxedR1CSWitness<E> w2;
	CYBOZU_TEST_ASSERT(R::sampleRandomInstanceWitness(U2, w2, S, ck));
	F rT;
	setRand(rT);
	G commT;
	RelaxedR1CSInstance<E> U;
	RelaxedR1CSWitness<E> w;
	CYBOZU_TEST_ASSERT(N::prove(commT, U, w, ck, ppDigest, S, U1, w1, U2, w2, rT));
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, U, w));
	RelaxedR1CSInstance<E> U3;
	N::verify(U3, ppDigest, U1, U2, commT);
	CYBOZU_TEST_ASSERT(U == U3);
	N::verify(U3, ppDigest + 1, U1, U2, commT);
	CYBOZU_TEST_ASSERT(!(U == U3));
	// the folded witness is hidden by the random pair : W = W1 + r W2 with W2 uniform
	CYBOZU_TEST_ASSERT(w.W[0] != w1.W[0]);
	// derandomize and check again
	F rW, rE;
	w.derandomize(rW, rE);
	U.derandomize(ck.h, rW, rE);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, U, w));
	// an unsatisfiable U2 breaks it
	{
		RelaxedR1CSInstance<E> bad = U2;
		bad.u += 1;
		RelaxedR1CSInstance<E> U4;
		RelaxedR1CSWitness<E> w4;
		CYBOZU_TEST_ASSERT(N::prove(commT, U4, w4, ck, ppDigest, S, U1, w1, bad, w2, rT));
		CYBOZU_TEST_ASSERT(!R::isSatRelaxed(S, ck, U4, w4));
	}
}

CYBOZU_TEST_AUTO(nifsRelaxed)
{
	testNIFSRelaxed<BnEngine>();
	testNIFSRelaxed<GrumpkinEngine>();
}

// the RO absorbs the same elements for a point regardless of the representation (Jacobian / affine)
CYBOZU_TEST_AUTO(roPoint)
{
	typedef BnEngine E;
	typedef E::Point G;
	G P = E::getBasePoint();
	G Q;
	G::mul(Q, P, mcl::Fr(5));
	G Q2 = Q + P - P; // Jacobian
	RO<E> ro1, ro2;
	ro1.absorbPoint(Q);
	ro2.absorbPoint(Q2);
	mcl::Fp h1, h2;
	ro1.squeeze(h1);
	ro2.squeeze(h2);
	CYBOZU_TEST_EQUAL(h1, h2);
	// zero
	G Z;
	Z.clear();
	ro1.clear();
	ro1.absorbPoint(Z);
	CYBOZU_TEST_EQUAL(ro1.v.size(), 3u);
	CYBOZU_TEST_ASSERT(ro1.v[0].isZero());
	CYBOZU_TEST_ASSERT(ro1.v[1].isZero());
	CYBOZU_TEST_EQUAL(ro1.v[2], 1);
}
