#include <mzkp/nifs.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>

using namespace mzkp;

cybozu::XorShift g_rg;

template<class F>
void setRand(F& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initCurve());
	CYBOZU_TEST_ASSERT(initPoseidon());
}

CYBOZU_TEST_AUTO(convert)
{
	using namespace mcl;
	// Fr -> Fp -> Fr for a 253-bit value
	Fr x;
	x.setStr("0x1fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff");
	Fp y;
	CYBOZU_TEST_ASSERT(mzkp::local::convertField(y, x));
	Fr z;
	CYBOZU_TEST_ASSERT(mzkp::local::convertField(z, y));
	CYBOZU_TEST_EQUAL(x, z);
	// r - 1 (the modulus of Fr is less than that of Fp) : Fr -> Fp ok, Fp(p - 1) -> Fr fails
	x = -1;
	CYBOZU_TEST_ASSERT(mzkp::local::convertField(y, x));
	y = -1;
	CYBOZU_TEST_ASSERT(!mzkp::local::convertField(z, y));
	// limbs
	Fp limbs[N_LIMBS];
	x.setStr("0x0123456789abcdeffedcba987654321000112233445566778899aabbccddeeff");
	mzkp::local::toLimbs(limbs, x);
	CYBOZU_TEST_EQUAL(limbs[0], Fp("0x8899aabbccddeeff"));
	CYBOZU_TEST_EQUAL(limbs[1], Fp("0x0011223344556677"));
	CYBOZU_TEST_EQUAL(limbs[2], Fp("0xfedcba9876543210"));
	CYBOZU_TEST_EQUAL(limbs[3], Fp("0x0123456789abcdef"));
	// challenge : the lowest 128 bits
	Fr r;
	mzkp::local::toChallenge(r, x);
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

template<class E, class RO_ = RO<E> >
void testNIFS()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	typedef NIFS<E, RO_> N;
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
		// with Az, Bz, Cz of the pairs : the same result, and abc1 becomes that of the folded pair
		{
			R1CSProducts<F> ref;
			S.mulVec(ref, w2.W.data(), U2.u, U2.X.data());
			// both are empty (computed by prove), only abc1 is given, both are given
			for (int mode = 0; mode < 3; mode++) {
				R1CSProducts<F> abc1, abc2;
				if (mode >= 1) S.mulVec(abc1, w.W.data(), U.u, U.X.data());
				if (mode == 2) CYBOZU_TEST_ASSERT(S.isSatZ(wi.W.data(), F(1), u.X.data(), 0, &abc2));
				G commTa;
				RelaxedR1CSInstance<E> Ua;
				RelaxedR1CSWitness<E> wa;
				CYBOZU_TEST_ASSERT(N::prove(commTa, Ua, wa, ck, ppDigest, S, U, w, u, wi, rT, &abc1, mode == 1 ? 0 : &abc2));
				CYBOZU_TEST_EQUAL(commTa, commT);
				CYBOZU_TEST_ASSERT(Ua == U2);
				CYBOZU_TEST_ASSERT(wa.W == w2.W && wa.E_ == w2.E_);
				CYBOZU_TEST_ASSERT(abc1.Az == ref.Az && abc1.Bz == ref.Bz && abc1.Cz == ref.Cz);
			}
		}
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
			// the sizes of X must be the same
			u2 = u;
			u2.X.push_back(F(0));
			CYBOZU_TEST_ASSERT(!N::verify(U3, ppDigest, U, u2, commT));
			u2.X.clear();
			CYBOZU_TEST_ASSERT(!N::verify(U3, ppDigest, U, u2, commT));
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
	// the challenge is at most CHALLENGE_BIT bits
	{
		R1CSInstance<E> u;
		R1CSWitness<E> wi;
		makeCubicPair(u, wi, ck, F(3));
		G commT = ck.h;
		F r;
		N::computeChallenge(r, ppDigest, U, u, commT);
		uint8_t buf[FIELD_BYTE];
		mzkp::local::toLE(buf, r);
		for (size_t i = CHALLENGE_BIT / 8; i < FIELD_BYTE; i++) CYBOZU_TEST_EQUAL(buf[i], 0);
		CYBOZU_TEST_ASSERT(!r.isZero());
	}
}

CYBOZU_TEST_AUTO(nifs)
{
	testNIFS<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testNIFS<GrumpkinEngine>();
#endif
}

CYBOZU_TEST_AUTO(nifsROScalar)
{
#if MZKP_FIELD_BYTE == MZKP_BASE_BYTE // ROScalar needs the fields of the same size (not BLS12-381)
	testNIFS<BnEngine, ROScalar<BnEngine> >();
#endif
#if MCL_USE_GRUMPKIN != 0
	testNIFS<GrumpkinEngine, ROScalar<GrumpkinEngine> >();
#endif
}

CYBOZU_TEST_AUTO(nifsROTranscript)
{
	testNIFS<BnEngine, ROTranscript<BnEngine> >();
#if MCL_USE_GRUMPKIN != 0
	testNIFS<GrumpkinEngine, ROTranscript<GrumpkinEngine> >();
#endif
}

template<class E, class RO_>
void testNIFSRelaxed()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	typedef NIFSRelaxed<E, RO_> N;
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
	// the sizes of X must be the same
	{
		RelaxedR1CSInstance<E> bad = U2;
		bad.X.push_back(F(0));
		CYBOZU_TEST_ASSERT(!N::verify(U3, ppDigest, U1, bad, commT));
		CYBOZU_TEST_ASSERT(!N::verify(U3, ppDigest, bad, U2, commT));
	}
	// the challenge depends on all the inputs and it is less than 2^CHALLENGE_BIT
	{
		F c0, c;
		N::computeChallenge(c0, ppDigest, U1, U2, commT);
		N::computeChallenge(c, ppDigest, U1, U2, commT);
		CYBOZU_TEST_EQUAL(c, c0);
		uint8_t buf[FIELD_BYTE];
		local::toLE(buf, c0);
		for (size_t i = CHALLENGE_BIT / 8; i < FIELD_BYTE; i++) CYBOZU_TEST_EQUAL(buf[i], 0);
		N::computeChallenge(c, ppDigest + 1, U1, U2, commT);
		CYBOZU_TEST_ASSERT(c != c0);
		N::computeChallenge(c, ppDigest, U2, U1, commT);
		CYBOZU_TEST_ASSERT(c != c0);
		G P;
		G::dbl(P, commT);
		N::computeChallenge(c, ppDigest, U1, U2, P);
		CYBOZU_TEST_ASSERT(c != c0);
		for (int i = 0; i < 2; i++) {
			RelaxedR1CSInstance<E> V = i == 0 ? U1 : U2;
			RelaxedR1CSInstance<E> t = V;
			t.X[0] += 1;
			N::computeChallenge(c, ppDigest, i == 0 ? t : U1, i == 0 ? U2 : t, commT);
			CYBOZU_TEST_ASSERT(c != c0);
			t = V;
			t.u += 1;
			N::computeChallenge(c, ppDigest, i == 0 ? t : U1, i == 0 ? U2 : t, commT);
			CYBOZU_TEST_ASSERT(c != c0);
			t = V;
			G::dbl(t.commW, t.commW);
			N::computeChallenge(c, ppDigest, i == 0 ? t : U1, i == 0 ? U2 : t, commT);
			CYBOZU_TEST_ASSERT(c != c0);
			t = V;
			t.commE += commT;
			N::computeChallenge(c, ppDigest, i == 0 ? t : U1, i == 0 ? U2 : t, commT);
			CYBOZU_TEST_ASSERT(c != c0);
		}
	}
	// Az, Bz, Cz passed between the steps and the folding in place give the same result
	{
		R1CSProducts<F> abc1, abc2, ref;
		CYBOZU_TEST_ASSERT(S.isSatZ(wi.W.data(), F(1), u.X.data(), 0, &abc1));
		CYBOZU_TEST_ASSERT(abc1.isSize(S.numCons));
		// abc2 is empty : computed by prove
		G commT2;
		RelaxedR1CSInstance<E> Ua;
		RelaxedR1CSWitness<E> wa;
		CYBOZU_TEST_ASSERT(N::prove(commT2, Ua, wa, ck, ppDigest, S, U1, w1, U2, w2, rT, &abc1, &abc2));
		CYBOZU_TEST_ASSERT(commT2 == commT);
		CYBOZU_TEST_ASSERT(Ua == U);
		CYBOZU_TEST_ASSERT(wa == w);
		// abc1 is that of the folded pair
		S.mulVec(ref, w.W.data(), U.u, U.X.data());
		CYBOZU_TEST_ASSERT(abc1.Az == ref.Az && abc1.Bz == ref.Bz && abc1.Cz == ref.Cz);
		S.mulVec(ref, w2.W.data(), U2.u, U2.X.data());
		CYBOZU_TEST_ASSERT(abc2.Az == ref.Az && abc2.Bz == ref.Bz && abc2.Cz == ref.Cz);
		// both are given (abc2 from sampleRandomInstanceWitness), only abc1 is given, and in place
		RelaxedR1CSInstance<E> U5;
		RelaxedR1CSWitness<E> w5;
		R1CSProducts<F> abc5;
		CYBOZU_TEST_ASSERT(R::sampleRandomInstanceWitness(U5, w5, S, ck, &abc5));
		S.mulVec(ref, w5.W.data(), U5.u, U5.X.data());
		CYBOZU_TEST_ASSERT(abc5.Az == ref.Az && abc5.Bz == ref.Bz && abc5.Cz == ref.Cz);
		RelaxedR1CSInstance<E> Ub, Uc = U1;
		RelaxedR1CSWitness<E> wb, wc = w1;
		G commTb, commTc;
		CYBOZU_TEST_ASSERT(N::prove(commTb, Ub, wb, ck, ppDigest, S, U1, w1, U5, w5, rT));
		R1CSProducts<F> abcC;
		S.mulVec(abcC, w1.W.data(), U1.u, U1.X.data());
		CYBOZU_TEST_ASSERT(N::prove(commTc, Uc, wc, ck, ppDigest, S, Uc, wc, U5, w5, rT, &abcC, &abc5));
		CYBOZU_TEST_ASSERT(commTc == commTb);
		CYBOZU_TEST_ASSERT(Uc == Ub);
		CYBOZU_TEST_ASSERT(wc == wb);
		CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, Uc, wc));
		S.mulVec(ref, wb.W.data(), Ub.u, Ub.X.data());
		CYBOZU_TEST_ASSERT(abcC.Az == ref.Az && abcC.Bz == ref.Bz && abcC.Cz == ref.Cz);
		R1CSProducts<F> abcD;
		S.mulVec(abcD, w1.W.data(), U1.u, U1.X.data());
		RelaxedR1CSInstance<E> Ud;
		RelaxedR1CSWitness<E> wd;
		G commTd;
		CYBOZU_TEST_ASSERT(N::prove(commTd, Ud, wd, ck, ppDigest, S, U1, w1, U5, w5, rT, &abcD));
		CYBOZU_TEST_ASSERT(commTd == commTb && Ud == Ub && wd == wb);
		CYBOZU_TEST_ASSERT(abcD.Az == ref.Az && abcD.Bz == ref.Bz && abcD.Cz == ref.Cz);
	}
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
	testNIFSRelaxed<BnEngine, RO<BnEngine> >();
#if MCL_USE_GRUMPKIN != 0
	testNIFSRelaxed<GrumpkinEngine, RO<GrumpkinEngine> >();
#endif
#if MZKP_FIELD_BYTE == MZKP_BASE_BYTE // ROScalar needs the fields of the same size (not BLS12-381)
	testNIFSRelaxed<BnEngine, ROScalar<BnEngine> >();
#endif
#if MCL_USE_GRUMPKIN != 0
	testNIFSRelaxed<GrumpkinEngine, ROScalar<GrumpkinEngine> >();
#endif
	// the SHA-256 version (DirectSNARK)
	testNIFSRelaxed<BnEngine, ROTranscript<BnEngine> >();
#if MCL_USE_GRUMPKIN != 0
	testNIFSRelaxed<GrumpkinEngine, ROTranscript<GrumpkinEngine> >();
#endif
}

// the RO absorbs the same elements for a point regardless of the representation (Jacobian / affine)
#if MCL_USE_GRUMPKIN != 0
/*
	u of an instance of the secondary curve (an element of Fp) is absorbed as an element of Fr (r < p).
	u >= r is not absorbed: u and another value would give the same hash.
*/
CYBOZU_TEST_AUTO(roSmall)
{
	typedef GrumpkinEngine E;
	typedef E::Scalar F;
	typedef E::Point G;
	const mpz_class r = mcl::Fr::getOp().mp;
	CYBOZU_TEST_ASSERT(r < F::getOp().mp);
	F uMax, uBig;
	uMax.setMpz(r - 1);
	uBig.setMpz(r + 5);
	{
		RO<E> ro;
		CYBOZU_TEST_ASSERT(ro.isOk());
		ro.absorbSmall(uMax);
		CYBOZU_TEST_ASSERT(ro.isOk());
		ro.absorbSmall(uBig);
		CYBOZU_TEST_ASSERT(!ro.isOk());
		ro.absorbSmall(uMax);
		CYBOZU_TEST_ASSERT(!ro.isOk());
		ro.clear();
		CYBOZU_TEST_ASSERT(ro.isOk());
		ro.absorbDigest(uBig);
		CYBOZU_TEST_ASSERT(!ro.isOk());
	}
	RelaxedR1CSInstance<E> U, Ubig, out;
	U.commW = E::getBasePoint();
	U.commE = E::getBasePoint();
	U.u = uMax;
	U.X.assign(2, F(3));
	Ubig = U;
	Ubig.u = uBig;
	R1CSInstance<E> u;
	u.commW = E::getBasePoint();
	u.X.assign(2, F(4));
	const G T = E::getBasePoint();
	const F digest = 7;
	F c;
	CYBOZU_TEST_ASSERT((NIFS<E>::computeChallenge(c, digest, U, u, T)));
	CYBOZU_TEST_ASSERT((NIFS<E>::verify(out, digest, U, u, T)));
	CYBOZU_TEST_ASSERT(!(NIFS<E>::computeChallenge(c, digest, Ubig, u, T)));
	CYBOZU_TEST_ASSERT(!(NIFS<E>::computeScalar(c, digest, Ubig, u, T)));
	CYBOZU_TEST_ASSERT(!(NIFS<E>::verify(out, digest, Ubig, u, T)));
	CYBOZU_TEST_ASSERT((NIFSRelaxed<E>::verify(out, digest, U, U, T)));
	CYBOZU_TEST_ASSERT(!(NIFSRelaxed<E>::verify(out, digest, Ubig, U, T)));
	CYBOZU_TEST_ASSERT(!(NIFSRelaxed<E>::verify(out, digest, U, Ubig, T)));
	CYBOZU_TEST_ASSERT(!(NIFSRelaxed<E>::computeChallenge(c, digest, U, Ubig, T)));
	// the digest
	CYBOZU_TEST_ASSERT(!(NIFSRelaxed<E>::verify(out, uBig, U, U, T)));
	// the other oracles absorb u as it is
	CYBOZU_TEST_ASSERT((NIFSRelaxed<E, ROScalar<E> >::verify(out, digest, U, Ubig, T)));
	CYBOZU_TEST_ASSERT((NIFSRelaxed<E, ROTranscript<E> >::verify(out, digest, U, Ubig, T)));
}
#endif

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
