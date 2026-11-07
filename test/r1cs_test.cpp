#include <mnova/r1cs.hpp>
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
}

CYBOZU_TEST_AUTO(sparseMatrix)
{
	typedef mcl::Fr F;
	/*
		M = [1 2 0]
		    [0 0 3]
		    [4 0 5]
	*/
	const uint32_t row[] = { 2, 0, 1, 0, 2 };
	const uint32_t col[] = { 2, 1, 2, 0, 0 };
	const F val[] = { 5, 2, 3, 1, 4 };
	SparseMatrix<F> M;
	CYBOZU_TEST_ASSERT(M.setCOO(3, 3, row, col, val, 5));
	CYBOZU_TEST_EQUAL(M.nnz(), 5u);
	const F z[] = { 7, 11, 13 };
	F y[3];
	M.mulVec(y, z);
	CYBOZU_TEST_EQUAL(y[0], F(7 + 22));
	CYBOZU_TEST_EQUAL(y[1], F(39));
	CYBOZU_TEST_EQUAL(y[2], F(28 + 65));
	// out of range
	const uint32_t badRow[] = { 3 };
	CYBOZU_TEST_ASSERT(!M.setCOO(3, 3, badRow, col, val, 1));
	const uint32_t badCol[] = { 3 };
	CYBOZU_TEST_ASSERT(!M.setCOO(3, 3, row, badCol, val, 1));
}

template<class E>
void testCommitmentKey()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	CommitmentKey<G> ck;
	const size_t n = 300;
	ck.setup("test", n);
	CYBOZU_TEST_EQUAL(ck.size(), n);
	for (size_t i = 0; i < n; i++) {
		CYBOZU_TEST_ASSERT(ck.gen[i].isValid());
		CYBOZU_TEST_ASSERT(!ck.gen[i].isZero());
		for (size_t j = 0; j < i; j++) CYBOZU_TEST_ASSERT(ck.gen[i] != ck.gen[j]);
	}
	CYBOZU_TEST_ASSERT(ck.h.isValid());
	// deterministic
	CommitmentKey<G> ck2;
	ck2.setup("test", 10);
	for (size_t i = 0; i < 10; i++) CYBOZU_TEST_EQUAL(ck.gen[i], ck2.gen[i]);
	CYBOZU_TEST_ASSERT(ck.h != ck2.h); // h depends on n
	ck2.extend("test", n);
	for (size_t i = 0; i < n; i++) CYBOZU_TEST_EQUAL(ck.gen[i], ck2.gen[i]);
	// different label
	CommitmentKey<G> ck3;
	ck3.setup("test2", 10);
	CYBOZU_TEST_ASSERT(ck.gen[0] != ck3.gen[0]);
	// homomorphism : Com(v1, r1) + r Com(v2, r2) = Com(v1 + r v2, r1 + r r2)
	std::vector<F> v1(n), v2(n), v3(n);
	F r1, r2, r;
	setRand(r1);
	setRand(r2);
	setRand(r);
	for (size_t i = 0; i < n; i++) {
		setRand(v1[i]);
		setRand(v2[i]);
		v3[i] = v1[i] + r * v2[i];
	}
	G c1, c2, c3;
	CYBOZU_TEST_ASSERT(ck.commit(c1, v1, r1));
	CYBOZU_TEST_ASSERT(ck.commit(c2, v2, r2));
	CYBOZU_TEST_ASSERT(ck.commit(c3, v3, r1 + r * r2));
	CYBOZU_TEST_EQUAL(c1 + c2 * r, c3);
	// too long
	std::vector<F> v4;
	local::resizeZero(v4, n + 1);
	CYBOZU_TEST_ASSERT(!ck.commit(c1, v4, r1));
	// commit of a zero vector with r = 0 is zero
	std::vector<F> zero;
	local::resizeZero(zero, n);
	F zr;
	zr.clear();
	CYBOZU_TEST_ASSERT(ck.commit(c1, zero, zr));
	CYBOZU_TEST_ASSERT(c1.isZero());
	// small n (no GLV path)
	CYBOZU_TEST_ASSERT(ck.commit(c1, v1.data(), 3, zr));
	CYBOZU_TEST_EQUAL(c1, ck.gen[0] * v1[0] + ck.gen[1] * v1[1] + ck.gen[2] * v1[2]);
}

CYBOZU_TEST_AUTO(commitmentKey)
{
	testCommitmentKey<BnEngine>();
	testCommitmentKey<GrumpkinEngine>();
}

/*
	x^3 + x + 5 = y
	W = (x, x2, x3), X = (y)
	columns : 0 = x, 1 = x2, 2 = x3, 3 = u, 4 = y
	constraints :
		x * x = x2
		x2 * x = x3
		(x3 + x + 5 u) * u = y
*/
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
void makeCubicPair(R1CSInstance<E>& U, R1CSWitness<E>& w, const CommitmentKey<typename E::Point>& ck, const typename E::Scalar& x, bool rand = true)
{
	typedef typename E::Scalar F;
	w.W.resize(3);
	w.W[0] = x;
	w.W[1] = x * x;
	w.W[2] = w.W[1] * x;
	if (rand) setRand(w.rW); else w.rW.clear();
	U.X.resize(1);
	U.X[0] = w.W[2] + x + 5;
	CYBOZU_TEST_ASSERT(w.commit(U.commW, ck));
	(void)F(0);
}

template<class E>
void testR1CS()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	R1CSShape<F> S;
	makeCubicShape(S);
	CYBOZU_TEST_EQUAL(S.numCols(), 5u);
	F d1, d2;
	S.getDigest(d1);
	R1CSShape<F> S2;
	makeCubicShape(S2);
	S2.getDigest(d2);
	CYBOZU_TEST_EQUAL(d1, d2);
	CYBOZU_TEST_ASSERT(S == S2);
	CommitmentKey<G> ck;
	ck.setup("r1cs", 3);

	R1CSInstance<E> U1, U2;
	R1CSWitness<E> w1, w2;
	makeCubicPair(U1, w1, ck, F(3));
	CYBOZU_TEST_EQUAL(U1.X[0], F(35));
	CYBOZU_TEST_ASSERT(R::isSat(S, ck, U1, w1));
	// wrong X
	{
		R1CSInstance<E> U = U1;
		U.X[0] = 36;
		CYBOZU_TEST_ASSERT(!R::isSat(S, ck, U, w1));
	}
	// wrong commitment
	{
		R1CSInstance<E> U = U1;
		U.commW += ck.h;
		CYBOZU_TEST_ASSERT(!R::isSat(S, ck, U, w1));
	}
	// wrong witness
	{
		R1CSWitness<E> w = w1;
		w.W[1] += 1;
		CYBOZU_TEST_ASSERT(!R::isSat(S, ck, U1, w));
	}
	// a strict pair as a relaxed one
	RelaxedR1CSInstance<E> rU;
	RelaxedR1CSWitness<E> rw;
	rU.setFromR1CS(U1);
	rw.setFromR1CS(S, w1);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, rU, rw));
	// the default pair is satisfiable
	{
		RelaxedR1CSInstance<E> dU;
		RelaxedR1CSWitness<E> dw;
		dU.setDefault(S);
		dw.setDefault(S);
		CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, dU, dw));
		// fold the default pair with a strict pair : the result is the strict pair with u = 1 scaled by r
		makeCubicPair(U2, w2, ck, F(2));
		std::vector<F> T;
		G commT;
		F rT, r;
		setRand(rT);
		setRand(r);
		CYBOZU_TEST_ASSERT(R::commitT(T, commT, S, ck, dU, dw, U2, w2, rT));
		// T = 0 for the default pair? T = A z1 o B z2 + A z2 o B z1 - u1 C z2 - C z1 = 0 - 0 - 0 - C z1 = 0 since z1 = 0
		for (size_t i = 0; i < T.size(); i++) CYBOZU_TEST_ASSERT(T[i].isZero());
		dU.fold(U2, commT, r);
		dw.fold(w2, T, rT, r);
		CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, dU, dw));
		CYBOZU_TEST_EQUAL(dU.u, r);
	}
	// fold (U1, w1) with (U2, w2) : the folded pair satisfies the relaxed R1CS
	makeCubicPair(U2, w2, ck, F(2));
	CYBOZU_TEST_ASSERT(R::isSat(S, ck, U2, w2));
	std::vector<F> T;
	G commT;
	F rT, r;
	setRand(rT);
	setRand(r);
	CYBOZU_TEST_ASSERT(R::commitT(T, commT, S, ck, rU, rw, U2, w2, rT));
	rU.fold(U2, commT, r);
	rw.fold(w2, T, rT, r);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, rU, rw));
	CYBOZU_TEST_EQUAL(rU.u, F(1) + r);
	CYBOZU_TEST_EQUAL(rU.X[0], F(35) + r * F(15));
	// a wrong r breaks it
	{
		RelaxedR1CSInstance<E> U = rU;
		U.u += 1;
		CYBOZU_TEST_ASSERT(!R::isSatRelaxed(S, ck, U, rw));
	}
	// fold again with a third strict pair
	R1CSInstance<E> U3;
	R1CSWitness<E> w3;
	makeCubicPair(U3, w3, ck, F(7));
	setRand(rT);
	setRand(r);
	CYBOZU_TEST_ASSERT(R::commitT(T, commT, S, ck, rU, rw, U3, w3, rT));
	rU.fold(U3, commT, r);
	rw.fold(w3, T, rT, r);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, rU, rw));
	// fold two relaxed pairs
	{
		RelaxedR1CSInstance<E> rU2;
		RelaxedR1CSWitness<E> rw2;
		rU2.setFromR1CS(U2);
		rw2.setFromR1CS(S, w2);
		// make rU2 really relaxed
		setRand(rT);
		setRand(r);
		CYBOZU_TEST_ASSERT(R::commitT(T, commT, S, ck, rU2, rw2, U3, w3, rT));
		rU2.fold(U3, commT, r);
		rw2.fold(w3, T, rT, r);
		CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, rU2, rw2));
		setRand(rT);
		setRand(r);
		CYBOZU_TEST_ASSERT(R::commitTrelaxed(T, commT, S, ck, rU, rw, rU2, rw2, rT));
		rU.foldRelaxed(rU2, commT, r);
		rw.foldRelaxed(rw2, T, rT, r);
		CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, rU, rw));
	}
	// an unsatisfiable strict pair folded in breaks the relaxed one (with overwhelming probability)
	{
		R1CSInstance<E> U = U3;
		U.X[0] += 1;
		RelaxedR1CSInstance<E> bU = rU;
		RelaxedR1CSWitness<E> bw = rw;
		setRand(rT);
		setRand(r);
		CYBOZU_TEST_ASSERT(R::commitT(T, commT, S, ck, bU, bw, U, w3, rT));
		bU.fold(U, commT, r);
		bw.fold(w3, T, rT, r);
		CYBOZU_TEST_ASSERT(!R::isSatRelaxed(S, ck, bU, bw));
	}
}

CYBOZU_TEST_AUTO(r1cs)
{
	testR1CS<BnEngine>();
	testR1CS<GrumpkinEngine>();
}

template<class E>
void testPad()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	R1CSShape<F> S;
	makeCubicShape(S);
	CYBOZU_TEST_ASSERT(!S.isPadded());
	R1CSShape<F> P;
	S.getPadded(P);
	CYBOZU_TEST_ASSERT(P.isPadded());
	CYBOZU_TEST_EQUAL(P.numVars, 4u);
	CYBOZU_TEST_EQUAL(P.numCons, 4u);
	CYBOZU_TEST_EQUAL(P.numIO, 1u);
	CYBOZU_TEST_EQUAL(P.numCols(), 6u);
	CYBOZU_TEST_ASSERT(P.A.isValid() && P.B.isValid() && P.C.isValid());
	CYBOZU_TEST_EQUAL(P.A.nnz(), S.A.nnz());
	CommitmentKey<G> ck;
	ck.setup("pad", 4);
	// a pair of S padded by zeros satisfies P with the same instance
	R1CSInstance<E> U;
	R1CSWitness<E> w;
	makeCubicPair(U, w, ck, F(3));
	RelaxedR1CSInstance<E> rU;
	RelaxedR1CSWitness<E> rw;
	rU.setFromR1CS(U);
	rw.setFromR1CS(S, w);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, rU, rw));
	CYBOZU_TEST_ASSERT(!R::isSatRelaxed(P, ck, rU, rw)); // the sizes do not match
	rw.pad(P);
	CYBOZU_TEST_EQUAL(rw.W.size(), 4u);
	CYBOZU_TEST_EQUAL(rw.E_.size(), 4u);
	CYBOZU_TEST_ASSERT(rw.W[3].isZero() && rw.E_[3].isZero());
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(P, ck, rU, rw));
	// the padded shape is already padded
	R1CSShape<F> P2;
	P.getPadded(P2);
	CYBOZU_TEST_ASSERT(P == P2);
	// random relaxed pair and derandomize
	RelaxedR1CSInstance<E> rU2;
	RelaxedR1CSWitness<E> rw2;
	CYBOZU_TEST_ASSERT(R::sampleRandomInstanceWitness(rU2, rw2, P, ck));
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(P, ck, rU2, rw2));
	CYBOZU_TEST_ASSERT(!rw2.rW.isZero() && !rw2.rE.isZero());
	F rW, rE;
	rw2.derandomize(rW, rE);
	CYBOZU_TEST_ASSERT(rw2.rW.isZero() && rw2.rE.isZero());
	CYBOZU_TEST_ASSERT(!R::isSatRelaxed(P, ck, rU2, rw2)); // the commitments still contain the blinds
	rU2.derandomize(ck.h, rW, rE);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(P, ck, rU2, rw2));
	// fold a random pair into a running pair (the zero-knowledge folding)
	std::vector<F> T;
	G commT;
	F rT, r;
	setRand(rT);
	setRand(r);
	RelaxedR1CSInstance<E> rU3;
	RelaxedR1CSWitness<E> rw3;
	CYBOZU_TEST_ASSERT(R::sampleRandomInstanceWitness(rU3, rw3, P, ck));
	CYBOZU_TEST_ASSERT(R::commitTrelaxed(T, commT, P, ck, rU, rw, rU3, rw3, rT));
	rU.foldRelaxed(rU3, commT, r);
	rw.foldRelaxed(rw3, T, rT, r);
	CYBOZU_TEST_ASSERT(R::isSatRelaxed(P, ck, rU, rw));
}

CYBOZU_TEST_AUTO(pad)
{
	testPad<BnEngine>();
	testPad<GrumpkinEngine>();
}
