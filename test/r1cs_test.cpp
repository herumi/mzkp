#include <mzkp/r1cs.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>

using namespace mzkp;

cybozu::XorShift g_rg;

template<class F>
void setRand(F& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initCurve());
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
	// numRows + 1 must not wrap around, the arrays must not be null
	CYBOZU_TEST_ASSERT(!M.setCOO(0xffffffff, 3, row, col, val, 0));
	CYBOZU_TEST_ASSERT(!M.setCOO(0xffffffff, 3, row, col, val, 5));
	CYBOZU_TEST_ASSERT(!M.setCOO(3, 3, 0, col, val, 5));
	CYBOZU_TEST_ASSERT(!M.setCOO(3, 3, row, 0, val, 5));
	CYBOZU_TEST_ASSERT(!M.setCOO(3, 3, row, col, 0, 5));
	CYBOZU_TEST_ASSERT(M.setCOO(3, 3, 0, 0, 0, 0));
	{
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(!S.set(0xffffffff, 4, 1, row, col, val, 5, row, col, val, 5, row, col, val, 5));
		// numVars + 1 + numIO must not wrap around
		CYBOZU_TEST_ASSERT(!S.set(3, 0xffffffff, 0, row, col, val, 5, row, col, val, 5, row, col, val, 5));
		CYBOZU_TEST_ASSERT(!S.set(3, 0xfffffffe, 1, row, col, val, 5, row, col, val, 5, row, col, val, 5));
		CYBOZU_TEST_ASSERT(!S.set(3, 2, 0xfffffffd, row, col, val, 5, row, col, val, 5, row, col, val, 5));
	}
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
	CYBOZU_TEST_ASSERT(ck.setup("test", n));
	CYBOZU_TEST_EQUAL(ck.size(), n);
	for (size_t i = 0; i < n; i++) {
		CYBOZU_TEST_ASSERT(ck.gen[i].isValid());
		CYBOZU_TEST_ASSERT(!ck.gen[i].isZero());
		for (size_t j = 0; j < i; j++) CYBOZU_TEST_ASSERT(ck.gen[i] != ck.gen[j]);
	}
	CYBOZU_TEST_ASSERT(ck.h.isValid());
	// deterministic
	CommitmentKey<G> ck2;
	CYBOZU_TEST_ASSERT(ck2.setup("test", 10));
	for (size_t i = 0; i < 10; i++) CYBOZU_TEST_EQUAL(ck.gen[i], ck2.gen[i]);
	CYBOZU_TEST_ASSERT(ck.h != ck2.h); // h depends on n
	// derive with a limit of trials : the same point as without the limit if a trial succeeds, false and zero otherwise
	{
		size_t fail = 0;
		for (size_t i = 0; i < n; i++) {
			G P;
			CYBOZU_TEST_ASSERT(CommitmentKey<G>::derive(P, "test", i));
			CYBOZU_TEST_EQUAL(P, ck.gen[i]);
			if (CommitmentKey<G>::derive(P, "test", i, 1)) {
				CYBOZU_TEST_EQUAL(P, ck.gen[i]);
			} else {
				CYBOZU_TEST_ASSERT(P.isZero());
				fail++;
			}
			CYBOZU_TEST_ASSERT(!CommitmentKey<G>::derive(P, "test", i, 0));
			CYBOZU_TEST_ASSERT(P.isZero());
		}
#if MZKP_CURVE == 3
		CYBOZU_TEST_EQUAL(fail, 0u); // hash_to_curve
#else
		CYBOZU_TEST_ASSERT(fail > 0 && fail < n); // a trial fails with probability about 1/2
#endif
	}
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
#if MCL_USE_GRUMPKIN != 0
	testCommitmentKey<GrumpkinEngine>();
#endif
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
void makeCubicShape(R1CSShape<F>& S, bool publicInput = true)
{
	const uint32_t u = publicInput ? 3 : 4;
	const uint32_t y = publicInput ? 4 : 3;
	const uint32_t Arow[] = { 0, 1, 2, 2, 2 };
	const uint32_t Acol[] = { 0, 1, 2, 0, u };
	const F Aval[] = { 1, 1, 1, 1, 5 };
	const uint32_t Brow[] = { 0, 1, 2 };
	const uint32_t Bcol[] = { 0, 0, u };
	const F Bval[] = { 1, 1, 1 };
	const uint32_t Crow[] = { 0, 1, 2 };
	const uint32_t Ccol[] = { 1, 2, y };
	const F Cval[] = { 1, 1, 1 };
	bool b = S.set(3, publicInput ? 3 : 4, publicInput ? 1 : 0, Arow, Acol, Aval, 5, Brow, Bcol, Bval, 3, Crow, Ccol, Cval, 3);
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
#if MCL_USE_GRUMPKIN != 0
	testR1CS<GrumpkinEngine>();
#endif
}

// AZ o BZ - u CZ, evaluated without the sparse matrix or folding helpers.
template<class F>
std::vector<F> cubicError(const std::vector<F>& W, const F& u, const std::vector<F>& X)
{
	const F& y = X.empty() ? W[3] : X[0];
	return {
		W[0] * W[0] - u * W[1],
		W[1] * W[0] - u * W[2],
		(W[2] + W[0] + F(5) * u) * u - u * y
	};
}

template<class E>
void testFoldBoundaries()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	F randomR;
	setRand(randomR);
	const F challenges[] = { F(0), F(1), F(-1), F(2), F("0xffffffffffffffffffffffffffffffff"), randomR };
	const F blinds[] = { F(0), F(-1) };
	const int uTbl[][2] = { {0, 0}, {0, 1}, {1, 0}, {0, -1}, {2, 3}, {1, 1} };
	for (bool publicInput : { false, true }) {
		R1CSShape<F> S;
		makeCubicShape(S, publicInput);
		CommitmentKey<G> ck;
		ck.setup("r1cs.fold.boundaries", S.numVars);
		for (size_t c = 0; c < sizeof(uTbl) / sizeof(uTbl[0]); c++) {
			RelaxedR1CSInstance<E> U[2];
			RelaxedR1CSWitness<E> w[2];
			for (size_t j = 0; j < 2; j++) {
				U[j].setDefault(S);
				w[j].setDefault(S);
				if (c == 0 || (c == 1 && j == 0) || (c == 2 && j == 1)) continue;
				U[j].u = uTbl[c][j];
				const F x = j == 0 ? F(3) : F(-1);
				w[j].W[0] = x;
				w[j].W[1] = c == 5 ? x * x : F(-1);
				w[j].W[2] = c == 5 ? x * x * x : F(2);
				const F y = c == 5 ? x * x * x + x + F(5) : F(11);
				if (publicInput) U[j].X[0] = y;
				else w[j].W[3] = y;
				w[j].rW = j == 0 ? F(-1) : F(2);
				w[j].rE = c == 5 ? F(0) : F(3);
				w[j].E_ = cubicError(w[j].W, U[j].u, U[j].X);
				CYBOZU_TEST_ASSERT(w[j].commit(U[j].commW, U[j].commE, ck));
			}
			CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, U[0], w[0]));
			CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, U[1], w[1]));
			std::vector<F> sumW(S.numVars), sumX(S.numIO);
			for (size_t i = 0; i < sumW.size(); i++) sumW[i] = w[0].W[i] + w[1].W[i];
			for (size_t i = 0; i < sumX.size(); i++) sumX[i] = U[0].X[i] + U[1].X[i];
			// Polarization of the quadratic relation gives T independently.
			std::vector<F> refT = cubicError(sumW, U[0].u + U[1].u, sumX);
			for (size_t i = 0; i < refT.size(); i++) refT[i] -= w[0].E_[i] + w[1].E_[i];
			for (const F& rT : blinds) {
				std::vector<F> T;
				G commT, refCommT;
				CYBOZU_TEST_ASSERT(R::commitTrelaxed(T, commT, S, ck, U[0], w[0], U[1], w[1], rT));
				CYBOZU_TEST_ASSERT(T == refT);
				CYBOZU_TEST_ASSERT(ck.commit(refCommT, refT, rT));
				CYBOZU_TEST_EQUAL(commT, refCommT);
				for (const F& r : challenges) {
					RelaxedR1CSInstance<E> foldedU = U[0];
					RelaxedR1CSWitness<E> foldedW = w[0];
					foldedU.foldRelaxed(U[1], commT, r);
					foldedW.foldRelaxed(w[1], T, rT, r);
					CYBOZU_TEST_EQUAL(foldedU.u, U[0].u + r * U[1].u);
					for (size_t i = 0; i < S.numVars; i++) CYBOZU_TEST_EQUAL(foldedW.W[i], w[0].W[i] + r * w[1].W[i]);
					for (size_t i = 0; i < S.numIO; i++) CYBOZU_TEST_EQUAL(foldedU.X[i], U[0].X[i] + r * U[1].X[i]);
					CYBOZU_TEST_ASSERT(foldedW.E_ == cubicError(foldedW.W, foldedU.u, foldedU.X));
					CYBOZU_TEST_ASSERT(R::isSatRelaxed(S, ck, foldedU, foldedW));
					if (r.isZero()) {
						CYBOZU_TEST_ASSERT(foldedU == U[0]);
						CYBOZU_TEST_ASSERT(foldedW == w[0]);
					}
					if (c == 5) {
						R1CSInstance<E> strictU;
						R1CSWitness<E> strictW;
						strictU.commW = U[1].commW;
						strictU.X = U[1].X;
						strictW.W = w[1].W;
						strictW.rW = w[1].rW;
						CYBOZU_TEST_ASSERT(R::isSat(S, ck, strictU, strictW));
						std::vector<F> strictT;
						G strictCommT;
						CYBOZU_TEST_ASSERT(R::commitT(strictT, strictCommT, S, ck, U[0], w[0], strictU, strictW, rT));
						CYBOZU_TEST_ASSERT(strictT == T);
						CYBOZU_TEST_EQUAL(strictCommT, commT);
						RelaxedR1CSInstance<E> aU = U[0];
						RelaxedR1CSWitness<E> aW = w[0];
						aU.fold(strictU, strictCommT, r);
						aW.fold(strictW, strictT, rT, r);
						CYBOZU_TEST_ASSERT(aU == foldedU && aW == foldedW);
					}
					if (c == 4) {
						// A residual -1 in the second input becomes -r^2, including r = 0.
						RelaxedR1CSInstance<E> badU = U[1];
						RelaxedR1CSWitness<E> badW = w[1];
						badW.E_[0] += 1;
						CYBOZU_TEST_ASSERT(badW.commit(badU.commW, badU.commE, ck));
						RelaxedR1CSInstance<E> aU = U[0];
						RelaxedR1CSWitness<E> aW = w[0];
						aU.foldRelaxed(badU, commT, r);
						aW.foldRelaxed(badW, T, rT, r);
						const std::vector<F> error = cubicError(aW.W, aU.u, aU.X);
						for (size_t i = 0; i < error.size(); i++) {
							CYBOZU_TEST_EQUAL(error[i] - aW.E_[i], i == 0 ? -r * r : F(0));
						}
						CYBOZU_TEST_EQUAL(R::isSatRelaxed(S, ck, aU, aW), r.isZero());
					}
				}
			}
		}
	}
}

CYBOZU_TEST_AUTO(foldBoundaries)
{
	testFoldBoundaries<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testFoldBoundaries<GrumpkinEngine>();
#endif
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

#ifndef MZKP_DONT_USE_AES
/*
	the reference of fillRandomWithSeed : the first n elements of the segment seg
	The candidates are generated one by one (FIELD_BYTE bytes of the keystream of AES-256-CTR whose counter block is seg 2^64 + block),
	masked to the bit size of r and compared with r by Vint.
	An accepted candidate c is the Montgomery representation of the element, i.e., the element is c 2^-(8 FIELD_BYTE) mod r.
*/
template<class F>
void refRandomSegment(std::vector<F>& out, size_t n, uint64_t seg, const uint8_t *seed)
{
	cybozu::crypto::Cipher aes(cybozu::crypto::Cipher::N_AES256_CTR);
	uint8_t iv[16] = {};
	for (int k = 0; k < 8; k++) iv[7 - k] = uint8_t(seg >> (8 * k));
	const std::string key(reinterpret_cast<const char*>(seed), 32);
	const std::string ivs(reinterpret_cast<const char*>(iv), 16);
	aes.setup(cybozu::crypto::Cipher::Encoding, key, ivs);
	const mcl::Vint& r = F::getOp().mp;
	const size_t bitSize = F::getBitSize();
	const size_t byteSize = F::getByteSize(); // FIELD_BYTE (BASE_BYTE for the base field of BLS12-381)
	mcl::Vint invR;
	mcl::Vint::invMod(invR, (mcl::Vint(1) << (8 * byteSize)) % r, r);
	out.clear();
	size_t rejected = 0;
	while (out.size() < n) {
		char buf[FIELD_BYTE + BASE_BYTE + 16] = {};
		CYBOZU_TEST_EQUAL(aes.update(buf, buf, int(byteSize)), int(byteSize));
		mcl::Vint v;
		bool b;
		v.setArray(&b, reinterpret_cast<const uint8_t*>(buf), byteSize);
		CYBOZU_TEST_ASSERT(b);
		v &= (mcl::Vint(1) << bitSize) - 1;
		if (v >= r) {
			rejected++;
			continue;
		}
		F x;
		x.setMpz(&b, (v * invR) % r);
		CYBOZU_TEST_ASSERT(b);
		out.push_back(x);
	}
	// about 24% of the candidates are rejected for BN254 (44% for BN382, 9.5% and 19% for Fr and Fp of BLS12-381)
	if (n >= 1000) {
		CYBOZU_TEST_ASSERT(rejected > n / 16);
		CYBOZU_TEST_ASSERT(rejected < n);
	}
}

template<class F>
void testFillRandom()
{
	uint8_t seed[32], seed2[32];
	for (int i = 0; i < 32; i++) {
		seed[i] = uint8_t(i * 3 + 1);
		seed2[i] = seed[i];
	}
	seed2[31] ^= 1;
	const size_t SEG = mzkp::local::RANDOM_SEGMENT;
	const size_t maxN = SEG * 21 + 7;
	const size_t savedThreads = getNumThreads();
	// the reference with one thread
	setNumThreads(1);
	std::vector<F> ref(maxN);
	CYBOZU_TEST_ASSERT(mzkp::local::fillRandomWithSeed(ref.data(), maxN, seed));
	const size_t segTbl[] = { 0, 1, 2, 20, 21 };
	for (size_t k = 0; k < sizeof(segTbl) / sizeof(segTbl[0]); k++) {
		const size_t seg = segTbl[k];
		const size_t n = (seg == 21) ? 7 : SEG;
		std::vector<F> v;
		refRandomSegment(v, n, seg, seed);
		bool same = true;
		for (size_t i = 0; i < n; i++) if (v[i] != ref[seg * SEG + i]) same = false;
		CYBOZU_TEST_ASSERT(same);
	}
	// the result does not depend on the number of threads or on n
	const size_t threadTbl[] = { 1, 2, 3, 64 };
	const size_t nTbl[] = { 0, 1, 2, 63, 64, 65, SEG - 1, SEG, SEG + 1, 4 * SEG - 1, 4 * SEG, 4 * SEG + 1, 8 * SEG + 3, maxN };
	for (size_t ti = 0; ti < sizeof(threadTbl) / sizeof(threadTbl[0]); ti++) {
		setNumThreads(threadTbl[ti]);
		for (size_t ni = 0; ni < sizeof(nTbl) / sizeof(nTbl[0]); ni++) {
			const size_t n = nTbl[ni];
			std::vector<F> v(n + 1);
			v[n] = 123;
			CYBOZU_TEST_ASSERT(mzkp::local::fillRandomWithSeed(v.data(), n, seed));
			CYBOZU_TEST_EQUAL(v[n], F(123)); // not written beyond n
			bool same = true;
			for (size_t i = 0; i < n; i++) if (v[i] != ref[i]) same = false;
			CYBOZU_TEST_ASSERT(same);
		}
	}
	setNumThreads(savedThreads);
	// another seed
	{
		std::vector<F> v(100);
		CYBOZU_TEST_ASSERT(mzkp::local::fillRandomWithSeed(v.data(), v.size(), seed2));
		size_t diff = 0;
		for (size_t i = 0; i < v.size(); i++) if (v[i] != ref[i]) diff++;
		CYBOZU_TEST_EQUAL(diff, v.size());
	}
	// fillRandom : two calls give different values and the elements are distinct
	{
		const size_t n = 10000;
		std::vector<F> a(n), b(n);
		CYBOZU_TEST_ASSERT(mzkp::local::fillRandom(a.data(), n));
		CYBOZU_TEST_ASSERT(mzkp::local::fillRandom(b.data(), n));
		size_t same = 0, zero = 0, dup = 0;
		for (size_t i = 0; i < n; i++) {
			if (a[i] == b[i]) same++;
			if (a[i].isZero()) zero++;
			if (i > 0 && a[i] == a[i - 1]) dup++;
		}
		CYBOZU_TEST_EQUAL(same, 0u);
		CYBOZU_TEST_EQUAL(zero, 0u);
		CYBOZU_TEST_EQUAL(dup, 0u);
		CYBOZU_TEST_ASSERT(mzkp::local::fillRandom(a.data(), 0));
	}
}

CYBOZU_TEST_AUTO(fillRandom)
{
	testFillRandom<mcl::Fr>();
	testFillRandom<mcl::Fp>();
}
#endif

// ThreadLimit lowers the number of threads of parallelFor and of the MSM of mcl in its scope
CYBOZU_TEST_AUTO(threadLimit)
{
	typedef mcl::Fr F;
	typedef mcl::G1 G;
	const size_t savedThreads = getNumThreads();
#if MZKP_PAR_MIN_CONS > 0
	// the limit is used only with more than MZKP_PAR_MANY_THREADS threads
	setNumThreads(MZKP_PAR_MANY_THREADS);
	CYBOZU_TEST_EQUAL(numThreadsForCons(0), 0u);
	CYBOZU_TEST_EQUAL(numThreadsForCons(MZKP_PAR_MIN_CONS * 1000), 0u);
	setNumThreads(MZKP_PAR_MANY_THREADS + 1);
	CYBOZU_TEST_EQUAL(numThreadsForCons(0), size_t(MZKP_PAR_MIN_THREADS));
	CYBOZU_TEST_EQUAL(numThreadsForCons(MZKP_PAR_MIN_CONS * MZKP_PAR_MIN_THREADS - 1), size_t(MZKP_PAR_MIN_THREADS));
	CYBOZU_TEST_EQUAL(numThreadsForCons(MZKP_PAR_MIN_CONS * (MZKP_PAR_MIN_THREADS + 1)), size_t(MZKP_PAR_MIN_THREADS + 1));
	CYBOZU_TEST_EQUAL(numThreadsForCons(MZKP_PAR_MIN_CONS * 1000), 1000u);
#else
	CYBOZU_TEST_EQUAL(numThreadsForCons(100), 0u);
#endif
	setNumThreads(8);
	CYBOZU_TEST_EQUAL(getActiveNumThreads(), 8u);
	// the reference of the MSM with all the threads
	const size_t n = 300;
	std::vector<G> pts(n);
	std::vector<F> sc(n);
	for (size_t i = 0; i < n; i++) {
		mcl::hashAndMapToG1(pts[i], &i, sizeof(i));
		sc[i].setByCSPRNG();
	}
	G ref;
	mzkp::local::msm(ref, pts.data(), sc.data(), n);
	const size_t limitTbl[] = { 0, 1, 3, 8, 100 };
	for (size_t li = 0; li < sizeof(limitTbl) / sizeof(limitTbl[0]); li++) {
		const size_t limit = limitTbl[li];
		const size_t expected = (limit == 0 || limit > 8) ? 8 : limit;
		{
			const ThreadLimit tl(limit);
			CYBOZU_TEST_EQUAL(getActiveNumThreads(), expected);
			CYBOZU_TEST_EQUAL(getNumThreads(), 8u);
			// the number of chunks of parallelFor and the cover of [0, 1000)
			std::vector<uint8_t> hit(1000);
			std::vector<uint8_t> tidUsed(8);
			parallelFor(hit.size(), 1, [&](size_t begin, size_t end, size_t tid) {
				if (tid < tidUsed.size()) tidUsed[tid] = 1;
				for (size_t i = begin; i < end; i++) hit[i]++;
			});
			size_t chunks = 0, covered = 0;
			for (size_t i = 0; i < tidUsed.size(); i++) chunks += tidUsed[i];
			for (size_t i = 0; i < hit.size(); i++) if (hit[i] == 1) covered++;
			CYBOZU_TEST_EQUAL(chunks, expected);
			CYBOZU_TEST_EQUAL(covered, hit.size());
			// the MSM of mcl gives the same result
			G z;
			mzkp::local::msm(z, pts.data(), sc.data(), n);
			CYBOZU_TEST_EQUAL(z, ref);
			// nested: the smallest limit is used and the outer one is restored
			{
				const ThreadLimit inner(2);
				CYBOZU_TEST_EQUAL(getActiveNumThreads(), expected < 2 ? expected : size_t(2));
				const ThreadLimit larger(5);
				CYBOZU_TEST_EQUAL(getActiveNumThreads(), expected < 2 ? expected : size_t(2));
			}
			CYBOZU_TEST_EQUAL(getActiveNumThreads(), expected);
		}
		CYBOZU_TEST_EQUAL(getActiveNumThreads(), 8u);
	}
	setNumThreads(savedThreads);
}

CYBOZU_TEST_AUTO(pad)
{
	testPad<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testPad<GrumpkinEngine>();
#endif
}
