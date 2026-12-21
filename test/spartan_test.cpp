#include <mzkp/transcript.hpp>
#include <mzkp/spartan/poly.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>

using namespace mzkp;
typedef mcl::Fr F;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initCurve());
}

CYBOZU_TEST_AUTO(transcript)
{
	Transcript<F> t1("test"), t2("test"), t3("other");
	F a;
	setRand(a);
	t1.absorb("a", a);
	t2.absorb("a", a);
	t3.absorb("a", a);
	F x1 = t1.squeeze("c"), x2 = t2.squeeze("c"), x3 = t3.squeeze("c");
	CYBOZU_TEST_EQUAL(x1, x2);
	CYBOZU_TEST_ASSERT(x1 != x3);
	// consecutive squeezes differ
	F y1 = t1.squeeze("c");
	CYBOZU_TEST_ASSERT(x1 != y1);
	CYBOZU_TEST_EQUAL(y1, t2.squeeze("c"));
	// a different absorb changes the output
	{
		// the label is a part of a string
		const std::string_view sv = std::string_view("testABC").substr(0, 4);
		Transcript<F> u1("test"), u2(sv);
		u1.absorb("test", F(1));
		u2.absorb(sv, F(1));
		CYBOZU_TEST_EQUAL(u1.squeeze("test"), u2.squeeze(sv));
	}
	Transcript<F> t4("test");
	t4.absorb("b", a);
	CYBOZU_TEST_ASSERT(t4.squeeze("c") != x1);
	// points and instances
	mcl::G1 P = BnEngine::getBasePoint();
	Transcript<F> t5("p"), t6("p");
	t5.absorbPoint("P", P);
	t6.absorbPoint("P", P + P);
	CYBOZU_TEST_ASSERT(t5.squeeze("c") != t6.squeeze("c"));
}

// bits of i (MSB first) as field elements
std::vector<F> bitsOf(size_t i, size_t n)
{
	std::vector<F> x(n);
	for (size_t j = 0; j < n; j++) x[j] = (i >> (n - 1 - j)) & 1;
	return x;
}

CYBOZU_TEST_AUTO(eq)
{
	const size_t n = 4;
	std::vector<F> r(n);
	for (size_t i = 0; i < n; i++) setRand(r[i]);
	std::vector<F> e;
	EqPoly<F>::evals(e, r);
	CYBOZU_TEST_EQUAL(e.size(), size_t(1) << n);
	F sum;
	sum.clear();
	for (size_t i = 0; i < e.size(); i++) {
		CYBOZU_TEST_EQUAL(e[i], EqPoly<F>::evaluate(r, bitsOf(i, n)));
		sum += e[i];
	}
	CYBOZU_TEST_EQUAL(sum, 1); // sum of eq over the cube is 1
	// MSB first : index 8 = 1000
	CYBOZU_TEST_EQUAL(e[8], r[0] * (F(1) - r[1]) * (F(1) - r[2]) * (F(1) - r[3]));
	// eq(x, x) = 1 on the cube
	CYBOZU_TEST_EQUAL(EqPoly<F>::evaluate(bitsOf(5, n), bitsOf(5, n)), 1);
	CYBOZU_TEST_EQUAL(EqPoly<F>::evaluate(bitsOf(5, n), bitsOf(6, n)), 0);
}

CYBOZU_TEST_AUTO(log2ceilTest)
{
	const size_t top = size_t(1) << (sizeof(size_t) * 8 - 1);
	const struct {
		size_t n;
		size_t k;
	} tbl[] = {
		{ 0, 0 }, { 1, 0 }, { 2, 1 }, { 3, 2 }, { 4, 2 }, { 5, 3 }, { 8, 3 }, { 9, 4 }, { 1024, 10 }, { 1025, 11 },
		{ top - 1, sizeof(size_t) * 8 - 1 }, { top, sizeof(size_t) * 8 - 1 },
		// 2^k is not representable (it did not return)
		{ top + 1, sizeof(size_t) * 8 }, { size_t(-1), sizeof(size_t) * 8 },
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		CYBOZU_TEST_EQUAL(log2ceil(tbl[i].n), tbl[i].k);
	}
}

CYBOZU_TEST_AUTO(multilinear)
{
	const size_t n = 4;
	std::vector<F> Z(1 << n);
	for (size_t i = 0; i < Z.size(); i++) setRand(Z[i]);
	MultilinearPoly<F> P(Z);
	CYBOZU_TEST_EQUAL(P.numVars(), n);
	// evaluate on the cube gives Z
	for (size_t i = 0; i < Z.size(); i++) CYBOZU_TEST_EQUAL(P.evaluate(bitsOf(i, n)), Z[i]);
	std::vector<F> r(n);
	for (size_t i = 0; i < n; i++) setRand(r[i]);
	F v = P.evaluate(r);
	// binding the variables from the top gives the same value
	MultilinearPoly<F> Q = P;
	for (size_t j = 0; j < n; j++) Q.bindTop(r[j]);
	CYBOZU_TEST_EQUAL(Q.size(), 1u);
	CYBOZU_TEST_EQUAL(Q.Z[0], v);
	// linear in each variable : P(r) = (1 - r0) P(0, r') + r0 P(1, r')
	std::vector<F> r0 = r, r1 = r;
	r0[0] = 0;
	r1[0] = 1;
	CYBOZU_TEST_EQUAL(v, (F(1) - r[0]) * P.evaluate(r0) + r[0] * P.evaluate(r1));
	// sparse : the dense polynomial with zeros at the end
	std::vector<F> Zs(Z.begin(), Z.begin() + 5);
	std::vector<F> Zd = Zs;
	Zd.resize(Z.size());
	for (size_t i = 5; i < Zd.size(); i++) Zd[i].clear();
	CYBOZU_TEST_EQUAL(SparsePoly<F>::evaluate(n, Zs.data(), Zs.size(), r.data()), MultilinearPoly<F>(Zd).evaluate(r));
}

// evaluateWith (the two small tables, 0 and 1 without the multiplication) agrees with the full table
CYBOZU_TEST_AUTO(multilinearSplit)
{
	for (size_t n = 0; n <= 15; n++) {
		const size_t N = size_t(1) << n;
		std::vector<F> r(n);
		for (size_t i = 0; i < n; i++) setRand(r[i]);
		std::vector<F> e;
		EqPoly<F>::evals(e, r.data(), n);
		for (int kind = 0; kind < 4; kind++) {
			// 0 : random, 1 : 0 / 1 / random, 2 : zeros in the upper half, 3 : all zero
			std::vector<F> Z(N);
			for (size_t i = 0; i < N; i++) {
				F x;
				setRand(x);
				uint8_t b[32];
				const size_t len = x.serialize(b, sizeof(b));
				const int sel = len > 0 ? b[0] % 4 : 0;
				switch (kind) {
				case 0: Z[i] = x; break;
				case 1: if (sel == 0) Z[i].clear(); else if (sel == 1) Z[i] = 1; else Z[i] = x; break;
				case 2: if (i < N / 2) Z[i] = sel < 2 ? F(sel) : x; else Z[i].clear(); break;
				default: Z[i].clear(); break;
				}
			}
			F expect;
			expect.clear();
			for (size_t i = 0; i < N; i++) expect += Z[i] * e[i];
			F v;
			MultilinearPoly<F>::evaluateWith(v, Z.data(), N, r.data(), n);
			CYBOZU_TEST_EQUAL(v, expect);
		}
	}
}

CYBOZU_TEST_AUTO(unipoly)
{
	UniPoly<F> p;
	p.c.resize(4);
	for (size_t i = 0; i < 4; i++) setRand(p.c[i]);
	F e0 = p.evaluate(F(0)), e1 = p.evaluate(F(1)), em1 = p.evaluate(F(-1));
	CYBOZU_TEST_EQUAL(e0, p.evalAtZero());
	CYBOZU_TEST_EQUAL(e1, p.evalAtOne());
	UniPoly<F> q = UniPoly<F>::fromEvalsDeg3(e0, e1, p.c[3], em1);
	CYBOZU_TEST_EQUAL(q.c.size(), 4u);
	for (size_t i = 0; i < 4; i++) CYBOZU_TEST_EQUAL(q.c[i], p.c[i]);
	UniPoly<F> p2;
	p2.c.assign(p.c.begin(), p.c.begin() + 3);
	UniPoly<F> q2 = UniPoly<F>::fromEvalsDeg2(p2.evaluate(F(0)), p2.evaluate(F(1)), p2.c[2]);
	for (size_t i = 0; i < 3; i++) CYBOZU_TEST_EQUAL(q2.c[i], p2.c[i]);
	// compress / decompress
	std::vector<F> comp;
	p.compress(comp);
	CYBOZU_TEST_EQUAL(comp.size(), 3u);
	UniPoly<F> d = UniPoly<F>::decompress(comp, e0 + e1);
	for (size_t i = 0; i < 4; i++) CYBOZU_TEST_EQUAL(d.c[i], p.c[i]);
	F r;
	setRand(r);
	CYBOZU_TEST_EQUAL(d.evaluate(r), p.evaluate(r));
}

#include <mzkp/spartan/sumcheck.hpp>
#include <mzkp/spartan/ipa.hpp>

void randPoly(MultilinearPoly<F>& P, size_t n)
{
	P.Z.resize(size_t(1) << n);
	for (size_t i = 0; i < P.Z.size(); i++) setRand(P.Z[i]);
}

CYBOZU_TEST_AUTO(sumcheckCubic)
{
	const size_t n = 5;
	MultilinearPoly<F> A, B, C;
	randPoly(A, n);
	randPoly(B, n);
	randPoly(C, n);
	std::vector<F> tau(n);
	for (size_t i = 0; i < n; i++) setRand(tau[i]);
	// the true sum
	std::vector<F> eq;
	EqPoly<F>::evals(eq, tau);
	F claim;
	claim.clear();
	for (size_t i = 0; i < A.size(); i++) claim += eq[i] * (A.Z[i] * B.Z[i] - C.Z[i]);
	MultilinearPoly<F> A2 = A, B2 = B, C2 = C;
	SumcheckProof<F> proof;
	std::vector<F> r;
	F evals[3];
	Transcript<F> tp("sc");
	CYBOZU_TEST_ASSERT(proof.proveCubicWithEq(r, evals, claim, tau, A2, B2, C2, tp));
	CYBOZU_TEST_EQUAL(proof.numRounds(), n);
	CYBOZU_TEST_EQUAL(evals[0], A.evaluate(r));
	CYBOZU_TEST_EQUAL(evals[1], B.evaluate(r));
	CYBOZU_TEST_EQUAL(evals[2], C.evaluate(r));
	Transcript<F> tv("sc");
	F e;
	std::vector<F> r2;
	CYBOZU_TEST_ASSERT(proof.verify(e, r2, claim, n, 3, tv));
	CYBOZU_TEST_ASSERT(r == r2);
	CYBOZU_TEST_EQUAL(e, EqPoly<F>::evaluate(tau, r) * (evals[0] * evals[1] - evals[2]));
	// a wrong claim fails (the final value does not match)
	Transcript<F> tv2("sc");
	CYBOZU_TEST_ASSERT(proof.verify(e, r2, claim + 1, n, 3, tv2));
	CYBOZU_TEST_ASSERT(e != EqPoly<F>::evaluate(tau, r2) * (A.evaluate(r2) * B.evaluate(r2) - C.evaluate(r2)));
	// degree bound / rounds
	Transcript<F> tv3("sc");
	CYBOZU_TEST_ASSERT(!proof.verify(e, r2, claim, n, 2, tv3));
	CYBOZU_TEST_ASSERT(!proof.verify(e, r2, claim, n + 1, 3, tv3));
}

/*
	the outer sum-check for all small sizes : random tables (claim != 0), tables with A B = C on the cube (with and without zeroOnCube,
	the proofs must be the same), and tau with 0 and 1 (t(1) can not be recovered from the claim)
*/
CYBOZU_TEST_AUTO(sumcheckCubicSplitEq)
{
	for (size_t n = 0; n <= 11; n++) {
		for (int mode = 0; mode < 4; mode++) {
			MultilinearPoly<F> A, B, C;
			randPoly(A, n);
			randPoly(B, n);
			randPoly(C, n);
			const bool sat = mode == 1;
			if (sat) {
				for (size_t i = 0; i < A.size(); i++) C.Z[i] = A.Z[i] * B.Z[i];
			}
			std::vector<F> tau(n);
			for (size_t i = 0; i < n; i++) setRand(tau[i]);
			if (mode == 2) {
				for (size_t i = 0; i < n; i += 2) tau[i] = 0;
			}
			if (mode == 3) {
				for (size_t i = 0; i < n; i++) tau[i] = (i % 3) == 0 ? 1 : 0;
			}
			std::vector<F> eq;
			EqPoly<F>::evals(eq, tau);
			F claim;
			claim.clear();
			for (size_t i = 0; i < A.size(); i++) claim += eq[i] * (A.Z[i] * B.Z[i] - C.Z[i]);
			if (sat) CYBOZU_TEST_ASSERT(claim.isZero());
			SumcheckProof<F> proof[2];
			const int num = sat ? 2 : 1;
			for (int k = 0; k < num; k++) {
				MultilinearPoly<F> A2 = A, B2 = B, C2 = C;
				std::vector<F> r;
				F evals[3];
				Transcript<F> tp("sc");
				CYBOZU_TEST_ASSERT(proof[k].proveCubicWithEq(r, evals, claim, tau, A2, B2, C2, tp, k == 1));
				CYBOZU_TEST_EQUAL(proof[k].numRounds(), n);
				CYBOZU_TEST_EQUAL(evals[0], A.evaluate(r));
				CYBOZU_TEST_EQUAL(evals[1], B.evaluate(r));
				CYBOZU_TEST_EQUAL(evals[2], C.evaluate(r));
				Transcript<F> tv("sc");
				F e;
				std::vector<F> r2;
				CYBOZU_TEST_ASSERT(proof[k].verify(e, r2, claim, n, 3, tv));
				CYBOZU_TEST_ASSERT(r == r2);
				CYBOZU_TEST_EQUAL(e, EqPoly<F>::evaluate(tau, r) * (evals[0] * evals[1] - evals[2]));
			}
			if (sat) CYBOZU_TEST_ASSERT(proof[0].polys == proof[1].polys);
		}
	}
}

CYBOZU_TEST_AUTO(sumcheckQuad)
{
	const size_t n = 4;
	MultilinearPoly<F> A, B;
	randPoly(A, n);
	randPoly(B, n);
	F claim;
	claim.clear();
	for (size_t i = 0; i < A.size(); i++) claim += A.Z[i] * B.Z[i];
	MultilinearPoly<F> A2 = A, B2 = B;
	SumcheckProof<F> proof;
	std::vector<F> r;
	F evals[2];
	Transcript<F> tp("sc");
	CYBOZU_TEST_ASSERT(proof.proveQuadProd(r, evals, claim, A2, B2, tp));
	Transcript<F> tv("sc");
	F e;
	std::vector<F> r2;
	CYBOZU_TEST_ASSERT(proof.verify(e, r2, claim, n, 2, tv));
	CYBOZU_TEST_ASSERT(r == r2);
	CYBOZU_TEST_EQUAL(e, A.evaluate(r) * B.evaluate(r));
	CYBOZU_TEST_EQUAL(evals[0] * evals[1], e);
}

/*
	the inner sum-check with the lengths of the nonzero prefixes : the proof and the evaluations are the same as those without the lengths
*/
CYBOZU_TEST_AUTO(sumcheckQuadSparse)
{
	for (size_t n = 1; n <= 11; n++) {
		const size_t h = size_t(1) << (n - 1);
		const size_t loTbl[] = { 0, 1, h / 2, h * 3 / 4 + 1, h - 1, h, h + 100 };
		const size_t hiTbl[] = { 0, 1, 3, h / 2, h, size_t(-1) };
		for (size_t a = 0; a < CYBOZU_NUM_OF_ARRAY(loTbl); a++) {
			for (size_t b = 0; b < CYBOZU_NUM_OF_ARRAY(hiTbl); b++) {
				const size_t lo = loTbl[a], hi = hiTbl[b];
				MultilinearPoly<F> A, B;
				randPoly(A, n);
				randPoly(B, n);
				for (size_t i = 0; i < h; i++) {
					if (i >= lo) {
						A.Z[i].clear();
						B.Z[i].clear();
					}
					if (i >= hi) {
						A.Z[h + i].clear();
						B.Z[h + i].clear();
					}
				}
				F claim;
				claim.clear();
				for (size_t i = 0; i < A.size(); i++) claim += A.Z[i] * B.Z[i];
				SumcheckProof<F> proof[2];
				F evals[2][2];
				for (int k = 0; k < 2; k++) {
					MultilinearPoly<F> A2 = A, B2 = B;
					std::vector<F> r;
					Transcript<F> tp("sc");
					if (k == 0) {
						CYBOZU_TEST_ASSERT(proof[k].proveQuadProd(r, evals[k], claim, A2, B2, tp));
					} else {
						CYBOZU_TEST_ASSERT(proof[k].proveQuadProd(r, evals[k], claim, A2, B2, tp, lo, hi));
					}
					CYBOZU_TEST_EQUAL(evals[k][0], A.evaluate(r));
					CYBOZU_TEST_EQUAL(evals[k][1], B.evaluate(r));
					Transcript<F> tv("sc");
					F e;
					std::vector<F> r2;
					CYBOZU_TEST_ASSERT(proof[k].verify(e, r2, claim, n, 2, tv));
					CYBOZU_TEST_ASSERT(r == r2);
					CYBOZU_TEST_EQUAL(evals[k][0] * evals[k][1], e);
				}
				CYBOZU_TEST_ASSERT(proof[0].polys == proof[1].polys);
			}
		}
	}
}

CYBOZU_TEST_AUTO(sumcheckBatch)
{
	// two polynomials of different sizes
	const size_t n0 = 3, n1 = 5;
	MultilinearPoly<F> P0, P1;
	randPoly(P0, n0);
	randPoly(P1, n1);
	std::vector<std::vector<F> > points(2);
	points[0].resize(n0);
	points[1].resize(n1);
	for (size_t i = 0; i < n0; i++) setRand(points[0][i]);
	for (size_t i = 0; i < n1; i++) setRand(points[1][i]);
	std::vector<F> claims(2);
	claims[0] = P0.evaluate(points[0]);
	claims[1] = P1.evaluate(points[1]);
	std::vector<F> coeffs(2);
	coeffs[0] = 1;
	setRand(coeffs[1]);
	std::vector<MultilinearPoly<F> > P(2);
	P[0] = P0;
	P[1] = P1;
	SumcheckProof<F> proof;
	std::vector<F> r, evals;
	Transcript<F> tp("b");
	CYBOZU_TEST_ASSERT(proof.proveBatchEval(r, evals, claims, P, points, coeffs, tp));
	CYBOZU_TEST_EQUAL(r.size(), n1);
	// evals[i] = P_i(r[n - n_i ..])
	std::vector<F> r0(r.begin() + (n1 - n0), r.end());
	CYBOZU_TEST_EQUAL(evals[0], P0.evaluate(r0));
	CYBOZU_TEST_EQUAL(evals[1], P1.evaluate(r));
	Transcript<F> tv("b");
	F e;
	std::vector<F> r2;
	std::vector<size_t> nr(2);
	nr[0] = n0;
	nr[1] = n1;
	CYBOZU_TEST_ASSERT(proof.verifyBatch(e, r2, claims, nr, coeffs, 2, tv));
	CYBOZU_TEST_ASSERT(r == r2);
	F expect = coeffs[0] * EqPoly<F>::evaluate(points[0], r0) * evals[0] + coeffs[1] * EqPoly<F>::evaluate(points[1], r) * evals[1];
	CYBOZU_TEST_EQUAL(e, expect);
	// the sizes of the claims, the numbers of rounds and the coefficients must be the same
	{
		std::vector<F> c2 = claims, k2 = coeffs;
		std::vector<size_t> n2 = nr;
		c2.push_back(F(0));
		Transcript<F> t1("b");
		CYBOZU_TEST_ASSERT(!proof.verifyBatch(e, r2, c2, nr, coeffs, 2, t1));
		k2.pop_back();
		Transcript<F> t2("b");
		CYBOZU_TEST_ASSERT(!proof.verifyBatch(e, r2, claims, nr, k2, 2, t2));
		k2 = coeffs;
		k2.push_back(F(0));
		Transcript<F> t3("b");
		CYBOZU_TEST_ASSERT(!proof.verifyBatch(e, r2, claims, nr, k2, 2, t3));
		n2.push_back(0);
		Transcript<F> t4("b");
		CYBOZU_TEST_ASSERT(!proof.verifyBatch(e, r2, claims, n2, coeffs, 2, t4));
		// a huge number of rounds is rejected before the doublings
		n2 = nr;
		n2[1] = size_t(-1);
		Transcript<F> t5("b");
		CYBOZU_TEST_ASSERT(!proof.verifyBatch(e, r2, claims, n2, coeffs, 2, t5));
	}
	// a wrong claim
	std::vector<F> bad = claims;
	bad[0] += 1;
	Transcript<F> tp2("b");
	std::vector<MultilinearPoly<F> > P2(2);
	P2[0] = P0;
	P2[1] = P1;
	SumcheckProof<F> proof2;
	CYBOZU_TEST_ASSERT(proof2.proveBatchEval(r, evals, bad, P2, points, coeffs, tp2));
	Transcript<F> tv2("b");
	CYBOZU_TEST_ASSERT(proof2.verifyBatch(e, r2, bad, nr, coeffs, 2, tv2));
	expect = coeffs[0] * EqPoly<F>::evaluate(points[0], std::vector<F>(r2.begin() + (n1 - n0), r2.end())) * evals[0] + coeffs[1] * EqPoly<F>::evaluate(points[1], r2) * evals[1];
	CYBOZU_TEST_ASSERT(e != expect);
}

template<class E>
void testIPA(size_t n)
{
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	CommitmentKey<G> ck;
	ck.setup("ipa", size_t(1) << n);
	std::vector<S> poly(size_t(1) << n), point(n);
	for (size_t i = 0; i < poly.size(); i++) poly[i].setByCSPRNG(g_rg);
	for (size_t i = 0; i < n; i++) point[i].setByCSPRNG(g_rg);
	S zero;
	zero.clear();
	G comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, poly, zero));
	S eval = MultilinearPoly<S>(poly).evaluate(point);
	typename IPA<G>::Proof proof;
	typename IPA<G>::ProverKey pk;
	typename IPA<G>::VerifierKey vk;
	CYBOZU_TEST_ASSERT(IPA<G>::setup(pk, vk, ck));
	Transcript<S> tp("ipa");
	CYBOZU_TEST_ASSERT(IPA<G>::prove(proof, ck, pk, tp, comm, poly, point, eval));
	CYBOZU_TEST_EQUAL(proof.L.size(), n);
	Transcript<S> tv("ipa");
	CYBOZU_TEST_ASSERT(IPA<G>::verify(vk, ck, tv, comm, point, eval, proof));
	// wrong eval / point / comm / proof
	Transcript<S> t1("ipa");
	CYBOZU_TEST_ASSERT(!IPA<G>::verify(vk, ck, t1, comm, point, eval + 1, proof));
	std::vector<S> badPoint = point;
	badPoint[0] += 1;
	Transcript<S> t2("ipa");
	CYBOZU_TEST_ASSERT(!IPA<G>::verify(vk, ck, t2, comm, badPoint, eval, proof));
	Transcript<S> t3("ipa");
	CYBOZU_TEST_ASSERT(!IPA<G>::verify(vk, ck, t3, comm + ck.h, point, eval, proof));
	typename IPA<G>::Proof bad = proof;
	bad.aHat += 1;
	Transcript<S> t4("ipa");
	CYBOZU_TEST_ASSERT(!IPA<G>::verify(vk, ck, t4, comm, point, eval, bad));
	// different transcript label
	Transcript<S> t5("ipa2");
	CYBOZU_TEST_ASSERT(!IPA<G>::verify(vk, ck, t5, comm, point, eval, proof));
}

/*
	The point must be bound to the challenges of IPA.
	If it is not, then the proof for (u, v) is accepted for another point (u', v') such that bHat is the same,
	where bHat(u, v) = f_0(u) f_1(v), f_j(t) = r_j^-1 + (r_j - r_j^-1) t for the challenges r_j of the rounds.
	This test makes (u', v') from the challenges of the transcript which does not absorb the point :
	they are those of the verifier (and (u', v') is accepted) if IPA does not absorb the point.
*/
template<class E>
void testIPAPoint()
{
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	CommitmentKey<G> ck;
	ck.setup("ipa", 4);
	// poly~(u, v) = u
	std::vector<S> poly(4), point(2);
	poly[0] = 0;
	poly[1] = 0;
	poly[2] = 1;
	poly[3] = 1;
	point[0] = 2;
	point[1] = 3;
	G comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, poly, S(0)));
	const S eval = MultilinearPoly<S>(poly).evaluate(point);
	CYBOZU_TEST_EQUAL(eval, point[0]);
	typename IPA<G>::Proof proof;
	typename IPA<G>::ProverKey pk;
	typename IPA<G>::VerifierKey vk;
	Transcript<S> tp("ipa");
	CYBOZU_TEST_ASSERT(IPA<G>::prove(proof, ck, pk, tp, comm, poly, point, eval));
	Transcript<S> tv("ipa");
	CYBOZU_TEST_ASSERT(IPA<G>::verify(vk, ck, tv, comm, point, eval, proof));
	// the challenges of the rounds without absorbing the point
	S r[2], rInv[2];
	{
		Transcript<S> T("ipa");
		T.domSep("IPA");
		T.absorbPoint("U", comm);
		T.absorb("U", eval);
		S rq;
		T.squeeze("r", rq);
		for (size_t j = 0; j < 2; j++) {
			T.absorbPoint("L", proof.L[j]);
			T.absorbPoint("R", proof.R[j]);
			T.squeeze("r", r[j]);
			S::inv(rInv[j], r[j]);
		}
	}
	auto f = [&](size_t j, const S& t) { return rInv[j] + (r[j] - rInv[j]) * t; };
	const S bHat = f(0, point[0]) * f(1, point[1]);
	std::vector<S> point2(2);
	point2[0] = 3;
	point2[1] = (bHat / f(0, point2[0]) - rInv[1]) / (r[1] - rInv[1]);
	CYBOZU_TEST_EQUAL(f(0, point2[0]) * f(1, point2[1]), bHat);
	CYBOZU_TEST_ASSERT(point2[1] != point[1]);
	// eval is not the value at point2
	CYBOZU_TEST_ASSERT(MultilinearPoly<S>(poly).evaluate(point2) != eval);
	Transcript<S> t2("ipa");
	CYBOZU_TEST_ASSERT(!IPA<G>::verify(vk, ck, t2, comm, point2, eval, proof));
}

CYBOZU_TEST_AUTO(ipaPoint)
{
	testIPAPoint<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testIPAPoint<GrumpkinEngine>();
#endif
}

CYBOZU_TEST_AUTO(ipa)
{
	testIPA<BnEngine>(4);
#if MCL_USE_GRUMPKIN != 0
	testIPA<GrumpkinEngine>(4);
#endif
	testIPA<BnEngine>(12);
}

#include <mzkp/spartan/snark.hpp>
#include <mzkp/mzkp.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <stdio.h>

// x^3 + x + 5 = y (the same as r1cs_test.cpp)
template<class FF>
void makeCubicShape(R1CSShape<FF>& S)
{
	const uint32_t Arow[] = { 0, 1, 2, 2, 2 };
	const uint32_t Acol[] = { 0, 1, 2, 0, 3 };
	const FF Aval[] = { 1, 1, 1, 1, 5 };
	const uint32_t Brow[] = { 0, 1, 2 };
	const uint32_t Bcol[] = { 0, 0, 3 };
	const FF Bval[] = { 1, 1, 1 };
	const uint32_t Crow[] = { 0, 1, 2 };
	const uint32_t Ccol[] = { 1, 2, 4 };
	const FF Cval[] = { 1, 1, 1 };
	bool b = S.set(3, 3, 1, Arow, Acol, Aval, 5, Brow, Bcol, Bval, 3, Crow, Ccol, Cval, 3);
	CYBOZU_TEST_ASSERT(b);
}

template<class E>
void testSnarkCubic()
{
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	typedef RelaxedR1CSSNARK<E> SNARK;
	R1CSShape<S> shape;
	makeCubicShape(shape);
	CommitmentKey<G> ck;
	ck.setup("snark", 4);
	typename SNARK::ProverKey pk;
	typename SNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(SNARK::setup(pk, vk, ck, shape));
	CYBOZU_TEST_EQUAL(vk.S.numCons, 4u);
	// a strict pair
	R1CSInstance<E> u;
	R1CSWitness<E> w;
	w.W.resize(3);
	w.W[0] = 3;
	w.W[1] = 9;
	w.W[2] = 27;
	w.rW.clear();
	u.X.resize(1);
	u.X[0] = 35;
	CYBOZU_TEST_ASSERT(w.commit(u.commW, ck));
	RelaxedR1CSInstance<E> U;
	RelaxedR1CSWitness<E> W;
	U.setFromR1CS(u);
	W.setFromR1CS(shape, w);
	typename SNARK::Proof proof;
	CYBOZU_TEST_ASSERT(SNARK::prove(proof, ck, pk, shape, U, W));
	CYBOZU_TEST_ASSERT(SNARK::verify(proof, vk, ck, U));
	// wrong instance
	{
		RelaxedR1CSInstance<E> bad = U;
		bad.u += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, ck, bad));
		bad = U;
		bad.X[0] += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, ck, bad));
		bad = U;
		bad.commW += ck.h;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, ck, bad));
	}
	// wrong proof
	{
		typename SNARK::Proof bad = proof;
		bad.evalW += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(bad, vk, ck, U));
		bad = proof;
		bad.claimAz += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(bad, vk, ck, U));
	}
	// a really relaxed pair (random) and a folded one
	RelaxedR1CSInstance<E> U2;
	RelaxedR1CSWitness<E> W2;
	CYBOZU_TEST_ASSERT(R1CS<E>::sampleRandomInstanceWitness(U2, W2, vk.S, ck));
	S rW, rE;
	W2.derandomize(rW, rE);
	U2.derandomize(ck.h, rW, rE);
	CYBOZU_TEST_ASSERT(SNARK::prove(proof, ck, pk, vk.S, U2, W2));
	CYBOZU_TEST_ASSERT(SNARK::verify(proof, vk, ck, U2));
	// an unsatisfying pair : the prover's proof must fail
	{
		RelaxedR1CSWitness<E> badW = W2;
		badW.W[0] += 1;
		typename SNARK::Proof p2;
		CYBOZU_TEST_ASSERT(SNARK::prove(p2, ck, pk, vk.S, U2, badW)); // the prover does not check
		CYBOZU_TEST_ASSERT(!SNARK::verify(p2, vk, ck, U2));
	}
	// a blinded witness is rejected
	{
		RelaxedR1CSWitness<E> badW = W2;
		badW.rW = 1;
		CYBOZU_TEST_ASSERT(!SNARK::prove(proof, ck, pk, vk.S, U2, badW));
	}
	// serialize
	{
		local::Writer wr(0, 0);
		proof.save(wr);
		std::vector<uint8_t> buf(wr.pos);
		local::Writer wr2(buf.data(), buf.size());
		proof.save(wr2);
		CYBOZU_TEST_ASSERT(wr2.ok);
		local::Reader rd(buf.data(), buf.size());
		typename SNARK::Proof p3;
		p3.load(rd);
		CYBOZU_TEST_ASSERT(rd.ok);
		CYBOZU_TEST_ASSERT(p3 == proof);
		printf("cubic proof size=%zu\n", buf.size());
	}
}

CYBOZU_TEST_AUTO(snarkCubic)
{
	testSnarkCubic<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testSnarkCubic<GrumpkinEngine>();
#endif
}

// the IVC needs the 2-cycle
#if MCL_USE_GRUMPKIN != 0
struct CubicStep : StepCircuit<F> {
	size_t arity() const override { return 1; }
	bool synthesize(ConstraintSystem<F>& cs, const Lin<F> *zIn, Lin<F> *zOut) const override
	{
		Lin<F> x2, x3;
		cs.sqr(x2, zIn[0]);
		cs.mul(x3, x2, zIn[0]);
		zOut[0] = x3 + zIn[0] + F(5);
		return true;
	}
};

// the augmented circuits of the IVC
CYBOZU_TEST_AUTO(snarkAugmented)
{
	CYBOZU_TEST_ASSERT(initPoseidon());
	CubicStep step;
	PublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(step));
	std::vector<F> z0(1, 3);
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	for (int i = 0; i < 3; i++) CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	// the SNARK takes derandomized pairs (the commitments of the IVC are blinded)
	{
		F rW, rE;
		snark.rW1.derandomize(rW, rE);
		snark.rU1.derandomize(pp.ck1.h, rW, rE);
		mcl::Fp rW2, rE2;
		snark.rW2.derandomize(rW2, rE2);
		snark.rU2.derandomize(pp.ck2.h, rW2, rE2);
	}
	// primary
	{
		typedef RelaxedR1CSSNARK<BnEngine> SNARK;
		SNARK::ProverKey pk;
		SNARK::VerifierKey vk;
		CYBOZU_TEST_ASSERT(SNARK::setup(pk, vk, pp.ck1, pp.shape1));
		printf("primary padded numCons=%u numVars=%u\n", vk.S.numCons, vk.S.numVars);
		SNARK::Proof proof;
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(SNARK::prove(proof, pp.ck1, pk, pp.shape1, snark.rU1, snark.rW1));
		clk.end();
		printf("primary prove %.1f msec\n", clk.getClock() / 1e6);
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(SNARK::verify(proof, vk, pp.ck1, snark.rU1));
		clk.end();
		printf("primary verify %.1f msec\n", clk.getClock() / 1e6);
		local::Writer wr(0, 0);
		proof.save(wr);
		printf("primary proof size=%zu\n", wr.pos);
		RelaxedR1CSInstance<BnEngine> bad = snark.rU1;
		bad.u += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, pp.ck1, bad));
	}
	// secondary
	{
		typedef RelaxedR1CSSNARK<GrumpkinEngine> SNARK;
		SNARK::ProverKey pk;
		SNARK::VerifierKey vk;
		CYBOZU_TEST_ASSERT(SNARK::setup(pk, vk, pp.ck2, pp.shape2));
		SNARK::Proof proof;
		CYBOZU_TEST_ASSERT(SNARK::prove(proof, pp.ck2, pk, pp.shape2, snark.rU2, snark.rW2));
		CYBOZU_TEST_ASSERT(SNARK::verify(proof, vk, pp.ck2, snark.rU2));
	}
}
#endif
