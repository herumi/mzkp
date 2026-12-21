#include <mzkp/spartan/ppsnark.hpp>
#include <mzkp/spartan/snark.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <stdio.h>

using namespace mzkp;
typedef mcl::Fr F;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initCurve());
}

std::vector<F> bitsOf(size_t i, size_t n)
{
	std::vector<F> x(n);
	for (size_t j = 0; j < n; j++) x[j] = (i >> (n - 1 - j)) & 1;
	return x;
}

CYBOZU_TEST_AUTO(identity)
{
	const size_t n = 5;
	for (size_t i = 0; i < (1u << n); i++) {
		std::vector<F> x = bitsOf(i, n);
		CYBOZU_TEST_EQUAL(IdentityPoly<F>::evaluate(n, x.data()), F(int(i)));
	}
	// multilinear : evaluate(r) = sum_i i eq(r, bits(i))
	std::vector<F> r(n);
	for (size_t i = 0; i < n; i++) setRand(r[i]);
	std::vector<F> Z(1 << n);
	for (size_t i = 0; i < Z.size(); i++) Z[i] = int(i);
	CYBOZU_TEST_EQUAL(IdentityPoly<F>::evaluate(n, r.data()), MultilinearPoly<F>(Z).evaluate(r));
}

CYBOZU_TEST_AUTO(maskedEq)
{
	const size_t n = 5, m = 3;
	std::vector<F> r(n), x(n);
	for (size_t i = 0; i < n; i++) {
		setRand(r[i]);
		setRand(x[i]);
	}
	std::vector<F> e;
	MaskedEqPoly<F>::evals(e, r, m);
	std::vector<F> full;
	EqPoly<F>::evals(full, r);
	for (size_t i = 0; i < e.size(); i++) {
		if (i < (1u << m)) {
			CYBOZU_TEST_ASSERT(e[i].isZero());
		} else {
			CYBOZU_TEST_EQUAL(e[i], full[i]);
		}
	}
	CYBOZU_TEST_EQUAL(MaskedEqPoly<F>::evaluate(r, m, x), MultilinearPoly<F>(e).evaluate(x));
	// m = 0 : nothing masked except the index 0
	MaskedEqPoly<F>::evals(e, r, 0);
	CYBOZU_TEST_ASSERT(e[0].isZero());
	CYBOZU_TEST_EQUAL(MaskedEqPoly<F>::evaluate(r, 0, x), MultilinearPoly<F>(e).evaluate(x));
}

CYBOZU_TEST_AUTO(batchInverse)
{
	std::vector<F> v(10), w;
	for (size_t i = 0; i < v.size(); i++) setRand(v[i]);
	w = v;
	CYBOZU_TEST_ASSERT(batchInverse(w));
	for (size_t i = 0; i < v.size(); i++) CYBOZU_TEST_EQUAL(v[i] * w[i], 1);
	v[3].clear();
	w = v;
	CYBOZU_TEST_ASSERT(!batchInverse(w));
	CYBOZU_TEST_ASSERT(w == v);
	std::vector<F> one(1, F(7));
	CYBOZU_TEST_ASSERT(batchInverse(one));
	CYBOZU_TEST_EQUAL(one[0] * F(7), 1);
}

// x^3 + x + 5 = y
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

CYBOZU_TEST_AUTO(sparkRepr)
{
	R1CSShape<F> S0, S;
	makeCubicShape(S0);
	S0.getPadded(S); // numVars 4, numCons 4, numIO 1, nnz 11
	CYBOZU_TEST_EQUAL(S.nnz(), 11u);
	CYBOZU_TEST_EQUAL(S.sparkSize(), 16u); // max(11, 8, 4) -> 16
	SparkRepr<F> R;
	R.set(S);
	CYBOZU_TEST_EQUAL(R.N, 16u);
	// the entries : A (5), B (3), C (3), padding (5)
	CYBOZU_TEST_EQUAL(R.rowIdx[0], 0u);
	CYBOZU_TEST_EQUAL(R.valA[0], 1);
	CYBOZU_TEST_ASSERT(R.valB[0].isZero() && R.valC[0].isZero());
	CYBOZU_TEST_EQUAL(R.valB[5], 1);
	CYBOZU_TEST_EQUAL(R.colIdx[5], 0u); // B[0][0]
	CYBOZU_TEST_EQUAL(R.colIdx[8], 1u); // C[0][1]
	CYBOZU_TEST_EQUAL(R.rowIdx[11], 0u); // padding
	CYBOZU_TEST_EQUAL(R.colIdx[11], 15u);
	// ts : the number of entries per address
	F sumRow, sumCol;
	sumRow.clear();
	sumCol.clear();
	for (size_t i = 0; i < R.N; i++) {
		sumRow += R.tsRow[i];
		sumCol += R.tsCol[i];
	}
	CYBOZU_TEST_EQUAL(sumRow, F(16));
	CYBOZU_TEST_EQUAL(sumCol, F(16));
	CYBOZU_TEST_EQUAL(R.tsCol[15], F(5)); // the padding
	// sum_i Lrow[i] Lcol[i] val_M[i] = M~(rx, ry) for random points
	const size_t nx = 2, ny = 3, logN = 4;
	std::vector<F> rx(nx), ry(ny), rOuterFull(logN);
	for (size_t i = 0; i < nx; i++) setRand(rx[i]);
	for (size_t i = 0; i < ny; i++) setRand(ry[i]);
	for (size_t i = 0; i < logN - nx; i++) setRand(rOuterFull[i]);
	for (size_t i = 0; i < nx; i++) rOuterFull[logN - nx + i] = rx[i];
	F factor = 1;
	for (size_t i = 0; i < logN - nx; i++) factor *= F(1) - rOuterFull[i];
	// z~(ry) with z = eq(ry) table as the "memory" : use z = random vector of length 8 (2 numVars)
	std::vector<F> z(8);
	for (size_t i = 0; i < 8; i++) setRand(z[i]);
	std::vector<F> memRow, memCol, Lrow, Lcol;
	R.evaluationOracles(memRow, memCol, Lrow, Lcol, rOuterFull, z);
	CYBOZU_TEST_EQUAL(memRow.size(), 16u);
	CYBOZU_TEST_EQUAL(Lcol[11], memCol[15]);
	CYBOZU_TEST_ASSERT(memCol[15].isZero());
	// compare with the direct evaluation : sum_(row, col, val) eq(rx)[row] z[col] val = factor^-1 sum_i Lrow Lcol val
	std::vector<F> Tx;
	EqPoly<F>::evals(Tx, rx);
	const SparseMatrix<F> *Ms[3] = { &S.A, &S.B, &S.C };
	const std::vector<F> *vals[3] = { &R.valA, &R.valB, &R.valC };
	for (int m = 0; m < 3; m++) {
		F direct;
		direct.clear();
		for (uint32_t r = 0; r < Ms[m]->numRows; r++) {
			for (uint32_t k = Ms[m]->rowPtr[r]; k < Ms[m]->rowPtr[r + 1]; k++) {
				direct += Tx[r] * z[Ms[m]->colIdx[k]] * Ms[m]->val[k];
			}
		}
		F viaL;
		viaL.clear();
		for (size_t i = 0; i < R.N; i++) viaL += Lrow[i] * Lcol[i] * (*vals[m])[i];
		CYBOZU_TEST_EQUAL(viaL, factor * direct);
	}
	// commit
	CommitmentKey<mcl::G1> ck;
	ck.setup("spark", 16);
	SparkRepr<F>::Commitment<mcl::G1> c;
	CYBOZU_TEST_ASSERT(R.commit(c, ck));
	CommitmentKey<mcl::G1> small;
	small.setup("spark", 8);
	CYBOZU_TEST_ASSERT(!R.commit(c, small));
}

// an instance of the generic batched sum-check : eq(tau) (A B - C) (cubic) and eq(tau2) D (quadratic)
struct TestInstance : SumcheckInstance<F> {
	MultilinearPoly<F> eq, A, B, C, eq2, D;
	size_t numClaims() const override { return 2; }
	void evalPoints(F *p0, F *c3, F *pm1) const override
	{
		const size_t half = A.size() / 2;
		p0[0].clear(); c3[0].clear(); pm1[0].clear();
		p0[1].clear(); c3[1].clear(); pm1[1].clear();
		for (size_t i = 0; i < half; i++) {
			F dE = eq.Z[half + i] - eq.Z[i], dA = A.Z[half + i] - A.Z[i], dB = B.Z[half + i] - B.Z[i], dC = C.Z[half + i] - C.Z[i];
			p0[0] += eq.Z[i] * (A.Z[i] * B.Z[i] - C.Z[i]);
			pm1[0] += (eq.Z[i] - dE) * ((A.Z[i] - dA) * (B.Z[i] - dB) - (C.Z[i] - dC));
			c3[0] += dE * dA * dB;
			F dE2 = eq2.Z[half + i] - eq2.Z[i], dD = D.Z[half + i] - D.Z[i];
			p0[1] += eq2.Z[i] * D.Z[i];
			pm1[1] += (eq2.Z[i] - dE2) * (D.Z[i] - dD);
		}
	}
	void bind(const F& r) override
	{
		eq.bindTop(r); A.bindTop(r); B.bindTop(r); C.bindTop(r); eq2.bindTop(r); D.bindTop(r);
	}
};

CYBOZU_TEST_AUTO(sumcheckBatched)
{
	const size_t n = 4;
	TestInstance inst;
	std::vector<F> tau(n), tau2(n);
	for (size_t i = 0; i < n; i++) { setRand(tau[i]); setRand(tau2[i]); }
	EqPoly<F>::evals(inst.eq.Z, tau);
	EqPoly<F>::evals(inst.eq2.Z, tau2);
	MultilinearPoly<F> *ps[4] = { &inst.A, &inst.B, &inst.C, &inst.D };
	for (int k = 0; k < 4; k++) {
		ps[k]->Z.resize(1 << n);
		for (size_t i = 0; i < ps[k]->Z.size(); i++) setRand(ps[k]->Z[i]);
	}
	TestInstance orig = inst;
	std::vector<F> claims(2);
	claims[0].clear();
	claims[1].clear();
	for (size_t i = 0; i < (1u << n); i++) {
		claims[0] += inst.eq.Z[i] * (inst.A.Z[i] * inst.B.Z[i] - inst.C.Z[i]);
		claims[1] += inst.eq2.Z[i] * inst.D.Z[i];
	}
	std::vector<F> coeffs(2);
	coeffs[0] = 1;
	setRand(coeffs[1]);
	std::vector<SumcheckInstance<F>*> insts(1, &inst);
	SumcheckProof<F> proof;
	std::vector<F> r;
	Transcript<F> tp("b");
	CYBOZU_TEST_ASSERT(proof.proveBatched(r, n, claims, coeffs, insts, tp));
	CYBOZU_TEST_EQUAL(proof.numRounds(), n);
	// verify
	Transcript<F> tv("b");
	F e;
	std::vector<F> r2;
	CYBOZU_TEST_ASSERT(proof.verify(e, r2, claims[0] * coeffs[0] + claims[1] * coeffs[1], n, 3, tv));
	CYBOZU_TEST_ASSERT(r == r2);
	F expect = coeffs[0] * EqPoly<F>::evaluate(tau, r) * (orig.A.evaluate(r) * orig.B.evaluate(r) - orig.C.evaluate(r))
		+ coeffs[1] * EqPoly<F>::evaluate(tau2, r) * orig.D.evaluate(r);
	CYBOZU_TEST_EQUAL(e, expect);
	// the bound polynomials hold the final values
	CYBOZU_TEST_EQUAL(inst.A.Z[0], orig.A.evaluate(r));
	// a wrong claim gives a wrong final value
	std::vector<F> bad = claims;
	bad[1] += 1;
	TestInstance inst2 = orig;
	std::vector<SumcheckInstance<F>*> insts2(1, &inst2);
	SumcheckProof<F> proof2;
	Transcript<F> tp2("b");
	CYBOZU_TEST_ASSERT(proof2.proveBatched(r, n, bad, coeffs, insts2, tp2));
	Transcript<F> tv2("b");
	CYBOZU_TEST_ASSERT(proof2.verify(e, r2, bad[0] * coeffs[0] + bad[1] * coeffs[1], n, 3, tv2));
	expect = coeffs[0] * EqPoly<F>::evaluate(tau, r2) * (orig.A.evaluate(r2) * orig.B.evaluate(r2) - orig.C.evaluate(r2))
		+ coeffs[1] * EqPoly<F>::evaluate(tau2, r2) * orig.D.evaluate(r2);
	CYBOZU_TEST_ASSERT(e != expect);
}

#include <mzkp/mzkp.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>

template<class E>
void testPPCubic()
{
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	typedef PreprocessedR1CSSNARK<E> SNARK;
	R1CSShape<S> shape;
	makeCubicShape(shape);
	CommitmentKey<G> ck;
	ck.setup("pp", 16);
	typename SNARK::ProverKey pk;
	typename SNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(SNARK::setup(pk, vk, ck, shape));
	CYBOZU_TEST_EQUAL(vk.N, 16u);
	// a strict pair as relaxed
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
	// wrong instance / proof
	{
		RelaxedR1CSInstance<E> bad = U;
		bad.u += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, ck, bad));
		bad = U;
		bad.X[0] += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, ck, bad));
		typename SNARK::Proof badP = proof;
		badP.evals[8] += 1;
		CYBOZU_TEST_ASSERT(!SNARK::verify(badP, vk, ck, U));
		badP = proof;
		badP.commLrow += ck.h;
		CYBOZU_TEST_ASSERT(!SNARK::verify(badP, vk, ck, U));
		typename SNARK::VerifierKey badVk = vk;
		badVk.comm.valA += ck.h;
		CYBOZU_TEST_ASSERT(!SNARK::verify(proof, badVk, ck, U));
	}
	// a random relaxed pair (derandomized)
	RelaxedR1CSInstance<E> U2;
	RelaxedR1CSWitness<E> W2;
	R1CSShape<S> P;
	shape.getPadded(P);
	CYBOZU_TEST_ASSERT(R1CS<E>::sampleRandomInstanceWitness(U2, W2, P, ck));
	S rW, rE;
	W2.derandomize(rW, rE);
	U2.derandomize(ck.h, rW, rE);
	CYBOZU_TEST_ASSERT(SNARK::prove(proof, ck, pk, P, U2, W2));
	CYBOZU_TEST_ASSERT(SNARK::verify(proof, vk, ck, U2));
	// an unsatisfying witness is rejected
	{
		RelaxedR1CSWitness<E> badW = W2;
		badW.W[1] += 1;
		typename SNARK::Proof p2;
		CYBOZU_TEST_ASSERT(SNARK::prove(p2, ck, pk, P, U2, badW));
		CYBOZU_TEST_ASSERT(!SNARK::verify(p2, vk, ck, U2));
	}
	// a witness with a nonzero padding entry : commit W with 4 entries where W[3] != 0 (the witness bound check must catch it)
	{
		RelaxedR1CSWitness<E> badW = W2;
		badW.W[3] = 5; // the padded shape has numVars 4 ; the 4th variable is a real (padding) variable here, so this is a legal change of W... skip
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
		printf("pp cubic proof size=%zu\n", buf.size());
	}
}

CYBOZU_TEST_AUTO(ppCubic)
{
	testPPCubic<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testPPCubic<GrumpkinEngine>();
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

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

// the augmented primary circuit with the preprocessing key (N = 2^18)
CYBOZU_TEST_AUTO(ppAugmented)
{
	CYBOZU_TEST_ASSERT(initPoseidon());
	CubicStep step;
	PublicParams pp;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(pp.setup(step, true));
	clk.end();
	printf("pp setup (ck1 %zu points) %.1f msec\n", pp.ck1.size(), msec(clk));
	CYBOZU_TEST_EQUAL(pp.ck1.size(), pp.primaryKeySizeForPreprocessing());
	std::vector<F> z0(1, 3);
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	for (int i = 0; i < 2; i++) CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
	// the SNARK takes a derandomized pair (the commitments of the IVC are blinded)
	{
		F rW, rE;
		snark.rW1.derandomize(rW, rE);
		snark.rU1.derandomize(pp.ck1.h, rW, rE);
	}
	typedef PreprocessedR1CSSNARK<BnEngine> SNARK;
	SNARK::ProverKey pk;
	SNARK::VerifierKey vk;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(SNARK::setup(pk, vk, pp.ck1, pp.shape1));
	clk.end();
	printf("pp snark setup N=%llu nnz=%zu %.1f msec\n", (unsigned long long)vk.N, pp.shape1.nnz(), msec(clk));
	SNARK::Proof proof;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(SNARK::prove(proof, pp.ck1, pk, pp.shape1, snark.rU1, snark.rW1));
	clk.end();
	printf("pp prove %.1f msec\n", msec(clk));
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(SNARK::verify(proof, vk, pp.ck1, snark.rU1));
	clk.end();
	printf("pp verify (IPA) %.1f msec\n", msec(clk));
	local::Writer wr(0, 0);
	proof.save(wr);
	printf("pp proof size=%zu\n", wr.pos);
	RelaxedR1CSInstance<BnEngine> bad = snark.rU1;
	bad.u += 1;
	CYBOZU_TEST_ASSERT(!SNARK::verify(proof, vk, pp.ck1, bad));
}
#endif
