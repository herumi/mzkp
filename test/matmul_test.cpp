#include <mnova/mnova.hpp>
#include <mnova/spartan/matmul.hpp>
#include <mnova/spartan/hyperkzg.hpp>
#include <mnova/kzg.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <chrono>
#include <stdio.h>
#include <stdlib.h>

using namespace mnova;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

CYBOZU_TEST_AUTO(init)
{
	bool b;
	init(&b);
	CYBOZU_TEST_ASSERT(b);
}

// small signed values as the quantized weights, or random elements
template<class F>
void makeMatrix(DenseMatrix<F>& M, size_t rows, size_t cols, bool small)
{
	M.resize(rows, cols);
	for (size_t i = 0; i < M.v.size(); i++) {
		if (small) {
			M.v[i] = F(int64_t(g_rg.get32() % 4096) - 2048);
		} else {
			setRand(M.v[i]);
		}
	}
}

template<class F>
void setRandVec(std::vector<F>& r, size_t n)
{
	r.resize(n);
	for (size_t i = 0; i < n; i++) setRand(r[i]);
}

// M~(ri, rj) by the table
template<class F>
F evalRef(const DenseMatrix<F>& M, const std::vector<F>& ri, const std::vector<F>& rj)
{
	std::vector<F> t;
	M.getTable(t);
	std::vector<F> r = ri;
	r.insert(r.end(), rj.begin(), rj.end());
	return MultilinearPoly<F>(std::move(t)).evaluate(r);
}

template<class F>
void testMatrix()
{
	typedef DenseMatrix<F> Mat;
	const struct {
		size_t a, b, c;
	} tbl[] = {
		{ 1, 1, 1 }, { 1, 3, 1 }, { 2, 2, 2 }, { 3, 5, 7 }, { 8, 4, 1 }, { 5, 17, 3 }, { 16, 16, 16 },
	};
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		const size_t a = tbl[ti].a;
		const size_t b = tbl[ti].b;
		const size_t c = tbl[ti].c;
		Mat A, B, C;
		makeMatrix(A, a, b, false);
		makeMatrix(B, b, c, false);
		CYBOZU_TEST_ASSERT(Mat::mul(C, A, B));
		CYBOZU_TEST_EQUAL(C.rows, a);
		CYBOZU_TEST_EQUAL(C.cols, c);
		for (size_t i = 0; i < a; i++) {
			for (size_t k = 0; k < c; k++) {
				F s = 0;
				for (size_t j = 0; j < b; j++) s += A(i, j) * B(j, k);
				CYBOZU_TEST_EQUAL(C(i, k), s);
			}
		}
		std::vector<F> t;
		A.getTable(t);
		CYBOZU_TEST_EQUAL(t.size(), size_t(1) << A.numVars());
		for (size_t i = 0; i < (size_t(1) << A.rowVars()); i++) {
			for (size_t j = 0; j < (size_t(1) << A.colVars()); j++) {
				const F& x = t[(i << A.colVars()) + j];
				if (i < a && j < b) {
					CYBOZU_TEST_EQUAL(x, A(i, j));
				} else {
					CYBOZU_TEST_ASSERT(x.isZero());
				}
			}
		}
		std::vector<F> ri, rj, rk;
		setRandVec(ri, A.rowVars());
		setRandVec(rj, A.colVars());
		setRandVec(rk, B.colVars());
		CYBOZU_TEST_EQUAL(A.evaluate(ri, rj), evalRef(A, ri, rj));
		CYBOZU_TEST_EQUAL(B.evaluate(rj, rk), evalRef(B, rj, rk));
		// the partial evaluations are the multilinear polynomials of the rest
		std::vector<F> u, w;
		A.bindRows(u, ri);
		CYBOZU_TEST_EQUAL(u.size(), size_t(1) << A.colVars());
		CYBOZU_TEST_EQUAL(MultilinearPoly<F>(u).evaluate(rj), evalRef(A, ri, rj));
		A.bindCols(w, rj);
		CYBOZU_TEST_EQUAL(w.size(), size_t(1) << A.rowVars());
		CYBOZU_TEST_EQUAL(MultilinearPoly<F>(w).evaluate(ri), evalRef(A, ri, rj));
	}
	// wrong sizes
	{
		Mat A(2, 3), B(2, 3), C;
		CYBOZU_TEST_ASSERT(!Mat::mul(C, A, B));
		Mat Z;
		CYBOZU_TEST_ASSERT(!Z.isValid());
		CYBOZU_TEST_ASSERT(!Mat::mul(C, Z, B));
	}
}

CYBOZU_TEST_AUTO(matrix)
{
	testMatrix<mcl::Fr>();
	testMatrix<mcl::Fp>();
}

template<class F>
void testMatMul()
{
	typedef DenseMatrix<F> Mat;
	typedef MatMulProof<F> P;
	const struct {
		size_t a, b, c;
	} tbl[] = {
		{ 1, 1, 1 }, { 1, 2, 1 }, { 2, 1, 2 }, { 1, 5, 1 }, { 2, 2, 2 }, { 3, 5, 7 }, { 10, 30, 1 }, { 16, 64, 1 }, { 5, 17, 3 }, { 16, 16, 16 }, { 33, 9, 20 },
	};
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		const size_t a = tbl[ti].a;
		const size_t b = tbl[ti].b;
		const size_t c = tbl[ti].c;
		Mat A, B, C;
		makeMatrix(A, a, b, (ti & 1) != 0);
		makeMatrix(B, b, c, (ti & 1) != 0);
		CYBOZU_TEST_ASSERT(Mat::mul(C, A, B));
		std::vector<F> ri, rk, rj, rj2;
		setRandVec(ri, A.rowVars());
		setRandVec(rk, B.colVars());
		P proof;
		F claim;
		{
			Transcript<F> T("matmul");
			CYBOZU_TEST_ASSERT(proof.prove(rj, claim, A, B, ri, rk, T));
		}
		CYBOZU_TEST_EQUAL(rj.size(), A.colVars());
		CYBOZU_TEST_EQUAL(claim, evalRef(C, ri, rk));
		CYBOZU_TEST_EQUAL(proof.evalA, evalRef(A, ri, rj));
		CYBOZU_TEST_EQUAL(proof.evalB, evalRef(B, rj, rk));
		{
			Transcript<F> T("matmul");
			CYBOZU_TEST_ASSERT(proof.verify(rj2, claim, A.colVars(), T));
		}
		CYBOZU_TEST_ASSERT(rj2 == rj);
		// serialization
		{
			local::Writer w0(0, 0);
			proof.save(w0);
			std::vector<uint8_t> buf(w0.pos);
			local::Writer wr(buf.data(), buf.size());
			proof.save(wr);
			P p2;
			local::Reader rd(buf.data(), buf.size());
			p2.load(rd);
			CYBOZU_TEST_ASSERT(rd.ok);
			CYBOZU_TEST_EQUAL(rd.pos, buf.size());
			Transcript<F> T("matmul");
			CYBOZU_TEST_ASSERT(p2.verify(rj2, claim, A.colVars(), T));
		}
		// a wrong claim, a wrong number of the variables
		{
			Transcript<F> T("matmul");
			CYBOZU_TEST_ASSERT(!proof.verify(rj2, claim + F(1), A.colVars(), T));
			Transcript<F> T2("matmul");
			CYBOZU_TEST_ASSERT(!proof.verify(rj2, claim, A.colVars() + 1, T2));
		}
		// the claims are bound
		{
			P bad = proof;
			bad.evalA += 1;
			Transcript<F> T("matmul");
			CYBOZU_TEST_ASSERT(!bad.verify(rj2, claim, A.colVars(), T));
			bad = proof;
			bad.evalB += 1;
			Transcript<F> T2("matmul");
			CYBOZU_TEST_ASSERT(!bad.verify(rj2, claim, A.colVars(), T2));
			if (A.colVars() > 0) {
				bad = proof;
				bad.sc.polys[0][0] += 1;
				Transcript<F> T3("matmul");
				CYBOZU_TEST_ASSERT(!bad.verify(rj2, claim, A.colVars(), T3));
			}
		}
		// the proof depends on the transcript (if there is a round)
		if (A.colVars() > 0) {
			Transcript<F> T("another");
			const bool ok = proof.verify(rj2, claim, A.colVars(), T);
			CYBOZU_TEST_ASSERT(!ok || rj2 != rj);
		}
		// a wrong product : the claim of the prover is not that of C
		{
			Mat C2 = C;
			C2(a - 1, c - 1) += 1;
			CYBOZU_TEST_ASSERT(claim != evalRef(C2, ri, rk));
		}
	}
	// wrong sizes
	{
		Mat A, B;
		makeMatrix(A, 4, 3, true);
		makeMatrix(B, 4, 3, true);
		P proof;
		F claim;
		std::vector<F> ri(2), rk(2), rj;
		Transcript<F> T("matmul");
		CYBOZU_TEST_ASSERT(!proof.prove(rj, claim, A, B, ri, rk, T));
		makeMatrix(B, 3, 4, true);
		ri.resize(1);
		CYBOZU_TEST_ASSERT(!proof.prove(rj, claim, A, B, ri, rk, T));
		ri.resize(2);
		rk.resize(3);
		CYBOZU_TEST_ASSERT(!proof.prove(rj, claim, A, B, ri, rk, T));
	}
}

CYBOZU_TEST_AUTO(matmul)
{
	testMatMul<mcl::Fr>();
	testMatMul<mcl::Fp>();
}

template<class MA, class G, class F>
void testArgument(const char *name, const CommitmentKey<G>& ck, size_t a, size_t b, size_t c, bool timing = false)
{
	typedef DenseMatrix<F> Mat;
	typename MA::ProverKey pk;
	typename MA::VerifierKey vk;
	CYBOZU_TEST_ASSERT(MA::setup(pk, vk, ck));
	Mat A, B, C;
	makeMatrix(A, a, b, true);
	makeMatrix(B, b, c, true);
	CYBOZU_TEST_ASSERT(Mat::mul(C, A, B));
	G commA, commB, commC;
	CYBOZU_TEST_ASSERT(MA::commit(commA, ck, A));
	CYBOZU_TEST_ASSERT(MA::commit(commB, ck, B));
	CYBOZU_TEST_ASSERT(MA::commit(commC, ck, C));
	typename MA::Proof proof;
	double tm = now();
	CYBOZU_TEST_ASSERT(MA::prove(proof, ck, pk, commA, commB, commC, A, B, C));
	const double tProve = now() - tm;
	tm = now();
	CYBOZU_TEST_ASSERT(MA::verify(proof, vk, ck, commA, commB, commC, a, b, c));
	const double tVerify = now() - tm;
	std::vector<uint8_t> buf(proof.getSerializedByteSize());
	{
		local::Writer wr(buf.data(), buf.size());
		proof.save(wr);
		CYBOZU_TEST_ASSERT(wr.ok);
		typename MA::Proof p2;
		local::Reader rd(buf.data(), buf.size());
		p2.load(rd);
		CYBOZU_TEST_ASSERT(rd.ok);
		CYBOZU_TEST_EQUAL(rd.pos, buf.size());
		CYBOZU_TEST_ASSERT(MA::verify(p2, vk, ck, commA, commB, commC, a, b, c));
		// a truncated proof
		typename MA::Proof p3;
		local::Reader rd2(buf.data(), buf.size() - 1);
		p3.load(rd2);
		CYBOZU_TEST_ASSERT(!rd2.ok);
	}
	if (timing) {
		printf("%s : %zu x %zu x %zu : prove %.1f msec verify %.2f msec proof %zu bytes (%zu threads)\n", name, a, b, c, tProve, tVerify, buf.size(), getNumThreads());
		return;
	}
	// another commitment
	{
		G bad = commA;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, bad, commB, commC, a, b, c));
		bad = commB;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, bad, commC, a, b, c));
		bad = commC;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, commB, bad, a, b, c));
	}
	// other sizes
	{
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, commB, commC, a + 1, b, c));
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, commB, commC, a, b + 1, c));
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, commB, commC, a, b, c + 1));
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, commB, commC, 0, b, c));
	}
	// the claims are bound
	{
		typename MA::Proof bad = proof;
		bad.evalC += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, commA, commB, commC, a, b, c));
		bad = proof;
		bad.mm.evalA += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, commA, commB, commC, a, b, c));
		bad = proof;
		bad.mm.evalB += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, commA, commB, commC, a, b, c));
	}
	// a wrong product : the prover runs but the verifier rejects
	{
		Mat C2 = C;
		C2(a - 1, c / 2) += 1;
		G c2;
		CYBOZU_TEST_ASSERT(MA::commit(c2, ck, C2));
		typename MA::Proof p2;
		const bool proved = MA::prove(p2, ck, pk, commA, commB, c2, A, B, C2);
		CYBOZU_TEST_ASSERT(!proved || !MA::verify(p2, vk, ck, commA, commB, c2, a, b, c));
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, commA, commB, c2, a, b, c));
	}
	// wrong shapes or a too short key
	{
		typename MA::Proof p2;
		if (a != b) CYBOZU_TEST_ASSERT(!MA::prove(p2, ck, pk, commA, commB, commC, A, A, C));
		if (b != c) CYBOZU_TEST_ASSERT(!MA::prove(p2, ck, pk, commA, commB, commC, A, B, A));
		CommitmentKey<G> small = ck;
		small.gen.resize(1);
		CYBOZU_TEST_ASSERT(!MA::prove(p2, small, pk, commA, commB, commC, A, B, C));
	}
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("matmul", 256);
		typedef MatMulArgumentT<BnEngine> MA;
		testArgument<MA, mcl::G1, mcl::Fr>("IPA", ck, 3, 5, 7);
		testArgument<MA, mcl::G1, mcl::Fr>("IPA", ck, 10, 12, 1);
		testArgument<MA, mcl::G1, mcl::Fr>("IPA", ck, 16, 16, 16);
		testArgument<MA, mcl::G1, mcl::Fr>("IPA", ck, 2, 2, 1);
		testArgument<MA, mcl::G1, mcl::Fr>("IPA", ck, 1, 4, 2);
	}
#if MCL_USE_GRUMPKIN != 0
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("matmul", 64);
		typedef MatMulArgumentT<GrumpkinEngine> MA;
		testArgument<MA, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 3, 5, 7);
		testArgument<MA, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 8, 8, 1);
	}
#endif
}

template<class HK>
void testKZG(const char *name)
{
	const size_t size = 256;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "matmul"));
	typedef MatMulArgumentT<BnEngine, HK> MA;
	testArgument<MA, mcl::G1, mcl::Fr>(name, ck, 3, 5, 7);
	testArgument<MA, mcl::G1, mcl::Fr>(name, ck, 10, 12, 1);
	testArgument<MA, mcl::G1, mcl::Fr>(name, ck, 16, 16, 16);
	testArgument<MA, mcl::G1, mcl::Fr>(name, ck, 2, 2, 1);
}

CYBOZU_TEST_AUTO(argumentHyperKZG)
{
	testKZG<HyperKZGc2<BnEngine> >("HyperKZGc2");
	testKZG<HyperKZGc1<BnEngine> >("HyperKZGc1");
}

// MNOVA_BENCH=1 : a x b matrix times a vector, and a square product
CYBOZU_TEST_AUTO(bench)
{
	if (!getenv("MNOVA_BENCH")) return;
	const size_t size = size_t(1) << 20;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "matmul"));
	typedef MatMulArgumentT<BnEngine, HyperKZG<BnEngine> > MA;
	testArgument<MA, mcl::G1, mcl::Fr>("HyperKZG", ck, 1024, 1024, 1, true);
	testArgument<MA, mcl::G1, mcl::Fr>("HyperKZG", ck, 512, 512, 512, true);
}
