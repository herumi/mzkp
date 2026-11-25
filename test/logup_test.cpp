#include <mnova/spartan/logup.hpp>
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

// v~(r) for v padded by zeros (the reference)
template<class F>
F evalRef(const std::vector<F>& v, const std::vector<F>& r)
{
	std::vector<F> z(size_t(1) << r.size());
	for (size_t i = 0; i < z.size(); i++) {
		if (i < v.size()) {
			z[i] = v[i];
		} else {
			z[i].clear();
		}
	}
	return MultilinearPoly<F>(z).evaluate(r);
}

template<class F>
void testPrefixIndicator()
{
	for (size_t k = 0; k <= 5; k++) {
		std::vector<F> r(k);
		for (size_t i = 0; i < k; i++) setRand(r[i]);
		for (size_t n = 0; n <= (size_t(1) << k); n++) {
			std::vector<F> v(n, F(1));
			CYBOZU_TEST_EQUAL(local::prefixIndicatorEval(r.data(), k, n), evalRef(v, r));
		}
	}
}

CYBOZU_TEST_AUTO(prefixIndicator)
{
	testPrefixIndicator<mcl::Fr>();
	testPrefixIndicator<mcl::Fp>();
}

template<class F>
void testFracSum()
{
	for (size_t n = 0; n <= 7; n++) {
		const size_t N = size_t(1) << n;
		std::vector<F> p(N), q(N);
		F sum;
		sum.clear();
		for (size_t i = 0; i < N; i++) {
			setRand(p[i]);
			setRand(q[i]);
			sum += p[i] / q[i];
		}
		const std::vector<F> p0 = p, q0 = q;
		FracSumProof<F> proof;
		std::vector<F> r;
		F eP, eQ;
		{
			Transcript<F> T("frac");
			CYBOZU_TEST_ASSERT(proof.prove(r, eP, eQ, p, q, T));
		}
		CYBOZU_TEST_EQUAL(r.size(), n);
		CYBOZU_TEST_ASSERT(!proof.Q.isZero());
		CYBOZU_TEST_EQUAL(proof.P / proof.Q, sum);
		CYBOZU_TEST_EQUAL(eP, evalRef(p0, r));
		CYBOZU_TEST_EQUAL(eQ, evalRef(q0, r));
		CYBOZU_TEST_EQUAL(proof.sc.size(), n > 0 ? n - 1 : 0);
		for (size_t k = 1; k < n; k++) CYBOZU_TEST_EQUAL(proof.sc[k - 1].numRounds(), k);
		std::vector<F> r2;
		F eP2, eQ2;
		{
			Transcript<F> T("frac");
			CYBOZU_TEST_ASSERT(proof.verify(r2, eP2, eQ2, n, T));
		}
		CYBOZU_TEST_ASSERT(r2 == r);
		CYBOZU_TEST_EQUAL(eP2, eP);
		CYBOZU_TEST_EQUAL(eQ2, eQ);
		// serialization
		{
			local::Writer w0(0, 0);
			proof.save(w0);
			std::vector<uint8_t> buf(w0.pos);
			local::Writer w(buf.data(), buf.size());
			proof.save(w);
			CYBOZU_TEST_ASSERT(w.ok);
			FracSumProof<F> t;
			local::Reader rd(buf.data(), buf.size());
			t.load(rd);
			CYBOZU_TEST_ASSERT(rd.ok);
			CYBOZU_TEST_EQUAL(rd.pos, buf.size());
			Transcript<F> T("frac");
			CYBOZU_TEST_ASSERT(t.verify(r2, eP2, eQ2, n, T));
			CYBOZU_TEST_EQUAL(eP2, eP);
		}
		// a wrong number of variables
		{
			Transcript<F> T("frac");
			CYBOZU_TEST_ASSERT(!proof.verify(r2, eP2, eQ2, n + 1, T));
		}
		// another transcript : the claims do not match the leaves (or the sum-check fails)
		// (the proof of n = 1 is the two leaves themselves, which is valid for any transcript)
		if (n > 1) {
			Transcript<F> T("other");
			const bool ok = proof.verify(r2, eP2, eQ2, n, T);
			CYBOZU_TEST_ASSERT(!ok || eP2 != evalRef(p0, r2) || eQ2 != evalRef(q0, r2));
		}
		// tampering : verify fails or the claims do not match the leaves
		const size_t numTamper = 2 + 4 * n + (n > 1 ? 2 : 0);
		for (size_t i = 0; i < numTamper; i++) {
			FracSumProof<F> bad = proof;
			if (i == 0) {
				bad.P += 1;
			} else if (i == 1) {
				bad.Q += 1;
			} else if (i < 2 + 4 * n) {
				bad.evals[i - 2] += 1;
			} else {
				// a round polynomial of the first / last sum-check
				SumcheckProof<F>& s = i == 2 + 4 * n ? bad.sc[0] : bad.sc[n - 2];
				s.polys[s.polys.size() - 1][0] += 1;
			}
			Transcript<F> T("frac");
			const bool ok = bad.verify(r2, eP2, eQ2, n, T);
			CYBOZU_TEST_ASSERT(!ok || eP2 != evalRef(p0, r2) || eQ2 != evalRef(q0, r2));
		}
	}
	// wrong sizes
	{
		FracSumProof<F> proof;
		std::vector<F> r, p(3, F(1)), q(3, F(1));
		F eP, eQ;
		Transcript<F> T("frac");
		CYBOZU_TEST_ASSERT(!proof.prove(r, eP, eQ, p, q, T));
		p.resize(4);
		CYBOZU_TEST_ASSERT(!proof.prove(r, eP, eQ, p, q, T));
		p.clear();
		q.clear();
		CYBOZU_TEST_ASSERT(!proof.prove(r, eP, eQ, p, q, T));
	}
}

CYBOZU_TEST_AUTO(fracSum)
{
	testFracSum<mcl::Fr>();
	testFracSum<mcl::Fp>();
}

/*
	the table of numCols columns and N rows : (j, j^2, j^3, ...)
	the witness : n random rows of the table
*/
template<class F>
void makeTable(std::vector<std::vector<F> >& t, size_t numCols, size_t N)
{
	t.assign(numCols, std::vector<F>(N));
	for (size_t j = 0; j < N; j++) {
		F x = F(int64_t(j));
		F y = x;
		for (size_t c = 0; c < numCols; c++) {
			t[c][j] = y;
			y *= x;
		}
	}
}

template<class F>
void makeWitness(std::vector<std::vector<F> >& w, std::vector<uint32_t>& idx, const std::vector<std::vector<F> >& t, size_t n)
{
	const size_t N = t[0].size();
	w.assign(t.size(), std::vector<F>(n));
	idx.resize(n);
	for (size_t i = 0; i < n; i++) {
		idx[i] = uint32_t(g_rg.get32() % N);
		for (size_t c = 0; c < t.size(); c++) w[c][i] = t[c][idx[i]];
	}
}

template<class F>
void testLogUp()
{
	typedef LogUpProof<F> L;
	typedef typename L::Cols Cols;
	const struct {
		size_t numCols, n, N;
	} tbl[] = {
		{ 1, 1, 1 }, { 1, 1, 2 }, { 1, 2, 1 }, { 1, 5, 16 }, { 1, 37, 10 }, { 1, 64, 16 }, { 1, 100, 256 }, { 1, 300, 7 },
		{ 2, 37, 10 }, { 2, 128, 32 }, { 3, 50, 9 },
	};
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		const size_t numCols = tbl[ti].numCols;
		const size_t n = tbl[ti].n;
		const size_t N = tbl[ti].N;
		Cols t, w;
		std::vector<uint32_t> idx;
		makeTable(t, numCols, N);
		makeWitness(w, idx, t, n);
		std::vector<F> m;
		CYBOZU_TEST_ASSERT(L::computeMultiplicities(m, w, t));
		CYBOZU_TEST_EQUAL(m.size(), N);
		{
			std::vector<uint32_t> cnt(N);
			for (size_t i = 0; i < n; i++) cnt[idx[i]]++;
			for (size_t j = 0; j < N; j++) CYBOZU_TEST_EQUAL(m[j], F(int64_t(cnt[j])));
		}
		L proof;
		std::vector<F> rw, rt;
		{
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(proof.prove(rw, rt, w, t, m, T));
		}
		CYBOZU_TEST_EQUAL(rw.size(), log2ceil(n));
		CYBOZU_TEST_EQUAL(rt.size(), log2ceil(N));
		CYBOZU_TEST_EQUAL(proof.evalW.size(), numCols);
		for (size_t c = 0; c < numCols; c++) CYBOZU_TEST_EQUAL(proof.evalW[c], evalRef(w[c], rw));
		CYBOZU_TEST_EQUAL(proof.evalM, evalRef(m, rt));
		std::vector<F> rw2, rt2;
		{
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(proof.verify(rw2, rt2, n, t, T));
		}
		CYBOZU_TEST_ASSERT(rw2 == rw && rt2 == rt);
		// serialization
		{
			local::Writer w0(0, 0);
			proof.save(w0);
			std::vector<uint8_t> buf(w0.pos);
			local::Writer wr(buf.data(), buf.size());
			proof.save(wr);
			L p2;
			local::Reader rd(buf.data(), buf.size());
			p2.load(rd);
			CYBOZU_TEST_ASSERT(rd.ok);
			CYBOZU_TEST_EQUAL(rd.pos, buf.size());
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(p2.verify(rw2, rt2, n, t, T));
		}
		// a wrong number of rows or another table
		if (local::nextPow2(n + 1) == local::nextPow2(n)) {
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(!proof.verify(rw2, rt2, n + 1, t, T));
		}
		{
			Cols t2 = t;
			t2[0][N - 1] += 1;
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(!proof.verify(rw2, rt2, n, t2, T));
		}
		// the claims are bound
		{
			L bad = proof;
			bad.evalW[numCols - 1] += 1;
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(!bad.verify(rw2, rt2, n, t, T));
			bad = proof;
			bad.evalM += 1;
			Transcript<F> T2("logup");
			CYBOZU_TEST_ASSERT(!bad.verify(rw2, rt2, n, t, T2));
		}
		// a row which is not in the table
		{
			Cols w2 = w;
			w2[numCols - 1][n / 2] = F(int64_t(N)) * F(int64_t(N)) * F(int64_t(N)) * F(int64_t(N)) + F(12345);
			std::vector<F> m2;
			CYBOZU_TEST_ASSERT(!L::computeMultiplicities(m2, w2, t));
			// a cheating prover with the multiplicities of the honest witness, and with modified ones
			for (int k = 0; k < 2; k++) {
				m2 = m;
				if (k == 1) m2[0] += 1;
				L p2;
				std::vector<F> a, b;
				Transcript<F> T("logup");
				CYBOZU_TEST_ASSERT(p2.prove(a, b, w2, t, m2, T));
				Transcript<F> T2("logup");
				CYBOZU_TEST_ASSERT(!p2.verify(a, b, n, t, T2));
			}
		}
		// wrong multiplicities for the honest witness
		{
			std::vector<F> m2 = m;
			m2[N - 1] += 1;
			L p2;
			std::vector<F> a, b;
			Transcript<F> T("logup");
			CYBOZU_TEST_ASSERT(p2.prove(a, b, w, t, m2, T));
			Transcript<F> T2("logup");
			CYBOZU_TEST_ASSERT(!p2.verify(a, b, n, t, T2));
		}
	}
	// a table with the same rows : the first one takes the multiplicity
	{
		Cols t(1), w(1);
		t[0] = { F(3), F(5), F(3), F(7) };
		w[0] = { F(3), F(3), F(7), F(3), F(5) };
		std::vector<F> m;
		CYBOZU_TEST_ASSERT(L::computeMultiplicities(m, w, t));
		CYBOZU_TEST_EQUAL(m[0], F(3));
		CYBOZU_TEST_EQUAL(m[1], F(1));
		CYBOZU_TEST_EQUAL(m[2], F(0));
		CYBOZU_TEST_EQUAL(m[3], F(1));
		L proof;
		std::vector<F> a, b;
		Transcript<F> T("logup");
		CYBOZU_TEST_ASSERT(proof.prove(a, b, w, t, m, T));
		Transcript<F> T2("logup");
		CYBOZU_TEST_ASSERT(proof.verify(a, b, 5, t, T2));
	}
	// wrong shapes
	{
		Cols t(1), w(2);
		t[0] = { F(1), F(2) };
		w[0] = { F(1) };
		w[1] = { F(1) };
		std::vector<F> m;
		CYBOZU_TEST_ASSERT(!L::computeMultiplicities(m, w, t));
		w.resize(1);
		w[0].clear();
		CYBOZU_TEST_ASSERT(!L::computeMultiplicities(m, w, t));
		L proof;
		std::vector<F> a, b;
		Transcript<F> T("logup");
		CYBOZU_TEST_ASSERT(!proof.prove(a, b, w, t, m, T));
	}
}

CYBOZU_TEST_AUTO(logup)
{
	testLogUp<mcl::Fr>();
	testLogUp<mcl::Fp>();
}

template<class LA, class G, class F>
void testArgument(const char *name, const CommitmentKey<G>& ck, size_t numCols, size_t n, size_t N, bool timing = false)
{
	typedef typename LA::Cols Cols;
	typename LA::ProverKey pk;
	typename LA::VerifierKey vk;
	CYBOZU_TEST_ASSERT(LA::setup(pk, vk, ck));
	Cols t, w;
	std::vector<uint32_t> idx;
	makeTable(t, numCols, N);
	makeWitness(w, idx, t, n);
	std::vector<G> commW(numCols);
	for (size_t c = 0; c < numCols; c++) CYBOZU_TEST_ASSERT(LA::commit(commW[c], ck, w[c]));
	typename LA::Proof proof;
	double tm = now();
	CYBOZU_TEST_ASSERT(LA::prove(proof, ck, pk, commW, w, t));
	const double tProve = now() - tm;
	tm = now();
	CYBOZU_TEST_ASSERT(LA::verify(proof, vk, ck, commW, n, t));
	const double tVerify = now() - tm;
	std::vector<uint8_t> buf(proof.getSerializedByteSize());
	{
		local::Writer wr(buf.data(), buf.size());
		proof.save(wr);
		CYBOZU_TEST_ASSERT(wr.ok);
		typename LA::Proof p2;
		local::Reader rd(buf.data(), buf.size());
		p2.load(rd);
		CYBOZU_TEST_ASSERT(rd.ok);
		CYBOZU_TEST_EQUAL(rd.pos, buf.size());
		CYBOZU_TEST_ASSERT(LA::verify(p2, vk, ck, commW, n, t));
		// a truncated proof
		typename LA::Proof p3;
		local::Reader rd2(buf.data(), buf.size() - 1);
		p3.load(rd2);
		CYBOZU_TEST_ASSERT(!rd2.ok);
	}
	if (timing) {
		printf("%s : cols %zu n %zu N %zu : prove %.1f msec verify %.2f msec proof %zu bytes (%zu threads)\n", name, numCols, n, N, tProve, tVerify, buf.size(), getNumThreads());
		return;
	}
	// another commitment of a column
	{
		std::vector<G> bad = commW;
		bad[numCols - 1] += ck.gen[0];
		CYBOZU_TEST_ASSERT(!LA::verify(proof, vk, ck, bad, n, t));
	}
	// another table, another number of rows
	{
		Cols t2 = t;
		t2[0][0] += 1;
		CYBOZU_TEST_ASSERT(!LA::verify(proof, vk, ck, commW, n, t2));
		CYBOZU_TEST_ASSERT(!LA::verify(proof, vk, ck, commW, n - 1, t));
	}
	// the commitment of the multiplicities and the claims are bound
	{
		typename LA::Proof bad = proof;
		bad.commM += ck.gen[0];
		CYBOZU_TEST_ASSERT(!LA::verify(bad, vk, ck, commW, n, t));
		bad = proof;
		bad.logup.evalM += 1;
		CYBOZU_TEST_ASSERT(!LA::verify(bad, vk, ck, commW, n, t));
		bad = proof;
		bad.logup.evalW[0] += 1;
		CYBOZU_TEST_ASSERT(!LA::verify(bad, vk, ck, commW, n, t));
		bad = proof;
		bad.logup.fw.P += 1;
		CYBOZU_TEST_ASSERT(!LA::verify(bad, vk, ck, commW, n, t));
		bad = proof;
		bad.logup.ft.evals[0] += 1;
		CYBOZU_TEST_ASSERT(!LA::verify(bad, vk, ck, commW, n, t));
	}
	// a row out of the table : the honest prover refuses
	{
		Cols w2 = w;
		w2[0][n - 1] = F(int64_t(N + 100));
		std::vector<G> c2 = commW;
		CYBOZU_TEST_ASSERT(LA::commit(c2[0], ck, w2[0]));
		typename LA::Proof p2;
		CYBOZU_TEST_ASSERT(!LA::prove(p2, ck, pk, c2, w2, t));
		// the proof of the honest witness is not accepted for the commitment of w2
		CYBOZU_TEST_ASSERT(!LA::verify(proof, vk, ck, c2, n, t));
	}
	// too small sizes or a too short key
	{
		typename LA::Proof p2;
		Cols w1(numCols, std::vector<F>(1));
		for (size_t c = 0; c < numCols; c++) w1[c][0] = t[c][0];
		CYBOZU_TEST_ASSERT(!LA::prove(p2, ck, pk, commW, w1, t));
		CommitmentKey<G> small = ck;
		small.gen.resize(1);
		CYBOZU_TEST_ASSERT(!LA::prove(p2, small, pk, commW, w, t));
	}
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("logup", 256);
		typedef LookupArgumentT<BnEngine> LA;
		testArgument<LA, mcl::G1, mcl::Fr>("IPA", ck, 1, 37, 16);
		testArgument<LA, mcl::G1, mcl::Fr>("IPA", ck, 1, 200, 10);
		testArgument<LA, mcl::G1, mcl::Fr>("IPA", ck, 2, 64, 256);
		testArgument<LA, mcl::G1, mcl::Fr>("IPA", ck, 1, 2, 2);
	}
#if MCL_USE_GRUMPKIN != 0
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("logup", 64);
		typedef LookupArgumentT<GrumpkinEngine> LA;
		testArgument<LA, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 1, 37, 16);
		testArgument<LA, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 2, 50, 9);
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
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "logup"));
	typedef LookupArgumentT<BnEngine, HK> LA;
	testArgument<LA, mcl::G1, mcl::Fr>(name, ck, 1, 37, 16);
	testArgument<LA, mcl::G1, mcl::Fr>(name, ck, 1, 200, 10);
	testArgument<LA, mcl::G1, mcl::Fr>(name, ck, 2, 64, 256);
	testArgument<LA, mcl::G1, mcl::Fr>(name, ck, 3, 4, 4);
}

CYBOZU_TEST_AUTO(argumentKZG)
{
	testKZG<HyperKZGc2<BnEngine> >("HyperKZGc2");
	testKZG<HyperKZGc1<BnEngine> >("HyperKZGc1");
}

// a range check of 2^16 values of 12 bits
CYBOZU_TEST_AUTO(timing)
{
	const size_t n = size_t(1) << 16;
	const size_t N = size_t(1) << 12;
	KZGSRS srs;
	srs.setupInsecure(n);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, n, "logup"));
	testArgument<LookupArgumentT<BnEngine, HyperKZG<BnEngine> >, mcl::G1, mcl::Fr>("HyperKZG", ck, 1, n, N, true);
}
