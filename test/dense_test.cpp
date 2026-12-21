#include <mzkp/mzkp.hpp>
#include <mzkp/spartan/dense.hpp>
#include <mzkp/spartan/hyperkzg.hpp>
#include <mzkp/kzg.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <chrono>
#include <stdio.h>
#include <stdlib.h>

using namespace mzkp;

cybozu::XorShift g_rg;

static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initCurve());
}

// a value in [-2^(n-1), 2^(n-1)) (0 if n = 0)
static int64_t randSigned(uint32_t n)
{
	if (n == 0) return 0;
	const int64_t half = int64_t(1) << (n - 1);
	return int64_t(g_rg.get64() & (uint64_t(2 * half) - 1)) - half;
}

/*
	random W, bias and x such that q is in the range :
	|W x| < numIn 2^(wb + xb - 2) <= 2^(shift + bits - 3) and |bias| <= 2^(shift + bits - 3)
*/
template<class F>
void makeInput(std::vector<int64_t>& W, std::vector<int64_t>& bias, std::vector<int64_t>& x, const DenseLayer<F>& L)
{
	const uint32_t total = L.shift + L.bits;
	const uint32_t lg = uint32_t(log2ceil(L.numIn));
	const uint32_t budget = total > lg + 1 ? total - lg - 1 : 0; // wb + xb
	const uint32_t wb = (std::min<uint32_t>)(12, budget / 2);
	const uint32_t xb = (std::min<uint32_t>)(12, budget - wb);
	W.resize(L.numOut * L.numIn);
	bias.resize(L.numOut);
	x.resize(L.numIn);
	for (size_t i = 0; i < W.size(); i++) W[i] = randSigned(wb);
	for (size_t i = 0; i < x.size(); i++) x[i] = randSigned(xb);
	for (size_t i = 0; i < bias.size(); i++) bias[i] = randSigned(total > 2 ? total - 2 : 0);
}

CYBOZU_TEST_AUTO(layer)
{
	typedef mcl::Fr F;
	typedef DenseLayer<F> Layer;
	const struct {
		size_t numOut, numIn;
		uint32_t shift, bits;
		bool relu;
		size_t numLimbs, numBlocks, tableSize;
	} tbl[] = {
		{ 2, 2, 0, 4, true, 0, 1, 16 },
		{ 3, 5, 3, 4, true, 1, 2, 16 + 8 },
		{ 3, 5, 4, 4, false, 1, 2, 16 + 16 },
		{ 8, 4, 6, 4, true, 2, 4, 16 + 16 + 4 },
		{ 5, 9, 8, 4, false, 2, 4, 16 + 16 },
		{ 5, 9, 17, 4, true, 5, 8, 16 + 16 + 2 },
		{ 10, 30, 22, 12, true, 2, 4, 4096 + 4096 + 1024 },
	};
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		Layer L;
		CYBOZU_TEST_ASSERT(L.init(tbl[ti].numOut, tbl[ti].numIn, tbl[ti].shift, tbl[ti].relu, tbl[ti].bits));
		CYBOZU_TEST_EQUAL(L.numLimbs(), tbl[ti].numLimbs);
		CYBOZU_TEST_EQUAL(L.numBlocks(), tbl[ti].numBlocks);
		CYBOZU_TEST_EQUAL(L.table.size(), size_t(3));
		CYBOZU_TEST_EQUAL(L.table[0].size(), tbl[ti].tableSize);
		std::vector<int64_t> W, bias, x, out, q;
		std::vector<std::vector<int64_t> > lo;
		makeInput(W, bias, x, L);
		CYBOZU_TEST_ASSERT(L.eval(out, q, lo, W, bias, x));
		const int64_t half = int64_t(1) << (L.bits - 1);
		bool neg = false, pos = false;
		for (size_t i = 0; i < L.numOut; i++) {
			int64_t z = bias[i];
			for (size_t j = 0; j < L.numIn; j++) z += W[i * L.numIn + j] * x[j];
			int64_t r = 0;
			for (size_t k = L.numLimbs(); k > 0; k--) {
				CYBOZU_TEST_ASSERT(lo[k - 1][i] >= 0 && lo[k - 1][i] < (int64_t(1) << L.limbBits[k - 1]));
				r = (r << L.limbBits[k - 1]) + lo[k - 1][i];
			}
			CYBOZU_TEST_ASSERT(q[i] >= -half && q[i] < half);
			CYBOZU_TEST_EQUAL(z, q[i] * (int64_t(1) << L.shift) + r);
			CYBOZU_TEST_EQUAL(out[i], (L.relu && q[i] < 0) ? 0 : q[i]);
			if (q[i] < 0) neg = true;
			if (q[i] > 0) pos = true;
		}
		if (L.numOut >= 5) CYBOZU_TEST_ASSERT(neg && pos);
		// q out of the range
		bias[0] = (int64_t(1) << (L.shift + L.bits)) + 5;
		CYBOZU_TEST_ASSERT(!L.eval(out, q, lo, W, bias, x));
		bias.pop_back();
		CYBOZU_TEST_ASSERT(!L.eval(out, q, lo, W, bias, x));
	}
	Layer L;
	CYBOZU_TEST_ASSERT(!L.init(1, 4, 3, true));
	CYBOZU_TEST_ASSERT(!L.init(4, 1, 3, true));
	CYBOZU_TEST_ASSERT(!L.init(4, 4, 3, true, 0));
	CYBOZU_TEST_ASSERT(!L.init(4, 4, 3, true, 21));
	CYBOZU_TEST_ASSERT(!L.init(4, 4, 51, true, 12));
	CYBOZU_TEST_ASSERT(!L.isValid());
	// shift + bits does not wrap around
	CYBOZU_TEST_ASSERT(!L.init(4, 4, 0xfffffff0, true, 20));
	// isValid has the same ranges as init and limbBits is that of init
	CYBOZU_TEST_ASSERT(L.init(4, 4, 17, true, 4));
	CYBOZU_TEST_ASSERT(L.isValid());
	{
		Layer bad = L;
		bad.shift = 0xffffffff;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.shift = 16;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.bits = 21;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.limbBits.back() = 2;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.limbBits.pop_back();
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.limbBits.push_back(0);
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.numOut = size_t(-1);
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = L;
		bad.numIn = size_t(1) << 32;
		CYBOZU_TEST_ASSERT(!bad.isValid());
	}
}

template<class DA, class G, class F>
void testArgument(const char *name, const CommitmentKey<G>& ck, size_t numOut, size_t numIn, uint32_t shift, bool relu, uint32_t bits, bool timing = false)
{
	typedef DenseLayer<F> Layer;
	typedef DenseLayerWitness<F> Witness;
	typedef typename DA::Proof Proof;
	typename DA::ProverKey pk;
	typename DA::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DA::setup(pk, vk, ck));
	Layer L;
	CYBOZU_TEST_ASSERT(L.init(numOut, numIn, shift, relu, bits));
	CYBOZU_TEST_ASSERT(DA::keySize(L) <= ck.size());
	std::vector<int64_t> W, bias, x;
	makeInput(W, bias, x, L);
	Witness w;
	CYBOZU_TEST_ASSERT(w.set(L, W, bias, x));
	G commW, commBias, commX, commOut;
	CYBOZU_TEST_ASSERT(DA::commit(commW, ck, w.W));
	CYBOZU_TEST_ASSERT(DA::commit(commBias, ck, w.bias));
	CYBOZU_TEST_ASSERT(DA::commit(commX, ck, w.x));
	CYBOZU_TEST_ASSERT(DA::commit(commOut, ck, w.out));
	Proof proof;
	double tm = now();
	CYBOZU_TEST_ASSERT(DA::prove(proof, ck, pk, L, commW, commBias, commX, commOut, w));
	const double tProve = now() - tm;
	tm = now();
	CYBOZU_TEST_ASSERT(DA::verify(proof, vk, ck, L, commW, commBias, commX, commOut));
	const double tVerify = now() - tm;
	std::vector<uint8_t> buf(proof.getSerializedByteSize());
	{
		local::Writer wr(buf.data(), buf.size());
		proof.save(wr);
		CYBOZU_TEST_ASSERT(wr.ok);
		Proof p2;
		local::Reader rd(buf.data(), buf.size());
		p2.load(rd);
		CYBOZU_TEST_ASSERT(rd.ok);
		CYBOZU_TEST_EQUAL(rd.pos, buf.size());
		CYBOZU_TEST_ASSERT(DA::verify(p2, vk, ck, L, commW, commBias, commX, commOut));
		Proof p3;
		local::Reader rd2(buf.data(), buf.size() - 1);
		p3.load(rd2);
		CYBOZU_TEST_ASSERT(!rd2.ok);
	}
	if (timing) {
		printf("%s : %zu x %zu shift %u bits %u : prove %.1f msec verify %.2f msec proof %zu bytes (%zu threads)\n", name, numOut, numIn, shift, bits, tProve, tVerify, buf.size(), getNumThreads());
		return;
	}
	// another commitment
	{
		G bad = commW;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L, bad, commBias, commX, commOut));
		bad = commBias;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L, commW, bad, commX, commOut));
		bad = commX;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L, commW, commBias, bad, commOut));
		bad = commOut;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L, commW, commBias, commX, bad));
		// swap x and out (the same statement if the two vectors are equal, e.g. both are zero for a small layer)
		CYBOZU_TEST_ASSERT(commOut == commX || !DA::verify(proof, vk, ck, L, commW, commBias, commOut, commX));
	}
	// another layer
	{
		Layer L2;
		CYBOZU_TEST_ASSERT(L2.init(numOut, numIn, shift, !relu, bits));
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L2, commW, commBias, commX, commOut));
		if (shift + bits < 62) {
			CYBOZU_TEST_ASSERT(L2.init(numOut, numIn, shift + 1, relu, bits));
			CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L2, commW, commBias, commX, commOut));
		}
		CYBOZU_TEST_ASSERT(L2.init(numOut + 1, numIn, shift, relu, bits));
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L2, commW, commBias, commX, commOut));
		CYBOZU_TEST_ASSERT(L2.init(numOut, numIn + 1, shift, relu, bits));
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L2, commW, commBias, commX, commOut));
	}
	// the parts of the proof are bound
	{
		Proof bad = proof;
		bad.commQ += ck.gen[0];
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.commM += ck.gen[0];
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.ip.evalQ += 1;
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.ip.evalOut += 1;
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.ip.evalBias += 1;
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.ip.mm.evalA += 1;
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.ip.mm.evalB += 1;
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		bad = proof;
		bad.ip.logup.evalM += 1;
		CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		for (size_t c = 0; c < 3; c++) {
			bad = proof;
			bad.ip.logup.evalW[c] += 1;
			CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		}
		if (L.numLimbs() > 0) {
			bad = proof;
			bad.commLo[0] += ck.gen[0];
			CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
			bad = proof;
			bad.ip.evalLo[L.numLimbs() - 1] += 1;
			CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
			bad = proof;
			bad.commLo.pop_back();
			CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
			bad = proof;
			bad.ip.evalLo.push_back(F(0));
			CYBOZU_TEST_ASSERT(!DA::verify(bad, vk, ck, L, commW, commBias, commX, commOut));
		}
	}
	// a wrong output which is not act(q) : the honest prover refuses
	{
		Witness w2 = w;
		w2.out[numOut - 1] += 1;
		G c2;
		CYBOZU_TEST_ASSERT(DA::commit(c2, ck, w2.out));
		Proof p2;
		CYBOZU_TEST_ASSERT(!DA::prove(p2, ck, pk, L, commW, commBias, commX, c2, w2));
		CYBOZU_TEST_ASSERT(!DA::verify(proof, vk, ck, L, commW, commBias, commX, c2));
	}
	// a limb out of the range
	if (L.numLimbs() > 0) {
		Witness w2 = w;
		const size_t k = L.numLimbs() - 1;
		w2.lo[k][0] += F(int64_t(1) << L.limbBits[k]);
		Proof p2;
		CYBOZU_TEST_ASSERT(!DA::prove(p2, ck, pk, L, commW, commBias, commX, commOut, w2));
	}
	// another row of the table (q', act(q')) : the lookup passes, but z = W x + bias does not hold
	{
		const int64_t half = int64_t(1) << (bits - 1);
		Witness w2 = w;
		const int64_t q0 = w.outInt[0] > 0 ? w.outInt[0] : 0;
		const int64_t q1 = q0 + 1 < half ? q0 + 1 : q0 - 1;
		w2.q[0] = F(q1);
		w2.out[0] = F(relu ? (std::max<int64_t>)(q1, 0) : q1);
		G c2;
		CYBOZU_TEST_ASSERT(DA::commit(c2, ck, w2.out));
		Proof p2;
		CYBOZU_TEST_ASSERT(w2.q[0] != w.q[0]);
		CYBOZU_TEST_ASSERT(DA::prove(p2, ck, pk, L, commW, commBias, commX, c2, w2));
		CYBOZU_TEST_ASSERT(!DA::verify(p2, vk, ck, L, commW, commBias, commX, c2));
	}
	// another input or other weights
	{
		Witness w2 = w;
		w2.x[numIn - 1] += 1;
		G c2;
		CYBOZU_TEST_ASSERT(DA::commit(c2, ck, w2.x));
		Proof p2;
		CYBOZU_TEST_ASSERT(DA::prove(p2, ck, pk, L, commW, commBias, c2, commOut, w2));
		// W x changes iff the last column of W is not zero
		bool changed = false;
		for (size_t i = 0; i < numOut; i++) changed = changed || W[i * numIn + numIn - 1] != 0;
		CYBOZU_TEST_EQUAL(DA::verify(p2, vk, ck, L, commW, commBias, c2, commOut), !changed);
		w2 = w;
		w2.W(numOut - 1, 0) += 1;
		CYBOZU_TEST_ASSERT(DA::commit(c2, ck, w2.W));
		CYBOZU_TEST_ASSERT(DA::prove(p2, ck, pk, L, c2, commBias, commX, commOut, w2));
		CYBOZU_TEST_EQUAL(DA::verify(p2, vk, ck, L, c2, commBias, commX, commOut), x[0] == 0);
		w2 = w;
		w2.bias[0] += 1;
		CYBOZU_TEST_ASSERT(DA::commit(c2, ck, w2.bias));
		CYBOZU_TEST_ASSERT(DA::prove(p2, ck, pk, L, commW, c2, commX, commOut, w2));
		CYBOZU_TEST_ASSERT(!DA::verify(p2, vk, ck, L, commW, c2, commX, commOut));
	}
	// wrong sizes or a too short key
	{
		Proof p2;
		Witness w2 = w;
		w2.q.pop_back();
		CYBOZU_TEST_ASSERT(!DA::prove(p2, ck, pk, L, commW, commBias, commX, commOut, w2));
		w2 = w;
		w2.x.push_back(F(0));
		CYBOZU_TEST_ASSERT(!DA::prove(p2, ck, pk, L, commW, commBias, commX, commOut, w2));
		CommitmentKey<G> small = ck;
		small.gen.resize(DA::keySize(L) - 1);
		CYBOZU_TEST_ASSERT(!DA::prove(p2, small, pk, L, commW, commBias, commX, commOut, w));
	}
}

template<class DA, class G, class F>
void testAll(const char *name, const CommitmentKey<G>& ck)
{
	testArgument<DA, G, F>(name, ck, 2, 2, 0, true, 4);
	testArgument<DA, G, F>(name, ck, 3, 5, 3, true, 4);
	testArgument<DA, G, F>(name, ck, 3, 5, 4, false, 4);
	testArgument<DA, G, F>(name, ck, 8, 4, 6, true, 4);
	testArgument<DA, G, F>(name, ck, 5, 9, 8, false, 4);
	testArgument<DA, G, F>(name, ck, 5, 9, 17, true, 4);
	testArgument<DA, G, F>(name, ck, 16, 16, 9, true, 6);
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("dense", 256);
		testAll<DenseLayerArgumentT<BnEngine>, mcl::G1, mcl::Fr>("IPA", ck);
	}
#if MCL_USE_GRUMPKIN != 0
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("dense", 256);
		typedef DenseLayerArgumentT<GrumpkinEngine> DA;
		testArgument<DA, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 3, 5, 3, true, 4);
		testArgument<DA, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 5, 9, 17, false, 4);
	}
#endif
}

template<class HK>
void testKZG(const char *name, size_t size)
{
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "dense"));
	testAll<DenseLayerArgumentT<BnEngine, HK>, mcl::G1, mcl::Fr>(name, ck);
}

CYBOZU_TEST_AUTO(argumentHyperKZG)
{
	testKZG<HyperKZGc2<BnEngine> >("HyperKZGc2", 256);
	testKZG<HyperKZGc1<BnEngine> >("HyperKZGc1", 256);
}

// 12 bits with two limbs
CYBOZU_TEST_AUTO(bits12)
{
	const size_t size = size_t(1) << 14;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "dense"));
	typedef DenseLayerArgumentT<BnEngine, HyperKZG<BnEngine> > DA;
	testArgument<DA, mcl::G1, mcl::Fr>("HyperKZG", ck, 10, 30, 22, true, 12, true);
	testArgument<DA, mcl::G1, mcl::Fr>("HyperKZG", ck, 64, 256, 20, true, 12, true);
	testArgument<DA, mcl::G1, mcl::Fr>("HyperKZG", ck, 10, 30, 22, false, 12);
}
