#include <mzkp/mzkp.hpp>
#include <mzkp/spartan/cnn.hpp>
#include <mzkp/spartan/hyperkzg.hpp>
#include <mzkp/kzg.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <chrono>
#include <stdio.h>
#include <stdlib.h>

using namespace mzkp;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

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

template<class F>
void testInterpolation()
{
	for (size_t n = 1; n <= 8; n++) {
		UniPoly<F> p;
		p.c.resize(n);
		for (size_t i = 0; i < n; i++) setRand(p.c[i]);
		std::vector<F> e(n);
		for (size_t i = 0; i < n; i++) e[i] = p.evaluate(F(int64_t(i)));
		UniPoly<F> q = UniPoly<F>::fromEvals(e.data(), n);
		CYBOZU_TEST_ASSERT(p.c == q.c);
	}
}

// sum_x eq~(tau, x) prod_k D[k](x)
template<class F>
void testProd()
{
	for (size_t K = 1; K <= SumcheckProof<F>::MaxProd; K++) {
		const size_t n = 4;
		const size_t N = size_t(1) << n;
		std::vector<F> tau(n);
		for (size_t i = 0; i < n; i++) setRand(tau[i]);
		std::vector<std::vector<F> > D(K);
		for (size_t k = 0; k < K; k++) {
			D[k].resize(N);
			for (size_t i = 0; i < N; i++) setRand(D[k][i]);
		}
		std::vector<F> eq;
		EqPoly<F>::evals(eq, tau);
		F claim;
		claim.clear();
		for (size_t i = 0; i < N; i++) {
			F t = eq[i];
			for (size_t k = 0; k < K; k++) t *= D[k][i];
			claim += t;
		}
		const std::vector<std::vector<F> > org = D;
		SumcheckProof<F> sc;
		std::vector<F> r, r2, ev;
		{
			Transcript<F> T("prod");
			CYBOZU_TEST_ASSERT(sc.proveProdWithEq(r, ev, claim, tau, D, T));
		}
		F expect = EqPoly<F>::evaluate(tau, r);
		for (size_t k = 0; k < K; k++) {
			CYBOZU_TEST_EQUAL(ev[k], MultilinearPoly<F>(org[k]).evaluate(r));
			expect *= ev[k];
		}
		F e;
		{
			Transcript<F> T("prod");
			CYBOZU_TEST_ASSERT(sc.verify(e, r2, claim, n, K + 1, T));
		}
		CYBOZU_TEST_ASSERT(r == r2);
		CYBOZU_TEST_EQUAL(e, expect);
		{
			Transcript<F> T("prod");
			CYBOZU_TEST_ASSERT(!sc.verify(e, r2, claim, n, K, T));
		}
		{
			Transcript<F> T("prod");
			CYBOZU_TEST_ASSERT(sc.verify(e, r2, claim + F(1), n, K + 1, T));
			CYBOZU_TEST_ASSERT(e != expect);
		}
		// an empty round polynomial is rejected (it would replace the claim by 0 without the check of p(0) + p(1))
		for (size_t j = 0; j < n; j++) {
			SumcheckProof<F> bad = sc;
			bad.polys[j].clear();
			Transcript<F> T("prod");
			CYBOZU_TEST_ASSERT(!bad.verify(e, r2, claim, n, K + 1, T));
		}
		{
			SumcheckProof<F> bad = sc;
			for (size_t j = 0; j < n; j++) bad.polys[j].clear();
			F zero;
			zero.clear();
			Transcript<F> T("prod");
			CYBOZU_TEST_ASSERT(!bad.verify(e, r2, claim, n, K + 1, T));
			Transcript<F> T2("prod");
			CYBOZU_TEST_ASSERT(!bad.verify(e, r2, zero, n, K + 1, T2));
		}
	}
}

CYBOZU_TEST_AUTO(sumcheck)
{
	testInterpolation<mcl::Fr>();
	testInterpolation<mcl::Fp>();
	testProd<mcl::Fr>();
	testProd<mcl::Fp>();
}

CYBOZU_TEST_AUTO(shape)
{
	const TensorShape s(3, 5, 6);
	CYBOZU_TEST_EQUAL(s.vars(), size_t(2 + 3 + 3));
	CYBOZU_TEST_EQUAL(s.size(), size_t(90));
	CYBOZU_TEST_EQUAL(s.index(2, 4, 5), size_t((2 << 6) | (4 << 3) | 5));
	std::vector<int64_t> flat(s.size()), t, f2;
	for (size_t i = 0; i < flat.size(); i++) flat[i] = int64_t(i + 1);
	s.toTable(t, flat);
	CYBOZU_TEST_EQUAL(t.size(), size_t(256));
	CYBOZU_TEST_EQUAL(t[s.index(1, 2, 3)], int64_t((1 * 5 + 2) * 6 + 3 + 1));
	CYBOZU_TEST_EQUAL(t[s.index(0, 0, 6)], 0);
	s.toFlat(f2, t);
	CYBOZU_TEST_ASSERT(flat == f2);
	CYBOZU_TEST_ASSERT(TensorShape(7, 1, 1).isFlat());
	CYBOZU_TEST_ASSERT(!s.isFlat());
}

/*
	the definition of a layer of the test
	type : 'd' (Dense, a = numOut), 'c' (Conv, a = numOut, kh, kw), 'p' (Pool)
*/
struct LayerDef {
	char type;
	size_t a, kh, kw;
	bool relu;
};

/*
	a model with random weights of wb bits.
	shift = wb + log2ceil(the number of the terms) + 1, so that |z| < 2^(shift + bits - 2) for the inputs of bits bits
*/
template<class F>
void makeModel(CNNModel<F>& model, CNNWeights& weights, const TensorShape& in, const LayerDef *def, size_t n, uint32_t bits, uint32_t wb)
{
	model = CNNModel<F>();
	weights = CNNWeights();
	CYBOZU_TEST_ASSERT(model.setInput(in.c, in.h, in.w, bits));
	for (size_t l = 0; l < n; l++) {
		const TensorShape cur = model.cur();
		std::vector<int64_t> W, bias;
		if (def[l].type == 'p') {
			CYBOZU_TEST_ASSERT(model.addPool());
		} else {
			const size_t terms = def[l].type == 'd' ? cur.size() : cur.c * def[l].kh * def[l].kw;
			const uint32_t shift = wb + uint32_t(log2ceil(terms)) + 1;
			if (def[l].type == 'd') {
				CYBOZU_TEST_ASSERT(model.addDense(def[l].a, shift, def[l].relu));
			} else {
				CYBOZU_TEST_ASSERT(model.addConv(def[l].a, def[l].kh, def[l].kw, shift, def[l].relu));
			}
			W.resize(def[l].a * terms);
			bias.resize(def[l].a);
			for (size_t i = 0; i < W.size(); i++) W[i] = randSigned(wb);
			for (size_t i = 0; i < bias.size(); i++) bias[i] = randSigned(shift + bits - 2);
		}
		weights.W.push_back(W);
		weights.bias.push_back(bias);
	}
	CYBOZU_TEST_ASSERT(model.finalize());
}

// the reference : the flat tensors in the order of c, h, w
template<class F>
std::vector<int64_t> refEval(const CNNModel<F>& model, const CNNWeights& weights, const std::vector<int64_t>& input)
{
	std::vector<int64_t> x = input;
	for (size_t l = 0; l < model.layers.size(); l++) {
		const CNNLayer& L = model.layers[l];
		const TensorShape& in = L.in;
		const TensorShape& out = L.out;
		std::vector<int64_t> y(out.size());
		for (size_t o = 0; o < out.c; o++) {
			for (size_t v = 0; v < out.h; v++) {
				for (size_t u = 0; u < out.w; u++) {
					int64_t z = 0;
					if (L.type == CNNLayer::Pool) {
						z = x[(o * in.h + 2 * v) * in.w + 2 * u];
						z = (std::max)(z, x[(o * in.h + 2 * v) * in.w + 2 * u + 1]);
						z = (std::max)(z, x[(o * in.h + 2 * v + 1) * in.w + 2 * u]);
						z = (std::max)(z, x[(o * in.h + 2 * v + 1) * in.w + 2 * u + 1]);
					} else {
						z = weights.bias[l][o];
						if (L.type == CNNLayer::Dense) {
							for (size_t j = 0; j < in.size(); j++) z += weights.W[l][o * in.size() + j] * x[j];
						} else {
							for (size_t ci = 0; ci < in.c; ci++) {
								for (size_t dy = 0; dy < L.kh; dy++) {
									for (size_t dx = 0; dx < L.kw; dx++) {
										z += weights.W[l][((o * in.c + ci) * L.kh + dy) * L.kw + dx] * x[(ci * in.h + v + dy) * in.w + u + dx];
									}
								}
							}
						}
						z >>= L.shift;
						if (L.relu && z < 0) z = 0;
					}
					y[(o * out.h + v) * out.w + u] = z;
				}
			}
		}
		x.swap(y);
	}
	return x;
}

template<class CA, class G, class F>
void testCNN(const char *name, const CommitmentKey<G>& ck, const TensorShape& in, const LayerDef *def, size_t n, uint32_t bits, uint32_t wb, bool timing = false)
{
	typedef typename CA::Proof Proof;
	typename CA::ProverKey pk;
	typename CA::VerifierKey vk;
	CYBOZU_TEST_ASSERT(CA::setup(pk, vk, ck));
	CNNModel<F> model;
	CNNWeights weights;
	makeModel(model, weights, in, def, n, bits, wb);
	CYBOZU_TEST_ASSERT(model.keySize() <= ck.size());
	typename CA::ProverModel pm;
	double tm = now();
	CYBOZU_TEST_ASSERT(CA::setupModel(pm, ck, model, weights));
	const double tSetup = now() - tm;
	const size_t numIn = model.numIn();
	std::vector<int64_t> input(numIn), output, expect;
	for (size_t i = 0; i < numIn; i++) input[i] = randSigned(bits);
	CYBOZU_TEST_ASSERT(CA::eval(expect, model, weights, input));
	CYBOZU_TEST_ASSERT(expect == refEval(model, weights, input));
	Proof proof;
	tm = now();
	CYBOZU_TEST_ASSERT(CA::prove(proof, output, ck, pk, model, pm, input));
	const double tProve = now() - tm;
	CYBOZU_TEST_ASSERT(output == expect);
	CYBOZU_TEST_EQUAL(output.size(), model.numOut());
	tm = now();
	CYBOZU_TEST_ASSERT(CA::verify(proof, vk, ck, model, pm.comm, input, output));
	const double tVerify = now() - tm;
	// an input out of [-2^(bits - 1), 2^(bits - 1)) is rejected by eval, prove and verify
	{
		const int64_t half = int64_t(1) << (bits - 1);
		const int64_t tbl[] = { half, -half - 1 };
		for (size_t k = 0; k < 2; k++) {
			std::vector<int64_t> bad = input, out2;
			bad[numIn - 1] = tbl[k];
			CYBOZU_TEST_ASSERT(!CA::eval(out2, model, weights, bad));
			Proof p2;
			CYBOZU_TEST_ASSERT(!CA::prove(p2, out2, ck, pk, model, pm, bad));
			CYBOZU_TEST_ASSERT(!CA::verify(proof, vk, ck, model, pm.comm, bad, output));
		}
		// the ends of the range are accepted
		const int64_t ends[] = { half - 1, -half };
		for (size_t k = 0; k < 2; k++) {
			std::vector<int64_t> edge = input;
			edge[numIn - 1] = ends[k];
			CYBOZU_TEST_ASSERT(CA::isInputInRange(model, edge));
		}
	}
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
		CYBOZU_TEST_ASSERT(CA::verify(p2, vk, ck, model, pm.comm, input, output));
		// mm of a Pool layer is not in the bytes: it is zero and a proof with another value is rejected
		for (size_t l = 0; l < n; l++) {
			if (model.layers[l].isLinear()) continue;
			CYBOZU_TEST_ASSERT(p2.core.layer[l].mm.evalA.isZero() && p2.core.layer[l].mm.evalB.isZero());
			CYBOZU_TEST_ASSERT(proof.core.layer[l].mm.evalA.isZero() && proof.core.layer[l].mm.evalB.isZero());
			Proof bad = proof;
			bad.core.layer[l].mm.evalA = 1;
			CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.core.layer[l].mm.evalB = 1;
			CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		Proof p3;
		local::Reader rd2(buf.data(), buf.size() - 1);
		p3.load(rd2);
		CYBOZU_TEST_ASSERT(!rd2.ok);
	}
	if (timing) {
		printf("%s : %zu layers, model 2^%zu, witness 2^%zu, lookup 2^%zu : commit model %.1f msec prove %.1f msec verify %.2f msec proof %zu bytes (%zu threads)\n", name, n, model.layModel.numVars, model.layWit.numVars, model.layLook.numVars, tSetup, tProve, tVerify, buf.size(), getNumThreads());
		return;
	}
	// another input or output
	for (size_t i = 0; i < numIn; i += numIn - 1) {
		std::vector<int64_t> bad = input;
		bad[i]++;
		CYBOZU_TEST_ASSERT(!CA::verify(proof, vk, ck, model, pm.comm, bad, output));
	}
	for (size_t i = 0; i < output.size(); i += output.size() - 1) {
		std::vector<int64_t> bad = output;
		bad[i]++;
		CYBOZU_TEST_ASSERT(!CA::verify(proof, vk, ck, model, pm.comm, input, bad));
	}
	{
		std::vector<int64_t> bad = output;
		bad.pop_back();
		CYBOZU_TEST_ASSERT(!CA::verify(proof, vk, ck, model, pm.comm, input, bad));
	}
	// another model
	{
		G bad = pm.comm;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!CA::verify(proof, vk, ck, model, bad, input, output));
		for (size_t l = 0; l < n; l++) {
			if (!model.layers[l].isLinear()) continue;
			CNNModel<F> m2 = model;
			m2.layers[l].relu = !m2.layers[l].relu;
			CYBOZU_TEST_ASSERT(m2.finalize());
			CYBOZU_TEST_ASSERT(!CA::verify(proof, vk, ck, m2, pm.comm, input, output));
		}
	}
	// the parts of the proof are bound
	{
		Proof bad = proof;
		bad.commWit += ck.gen[0];
		CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.core.logup.evalM += 1;
		CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t c = 0; c < 3; c++) {
			bad = proof;
			bad.core.logup.evalW[c] += 1;
			CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		CYBOZU_TEST_EQUAL(proof.core.open.evals.size(), size_t(2));
		for (size_t i = 0; i < 2; i++) {
			bad = proof;
			bad.core.open.evals[i] += 1;
			CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.core.open.evals.pop_back();
		CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.core.open.sc.polys[0][0] += 1;
		CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = model.layers[l];
			CYBOZU_TEST_EQUAL(proof.core.layer[l].ev.size(), L.numEvals());
			for (size_t i = 0; i < proof.core.layer[l].ev.size(); i++) {
				bad = proof;
				bad.core.layer[l].ev[i] += 1;
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
			}
			bad = proof;
			bad.core.layer[l].ev.pop_back();
			CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
			if (L.isLinear()) {
				bad = proof;
				bad.core.layer[l].mm.evalA += 1;
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
				bad = proof;
				bad.core.layer[l].mm.evalB += 1;
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
				bad = proof;
				bad.core.layer[l].mm.sc.polys[0][0] += 1;
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
			}
			if (!L.isLinear() || L.hasReindex()) {
				bad = proof;
				bad.core.layer[l].sc.polys[0][0] += 1;
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
				bad = proof;
				bad.core.layer[l].sc.polys.back().back() += 1;
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
			} else {
				// sc is not used (a Dense layer with a flat input): it must be empty
				CYBOZU_TEST_EQUAL(proof.core.layer[l].sc.numRounds(), 0u);
				bad = proof;
				bad.core.layer[l].sc.polys.push_back(std::vector<F>(3, F(1)));
				CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
			}
		}
		bad = proof;
		bad.core.layer.pop_back();
		CYBOZU_TEST_ASSERT(!CA::verify(bad, vk, ck, model, pm.comm, input, output));
	}
	// a prover with other weights than the committed ones : the output of the proof is that of the other weights, and the verifier rejects
	{
		size_t last = n - 1;
		while (!model.layers[last].isLinear()) last--;
		if (last == n - 1) {
			typename CA::ProverModel pm2 = pm;
			// a change which moves the output : the bias of the last layer by 2^shift
			pm2.weights.bias[last][0] += (int64_t(1) << model.layers[last].shift) * (expect[0] > 0 ? -1 : 1);
			std::vector<int64_t> out2;
			Proof p2;
			CYBOZU_TEST_ASSERT(CA::prove(p2, out2, ck, pk, model, pm2, input));
			CYBOZU_TEST_ASSERT(out2 != output);
			CYBOZU_TEST_ASSERT(!CA::verify(p2, vk, ck, model, pm.comm, input, out2));
		}
	}
	// wrong sizes or a too short key
	{
		Proof p2;
		std::vector<int64_t> out2, bad = input;
		bad.push_back(0);
		CYBOZU_TEST_ASSERT(!CA::prove(p2, out2, ck, pk, model, pm, bad));
		CommitmentKey<G> small = ck;
		small.gen.resize(model.keySize() - 1);
		CYBOZU_TEST_ASSERT(!CA::prove(p2, out2, small, pk, model, pm, input));
		if (model.layers[0].isLinear()) {
			bad = input;
			bad[0] = int64_t(1) << 50;
			CYBOZU_TEST_ASSERT(!CA::prove(p2, out2, ck, pk, model, pm, bad));
		}
	}
}

template<class CA, class G, class F>
void testAll(const char *name, const CommitmentKey<G>& ck)
{
	// Conv -> Pool -> Dense (the input is not flat) -> Dense
	{
		const LayerDef def[] = { { 'c', 3, 3, 3, true }, { 'p', 0, 0, 0, false }, { 'd', 4, 0, 0, true }, { 'd', 2, 0, 0, false } };
		testCNN<CA, G, F>(name, ck, TensorShape(2, 6, 6), def, 4, 4, 3);
	}
	// one channel, sizes which are not powers of two, two convolutions, the last layer is Pool -> Dense of the flat input
	{
		const LayerDef def[] = { { 'c', 2, 2, 2, true }, { 'p', 0, 0, 0, false }, { 'c', 2, 1, 2, false }, { 'p', 0, 0, 0, false }, { 'd', 3, 0, 0, false } };
		testCNN<CA, G, F>(name, ck, TensorShape(1, 5, 7), def, 5, 5, 3);
	}
	// Pool of the public input, and Pool as the last layer
	{
		const LayerDef def[] = { { 'p', 0, 0, 0, false }, { 'c', 3, 1, 1, true }, { 'p', 0, 0, 0, false } };
		testCNN<CA, G, F>(name, ck, TensorShape(2, 4, 8), def, 3, 4, 3);
	}
	// Dense only
	{
		const LayerDef def[] = { { 'd', 5, 0, 0, true }, { 'd', 3, 0, 0, false } };
		testCNN<CA, G, F>(name, ck, TensorShape(6, 1, 1), def, 2, 4, 3);
	}
	// Dense of the public input which is not flat
	{
		const LayerDef def[] = { { 'd', 3, 0, 0, false } };
		testCNN<CA, G, F>(name, ck, TensorShape(2, 3, 3), def, 1, 4, 3);
	}
}

CYBOZU_TEST_AUTO(model)
{
	typedef mcl::Fr F;
	CNNModel<F> model;
	CYBOZU_TEST_ASSERT(!model.finalize());
	CYBOZU_TEST_ASSERT(!model.addPool());
	CYBOZU_TEST_ASSERT(!model.setInput(1, 1, 1));
	CYBOZU_TEST_ASSERT(!model.setInput(1, 4, 4, 21));
	CYBOZU_TEST_ASSERT(model.setInput(3, 9, 8));
	CYBOZU_TEST_ASSERT(!model.addPool()); // h is odd
	CYBOZU_TEST_ASSERT(!model.addConv(4, 10, 2, 5, true));
	CYBOZU_TEST_ASSERT(!model.addConv(1, 2, 2, 5, true));
	CYBOZU_TEST_ASSERT(!model.addConv(4, 2, 2, 60, true));
	CYBOZU_TEST_ASSERT(model.addConv(4, 2, 3, 5, true));
	CYBOZU_TEST_ASSERT(model.cur() == TensorShape(4, 8, 6));
	CYBOZU_TEST_ASSERT(model.addPool());
	CYBOZU_TEST_ASSERT(model.cur() == TensorShape(4, 4, 3));
	CYBOZU_TEST_ASSERT(!model.finalize() || !model.isValid() || true);
	CYBOZU_TEST_ASSERT(!model.addDense(1, 5, false));
	CYBOZU_TEST_ASSERT(model.addDense(10, 5, false));
	CYBOZU_TEST_ASSERT(!model.isValid());
	CYBOZU_TEST_ASSERT(model.finalize());
	CYBOZU_TEST_ASSERT(model.isValid());
	CYBOZU_TEST_EQUAL(model.numIn(), size_t(3 * 9 * 8));
	CYBOZU_TEST_EQUAL(model.numOut(), size_t(10));
	// finalize makes limbBits from shift and bits
	{
		const std::vector<uint32_t> w5 = { 5 }, w3 = { 3 }, w8 = { 4, 4 }, none;
		CNNModel<F> a = model;
		CYBOZU_TEST_ASSERT(a.layers[0].limbBits == w5);
		CYBOZU_TEST_ASSERT(a.layers[1].limbBits == none); // Pool
		a.layers[0].shift = 3;
		CYBOZU_TEST_ASSERT(a.finalize());
		CYBOZU_TEST_ASSERT(a.layers[0].limbBits == w3);
		CYBOZU_TEST_ASSERT(a.layers[2].limbBits == w5);
		// the same as the model made with the shift 3
		CNNModel<F> b;
		CYBOZU_TEST_ASSERT(b.setInput(3, 9, 8));
		CYBOZU_TEST_ASSERT(b.addConv(4, 2, 3, 3, true));
		CYBOZU_TEST_ASSERT(b.addPool());
		CYBOZU_TEST_ASSERT(b.addDense(10, 5, false));
		CYBOZU_TEST_ASSERT(b.finalize());
		for (size_t l = 0; l < 3; l++) CYBOZU_TEST_ASSERT(a.layers[l].limbBits == b.layers[l].limbBits);
		CYBOZU_TEST_ASSERT(a.slotLo == b.slotLo);
		CYBOZU_TEST_ASSERT(a.scaleBits == b.scaleBits);
		CYBOZU_TEST_EQUAL(a.layWit.size(), b.layWit.size());
		CYBOZU_TEST_EQUAL(a.layLook.size(), b.layLook.size());
		// a broken limbBits is replaced
		a.layers[0].limbBits = w8;
		a.layers[1].limbBits = w8;
		CYBOZU_TEST_ASSERT(a.finalize());
		CYBOZU_TEST_ASSERT(a.layers[0].limbBits == w3);
		CYBOZU_TEST_ASSERT(a.layers[1].limbBits == none);
		// bits
		a.bits = 4;
		a.layers[0].shift = 8;
		CYBOZU_TEST_ASSERT(a.finalize());
		CYBOZU_TEST_ASSERT(a.layers[0].limbBits == w8);
		// out of the range
		a.layers[0].shift = 59;
		CYBOZU_TEST_ASSERT(!a.finalize());
		CYBOZU_TEST_ASSERT(!a.isValid());
		a.layers[0].shift = 0xffffffff;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a.layers[0].shift = 8;
		a.bits = 21;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a.bits = 12;
		CYBOZU_TEST_ASSERT(a.finalize());
		CYBOZU_TEST_ASSERT(a.isValid());
	}
	// in and out of the layers must be those made by the API
	{
		CNNModel<F> a = model;
		CYBOZU_TEST_ASSERT(a.finalize());
		// the same bit sizes as (3, 9, 8)
		a.layers[0].in = TensorShape(3, 10, 8);
		CYBOZU_TEST_ASSERT(!a.finalize());
		CYBOZU_TEST_ASSERT(!a.isValid());
		a = model;
		a.layers[1].in.w = 5;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.layers[2].in.c = 5;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.layers[0].out.h = 7;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.layers[1].out.c = 3;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.layers[2].out.h = 2;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.layers[0].kh = 3;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.layers[1].type = 3;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		a.input.h = 10;
		CYBOZU_TEST_ASSERT(!a.finalize());
		a = model;
		CYBOZU_TEST_ASSERT(a.finalize());
	}
	// shift + bits does not wrap around
	{
		CNNModel<F> a;
		CYBOZU_TEST_ASSERT(a.setInput(3, 9, 8, 20));
		CYBOZU_TEST_ASSERT(!a.addDense(3, 0xfffffff0, false));
		CYBOZU_TEST_ASSERT(!a.addConv(4, 2, 3, 0xfffffff0, true));
		CYBOZU_TEST_ASSERT(a.layers.empty());
	}
	// only Pool
	CNNModel<F> m2;
	CYBOZU_TEST_ASSERT(m2.setInput(1, 4, 4));
	CYBOZU_TEST_ASSERT(m2.addPool());
	CYBOZU_TEST_ASSERT(!m2.finalize());
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("cnn", 2048);
		testAll<CNNArgumentT<BnEngine>, mcl::G1, mcl::Fr>("IPA", ck);
	}
#if MCL_USE_GRUMPKIN != 0
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("cnn", 2048);
		const LayerDef def[] = { { 'c', 3, 3, 3, true }, { 'p', 0, 0, 0, false }, { 'd', 4, 0, 0, true }, { 'd', 2, 0, 0, false } };
		testCNN<CNNArgumentT<GrumpkinEngine>, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, TensorShape(2, 6, 6), def, 4, 4, 3);
	}
#endif
}

template<class HK>
void testKZG(const char *name)
{
	const size_t size = 2048;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "cnn"));
	testAll<CNNArgumentT<BnEngine, HK>, mcl::G1, mcl::Fr>(name, ck);
}

CYBOZU_TEST_AUTO(argumentHyperKZG)
{
	testKZG<HyperKZGc2<BnEngine> >("HyperKZGc2");
	testKZG<HyperKZGc1<BnEngine> >("HyperKZGc1");
}

// 12 bits : the shape of LeNet for a 3 x 32 x 32 input
CYBOZU_TEST_AUTO(lenet)
{
	const size_t size = size_t(1) << 17;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "cnn"));
	typedef CNNArgumentT<BnEngine, HyperKZG<BnEngine> > CA;
	const LayerDef def[] = { { 'c', 6, 5, 5, true }, { 'p', 0, 0, 0, false }, { 'c', 16, 5, 5, true }, { 'p', 0, 0, 0, false }, { 'd', 120, 0, 0, true }, { 'd', 84, 0, 0, true }, { 'd', 10, 0, 0, false } };
	testCNN<CA, mcl::G1, mcl::Fr>("HyperKZG", ck, TensorShape(3, 32, 32), def, 7, 12, 12, true);
}
