#include <mzkp/mzkp.hpp>
#include <mzkp/spartan/zkcnn.hpp>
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
	bool b;
	init(&b);
	CYBOZU_TEST_ASSERT(b);
}

// a value in [-2^(n-1), 2^(n-1)) (0 if n = 0)
static int64_t randSigned(uint32_t n)
{
	if (n == 0) return 0;
	const int64_t half = int64_t(1) << (n - 1);
	return int64_t(g_rg.get64() & (uint64_t(2 * half) - 1)) - half;
}

// the symbolic field elements : (a + 2 b) (c - d) = e, e != 0, e == f
CYBOZU_TEST_AUTO(sym)
{
	typedef mcl::Fr F;
	typedef Sym<F> S;
	struct IO : SymIO<F> {
		size_t n;
		IO() : n(0) {}
		bool absorbMessage(std::string_view, size_t) { n++; return true; }
		void squeeze(std::string_view, F& out) { out = 5; }
	} io;
	for (int mode = 0; mode < 3; mode++) {
		SymCtx<F> ctx(&io);
		S v[5];
		{
			SymScope<F> scope(ctx);
			for (int i = 0; i < 5; i++) CYBOZU_TEST_ASSERT(ctx.newVar(v[i]));
			Transcript<S> T(ctx);
			T.absorb("a", v, 2);
			const S r = T.squeeze("r");
			CYBOZU_TEST_ASSERT(r.isConst());
			CYBOZU_TEST_EQUAL(r.c, F(5));
			T.absorb("b", v + 2, 3);
			S x = v[0] + S(2) * v[1];
			S y = v[2] - v[3];
			y *= r; // 5 (c - d)
			const S e = x * y + S(3);
			CYBOZU_TEST_ASSERT(!e.isZero());
			CYBOZU_TEST_ASSERT(e == v[4]);
			// constants
			CYBOZU_TEST_ASSERT(S(3) + S(4) == S(7));
			CYBOZU_TEST_ASSERT(S(3) * S(4) != S(7));
			CYBOZU_TEST_ASSERT((v[0] - v[0]).isConst());
		}
		CYBOZU_TEST_ASSERT(ctx.isComplete());
		CYBOZU_TEST_EQUAL(ctx.numMsg(), size_t(5));
		CYBOZU_TEST_EQUAL(ctx.numAux(), size_t(2));
		CYBOZU_TEST_EQUAL(ctx.cons.size(), size_t(3));
		R1CSShape<F> shape;
		CYBOZU_TEST_ASSERT(ctx.getShape(shape));
		// a = 1, b = 2, c = 7, d = 4 : (1 + 4) 5 (7 - 4) + 3 = 78
		std::vector<F> msg = { F(1), F(2), F(7), F(4), F(78) }, W;
		if (mode == 1) msg[4] = 79;
		if (mode == 2) {
			// e = 0 : 5 * 5 * (c - d) = -3
			msg[2] = msg[3] - F(3) / F(25);
			msg[4] = 0;
		}
		const bool b = ctx.computeWitness(W, msg);
		CYBOZU_TEST_EQUAL(b, mode != 2);
		if (!b) continue;
		CYBOZU_TEST_EQUAL(W.size(), size_t(7));
		CYBOZU_TEST_EQUAL(shape.isSatZ(W.data(), F(1), 0, 0), mode == 0);
	}
	// a variable which is not absorbed
	{
		SymCtx<F> ctx(&io);
		S a;
		CYBOZU_TEST_ASSERT(ctx.newVar(a));
		CYBOZU_TEST_ASSERT(!ctx.isComplete());
	}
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

template<class ZA, class G, class F>
void testZK(const char *name, const CommitmentKey<G>& ck, const TensorShape& in, const LayerDef *def, size_t n, uint32_t bits, uint32_t wb, bool timing = false)
{
	typedef typename ZA::Proof Proof;
	typename ZA::ProverKey pk;
	typename ZA::VerifierKey vk;
	CYBOZU_TEST_ASSERT(ZA::setup(pk, vk, ck));
	CNNModel<F> model;
	CNNWeights weights;
	makeModel(model, weights, in, def, n, bits, wb);
	CYBOZU_TEST_ASSERT(model.keySize() <= ck.size());
	typename ZA::ProverModel pm;
	CYBOZU_TEST_ASSERT(ZA::setupModel(pm, ck, model, weights));
	const size_t numIn = model.numIn();
	std::vector<int64_t> input(numIn), output, expect;
	for (size_t i = 0; i < numIn; i++) input[i] = randSigned(bits);
	CYBOZU_TEST_ASSERT(ZA::eval(expect, model, weights, input));
	CYBOZU_TEST_ASSERT(expect == refEval(model, weights, input));
	Proof proof;
	double tm = now();
	CYBOZU_TEST_ASSERT(ZA::prove(proof, output, ck, pk, model, pm, input));
	const double tProve = now() - tm;
	CYBOZU_TEST_ASSERT(output == expect);
	tm = now();
	CYBOZU_TEST_ASSERT(ZA::verify(proof, vk, ck, model, pm.comm, input, output));
	const double tVerify = now() - tm;
	std::vector<uint8_t> buf(proof.getSerializedByteSize());
	{
		local::Writer wr(buf.data(), buf.size());
		proof.save(wr);
		CYBOZU_TEST_ASSERT(wr.ok);
		CYBOZU_TEST_EQUAL(wr.pos, buf.size());
		Proof p2;
		local::Reader rd(buf.data(), buf.size());
		p2.load(rd);
		CYBOZU_TEST_ASSERT(rd.ok);
		CYBOZU_TEST_EQUAL(rd.pos, buf.size());
		CYBOZU_TEST_ASSERT(ZA::verify(p2, vk, ck, model, pm.comm, input, output));
		Proof p3;
		local::Reader rd2(buf.data(), buf.size() - 1);
		p3.load(rd2);
		CYBOZU_TEST_ASSERT(!rd2.ok);
	}
	if (timing) {
		printf("%s : %zu layers, model 2^%zu, witness 2^%zu : messages %zu, prove %.1f msec verify %.2f msec proof %zu bytes (%zu threads)\n", name, n, model.layModel.numVars, model.layWit.numVars,
			proof.segs.size(), tProve, tVerify, buf.size(), getNumThreads());
		return;
	}
	// two proofs of the same statement are different (the commitments are randomized)
	{
		Proof p2;
		std::vector<int64_t> out2;
		CYBOZU_TEST_ASSERT(ZA::prove(p2, out2, ck, pk, model, pm, input));
		CYBOZU_TEST_ASSERT(out2 == output);
		CYBOZU_TEST_ASSERT(p2.commWit != proof.commWit);
		CYBOZU_TEST_ASSERT(p2.commMask != proof.commMask);
		CYBOZU_TEST_ASSERT(p2.sum != proof.sum);
		CYBOZU_TEST_ASSERT(p2.evalStar != proof.evalStar);
		CYBOZU_TEST_EQUAL(p2.segs.size(), proof.segs.size());
		for (size_t i = 0; i < proof.segs.size(); i++) CYBOZU_TEST_ASSERT(p2.segs[i] != proof.segs[i]);
		CYBOZU_TEST_ASSERT(p2.skel == proof.skel);
		CYBOZU_TEST_ASSERT(ZA::verify(p2, vk, ck, model, pm.comm, input, output));
	}
	// the commitment of the model is hiding : another commitment of the same weights
	{
		typename ZA::ProverModel pm2;
		CYBOZU_TEST_ASSERT(ZA::setupModel(pm2, ck, model, weights));
		CYBOZU_TEST_ASSERT(pm2.comm != pm.comm);
		CYBOZU_TEST_ASSERT(!ZA::verify(proof, vk, ck, model, pm2.comm, input, output));
	}
	// another input or output
	for (size_t i = 0; i < numIn; i += numIn - 1) {
		std::vector<int64_t> bad = input;
		bad[i]++;
		CYBOZU_TEST_ASSERT(!ZA::verify(proof, vk, ck, model, pm.comm, bad, output));
	}
	for (size_t i = 0; i < output.size(); i += output.size() - 1) {
		std::vector<int64_t> bad = output;
		bad[i]++;
		CYBOZU_TEST_ASSERT(!ZA::verify(proof, vk, ck, model, pm.comm, input, bad));
	}
	// another model
	{
		G bad = pm.comm;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!ZA::verify(proof, vk, ck, model, bad, input, output));
		for (size_t l = 0; l < n; l++) {
			if (!model.layers[l].isLinear()) continue;
			CNNModel<F> m2 = model;
			m2.layers[l].relu = !m2.layers[l].relu;
			CYBOZU_TEST_ASSERT(m2.finalize());
			CYBOZU_TEST_ASSERT(!ZA::verify(proof, vk, ck, m2, pm.comm, input, output));
		}
	}
	// the parts of the proof are bound
	{
		Proof bad = proof;
		bad.commWit += ck.gen[0];
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.commMask += ck.gen[0];
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.evalStar += 1;
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.blindStar += 1;
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.sum += 1;
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.dotD += ck.gen[0];
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.dotBeta += 1;
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.dotZr += 1;
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t i = 0; i < proof.dotZ.size(); i++) {
			bad = proof;
			bad.dotZ[i] += 1;
			CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.dotZ.push_back(F(0));
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.snark.commW += ck.gen[0];
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.snark.blindW += 1;
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		// each commitment of a message
		const size_t step = (std::max<size_t>)(1, proof.segs.size() / 40);
		for (size_t i = 0; i < proof.segs.size(); i += (i < 8 ? 1 : step)) {
			bad = proof;
			bad.segs[i] += ck.h;
			CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
			// a message moved by a generator of another message
			bad = proof;
			bad.segs[i] += ck.gen[0];
			CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.segs.pop_back();
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.segs.push_back(ck.h);
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		std::swap(bad.segs[0], bad.segs[1]);
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		// the skeleton
		CYBOZU_TEST_ASSERT(proof.skel.size() * 2 <= ZA::maxSkelSize(model)); // the bound has a margin
		{
			// a long skeleton (the first vector is extended) is rejected before it is read
			bad = proof;
			const size_t add = ZA::maxSkelSize(model) + 1 - bad.skel.size();
			for (size_t off = 0; off + 8 <= bad.skel.size(); off++) {
				uint64_t len;
				memcpy(&len, &bad.skel[off], 8);
				if (len == 0 || len > 100) continue;
				len += add;
				memcpy(&bad.skel[off], &len, 8);
				bad.skel.insert(bad.skel.begin() + off + 8, add, 0);
				break;
			}
			CYBOZU_TEST_EQUAL(bad.skel.size(), ZA::maxSkelSize(model) + 1);
			CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.skel.pop_back();
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.skel.push_back(0);
		CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t i = 0; i < proof.skel.size(); i += (std::max<size_t>)(1, proof.skel.size() / 50)) {
			bad = proof;
			bad.skel[i] ^= 1;
			CYBOZU_TEST_ASSERT(!ZA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
	}
	// a prover with other weights than the committed ones
	{
		size_t last = n - 1;
		while (!model.layers[last].isLinear()) last--;
		if (last == n - 1) {
			typename ZA::ProverModel pm2 = pm;
			pm2.pm.weights.bias[last][0] += (int64_t(1) << model.layers[last].shift) * (expect[0] > 0 ? -1 : 1);
			std::vector<int64_t> out2;
			Proof p2;
			// the prover checks the R1CS of the verifier, so it fails by itself
			if (ZA::prove(p2, out2, ck, pk, model, pm2, input)) {
				CYBOZU_TEST_ASSERT(!ZA::verify(p2, vk, ck, model, pm.comm, input, out2));
			}
			CYBOZU_TEST_ASSERT(out2 != output);
		}
		// a wrong blinding factor of the model
		typename ZA::ProverModel pm3 = pm;
		pm3.blind += 1;
		std::vector<int64_t> out3;
		Proof p3;
		CYBOZU_TEST_ASSERT(ZA::prove(p3, out3, ck, pk, model, pm3, input));
		CYBOZU_TEST_ASSERT(!ZA::verify(p3, vk, ck, model, pm.comm, input, out3));
	}
	// wrong sizes
	{
		Proof p2;
		std::vector<int64_t> out2, bad = input;
		bad.push_back(0);
		CYBOZU_TEST_ASSERT(!ZA::prove(p2, out2, ck, pk, model, pm, bad));
	}
}

template<class ZA, class G, class F>
void testAll(const char *name, const CommitmentKey<G>& ck)
{
	{
		const LayerDef def[] = { { 'c', 3, 3, 3, true }, { 'p', 0, 0, 0, false }, { 'd', 4, 0, 0, true }, { 'd', 2, 0, 0, false } };
		testZK<ZA, G, F>(name, ck, TensorShape(2, 6, 6), def, 4, 4, 3);
	}
	{
		const LayerDef def[] = { { 'p', 0, 0, 0, false }, { 'c', 3, 1, 1, true }, { 'p', 0, 0, 0, false } };
		testZK<ZA, G, F>(name, ck, TensorShape(2, 4, 8), def, 3, 4, 3);
	}
	{
		const LayerDef def[] = { { 'd', 5, 0, 0, true }, { 'd', 3, 0, 0, false } };
		testZK<ZA, G, F>(name, ck, TensorShape(6, 1, 1), def, 2, 4, 3);
	}
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("zkcnn", 4096);
		testAll<ZKCNNArgumentT<BnEngine>, mcl::G1, mcl::Fr>("IPA", ck);
	}
#if MCL_USE_GRUMPKIN != 0
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("zkcnn", 4096);
		const LayerDef def[] = { { 'd', 5, 0, 0, true }, { 'd', 3, 0, 0, false } };
		testZK<ZKCNNArgumentT<GrumpkinEngine>, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, TensorShape(6, 1, 1), def, 2, 4, 3);
	}
#endif
}

template<class HK>
void testKZG(const char *name)
{
	const size_t size = 4096;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "zkcnn"));
	testAll<ZKCNNArgumentT<BnEngine, HK>, mcl::G1, mcl::Fr>(name, ck);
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
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "zkcnn"));
	typedef ZKCNNArgumentT<BnEngine, HyperKZG<BnEngine> > ZA;
	const LayerDef def[] = { { 'c', 6, 5, 5, true }, { 'p', 0, 0, 0, false }, { 'c', 16, 5, 5, true }, { 'p', 0, 0, 0, false }, { 'd', 120, 0, 0, true }, { 'd', 84, 0, 0, true }, { 'd', 10, 0, 0, false } };
	testZK<ZA, mcl::G1, mcl::Fr>("HyperKZG", ck, TensorShape(3, 32, 32), def, 7, 12, 12, true);
}
