#include <mnova/mnova.hpp>
#include <mnova/spartan/mlp.hpp>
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

// a value in [-2^(n-1), 2^(n-1)) (0 if n = 0)
static int64_t randSigned(uint32_t n)
{
	if (n == 0) return 0;
	const int64_t half = int64_t(1) << (n - 1);
	return int64_t(g_rg.get64() & (uint64_t(2 * half) - 1)) - half;
}

template<class F>
void testPacked()
{
	typedef PackedOpenProof<F> P;
	typedef PackedClaim<F> C;
	const size_t varsTbl[] = { 2, 5, 0, 3, 5, 1, 3 };
	PackedLayout lay;
	CYBOZU_TEST_ASSERT(!lay.finalize());
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(varsTbl); i++) CYBOZU_TEST_EQUAL(lay.add(varsTbl[i]), i);
	CYBOZU_TEST_ASSERT(lay.finalize());
	CYBOZU_TEST_EQUAL(lay.numVars, size_t(7)); // 32 + 32 + 8 + 8 + 4 + 2 + 1 = 87
	std::vector<F> poly(lay.size());
	for (size_t i = 0; i < poly.size(); i++) poly[i].clear();
	std::vector<std::vector<F> > slot(lay.vars.size());
	std::vector<bool> used(lay.size());
	for (size_t i = 0; i < slot.size(); i++) {
		const size_t n = size_t(1) << lay.vars[i];
		CYBOZU_TEST_EQUAL(lay.offset[i] % n, size_t(0));
		slot[i].resize(n);
		for (size_t j = 0; j < n; j++) {
			setRand(slot[i][j]);
			CYBOZU_TEST_ASSERT(!used[lay.offset[i] + j]);
			used[lay.offset[i] + j] = true;
		}
		lay.set(poly, i, slot[i].data(), n);
	}
	// two claims on the slot 1 and one on the others
	typename P::Claims claims;
	for (size_t i = 0; i < slot.size(); i++) {
		for (int k = 0; k < (i == 1 ? 2 : 1); k++) {
			std::vector<F> r(lay.vars[i]);
			for (size_t j = 0; j < r.size(); j++) setRand(r[j]);
			claims.push_back(C(i, r, MultilinearPoly<F>(slot[i]).evaluate(r)));
		}
	}
	P proof;
	std::vector<F> rho, rho2;
	{
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(proof.prove(rho, lay, claims, poly, T));
	}
	CYBOZU_TEST_EQUAL(rho.size(), lay.numVars);
	CYBOZU_TEST_EQUAL(proof.eval, MultilinearPoly<F>(poly).evaluate(rho));
	{
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(proof.verify(rho2, lay, claims, T));
	}
	CYBOZU_TEST_ASSERT(rho == rho2);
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
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(p2.verify(rho2, lay, claims, T));
	}
	// each claim is bound
	for (size_t i = 0; i < claims.size(); i++) {
		typename P::Claims bad = claims;
		bad[i].value += 1;
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T));
		if (!claims[i].point.empty()) {
			bad = claims;
			bad[i].point[0] += 1;
			Transcript<F> T2("packed");
			CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T2));
		}
	}
	// another slot of the same size
	{
		typename P::Claims bad = claims;
		bad[0].slot = 5;
		bad[0].point.resize(1);
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T));
		bad = claims;
		CYBOZU_TEST_EQUAL(bad[4].slot, size_t(3));
		bad[4].slot = 6;
		Transcript<F> T2("packed");
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T2));
	}
	{
		P bad = proof;
		bad.eval += 1;
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(!bad.verify(rho2, lay, claims, T));
	}
	// a wrong claim : the prover runs and the verifier rejects
	{
		typename P::Claims bad = claims;
		bad[2].value += 1;
		P p2;
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(p2.prove(rho, lay, bad, poly, T));
		Transcript<F> T2("packed");
		CYBOZU_TEST_ASSERT(!p2.verify(rho2, lay, bad, T2));
	}
	// wrong shapes
	{
		typename P::Claims bad = claims;
		bad[0].point.push_back(F(1));
		P p2;
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(!p2.prove(rho, lay, bad, poly, T));
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T));
		bad = claims;
		bad[0].slot = 100;
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T));
		bad.clear();
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, lay, bad, T));
	}
}

CYBOZU_TEST_AUTO(packed)
{
	testPacked<mcl::Fr>();
	testPacked<mcl::Fp>();
}

struct LayerDef {
	size_t numOut;
	bool relu;
};

/*
	a model of the layers numIn -> def[0].numOut -> ... with random weights of wb bits.
	shift = wb + log2ceil(numIn of the layer) + 1, so that |W x| < 2^(shift + bits - 2) for the inputs of bits bits
*/
template<class F>
void makeModel(MLPModel<F>& model, MLPWeights& weights, size_t numIn, const LayerDef *def, size_t n, uint32_t bits, uint32_t wb)
{
	model = MLPModel<F>();
	weights = MLPWeights();
	size_t in = numIn;
	for (size_t l = 0; l < n; l++) {
		const uint32_t shift = wb + uint32_t(log2ceil(in)) + 1;
		CYBOZU_TEST_ASSERT(model.addLayer(def[l].numOut, in, shift, def[l].relu, bits));
		std::vector<int64_t> W(def[l].numOut * in), bias(def[l].numOut);
		for (size_t i = 0; i < W.size(); i++) W[i] = randSigned(wb);
		for (size_t i = 0; i < bias.size(); i++) bias[i] = randSigned(shift + bits - 2);
		weights.W.push_back(W);
		weights.bias.push_back(bias);
		in = def[l].numOut;
	}
	CYBOZU_TEST_ASSERT(model.finalize());
}

template<class MA, class G, class F>
void testMLP(const char *name, const CommitmentKey<G>& ck, size_t numIn, const LayerDef *def, size_t n, uint32_t bits, uint32_t wb, bool timing = false)
{
	typedef typename MA::Proof Proof;
	typename MA::ProverKey pk;
	typename MA::VerifierKey vk;
	CYBOZU_TEST_ASSERT(MA::setup(pk, vk, ck));
	MLPModel<F> model;
	MLPWeights weights;
	makeModel(model, weights, numIn, def, n, bits, wb);
	CYBOZU_TEST_ASSERT(model.keySize() <= ck.size());
	typename MA::ProverModel pm;
	double tm = now();
	CYBOZU_TEST_ASSERT(MA::setupModel(pm, ck, model, weights));
	const double tSetup = now() - tm;
	std::vector<int64_t> input(numIn), output, expect;
	for (size_t i = 0; i < numIn; i++) input[i] = randSigned(bits);
	CYBOZU_TEST_ASSERT(MA::eval(expect, model, weights, input));
	Proof proof;
	tm = now();
	CYBOZU_TEST_ASSERT(MA::prove(proof, output, ck, pk, model, pm, input));
	const double tProve = now() - tm;
	CYBOZU_TEST_ASSERT(output == expect);
	CYBOZU_TEST_EQUAL(output.size(), model.numOut());
	tm = now();
	CYBOZU_TEST_ASSERT(MA::verify(proof, vk, ck, model, pm.comm, input, output));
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
		CYBOZU_TEST_ASSERT(MA::verify(p2, vk, ck, model, pm.comm, input, output));
		Proof p3;
		local::Reader rd2(buf.data(), buf.size() - 1);
		p3.load(rd2);
		CYBOZU_TEST_ASSERT(!rd2.ok);
	}
	if (timing) {
		printf("%s : %zu layers, model 2^%zu, witness 2^%zu : commit model %.1f msec prove %.1f msec verify %.2f msec proof %zu bytes (%zu threads)\n", name, n, model.layModel.numVars, model.layWit.numVars, tSetup, tProve, tVerify, buf.size(), getNumThreads());
		return;
	}
	// another input or output
	for (size_t i = 0; i < numIn; i += numIn - 1) {
		std::vector<int64_t> bad = input;
		bad[i]++;
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, model, pm.comm, bad, output));
	}
	for (size_t i = 0; i < output.size(); i += output.size() - 1) {
		std::vector<int64_t> bad = output;
		bad[i]++;
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, model, pm.comm, input, bad));
	}
	{
		std::vector<int64_t> bad = output;
		bad.pop_back();
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, model, pm.comm, input, bad));
	}
	// another model
	{
		G bad = pm.comm;
		bad += ck.gen[0];
		CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, model, bad, input, output));
		for (size_t l = 0; l < n; l++) {
			MLPModel<F> m2 = model;
			const DenseLayer<F> L = m2.layers[l];
			CYBOZU_TEST_ASSERT(m2.layers[l].init(L.numOut, L.numIn, L.shift, !L.relu, L.bits));
			CYBOZU_TEST_ASSERT(m2.finalize());
			CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, m2, pm.comm, input, output));
			CYBOZU_TEST_ASSERT(m2.layers[l].init(L.numOut, L.numIn, L.shift + 1, L.relu, L.bits));
			CYBOZU_TEST_ASSERT(m2.finalize());
			CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, m2, pm.comm, input, output));
		}
	}
	// the parts of the proof are bound
	{
		Proof bad = proof;
		bad.commWit += ck.gen[0];
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.logup.evalM += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t c = 0; c < 3; c++) {
			bad = proof;
			bad.logup.evalW[c] += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.openModel.eval += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.openWit.eval += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t l = 0; l < n; l++) {
			bad = proof;
			bad.layer[l].evalQ += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.layer[l].evalOut += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.layer[l].evalBias += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.layer[l].mm.evalA += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.layer[l].mm.evalB += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.layer[l].evalLo[0] += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.layer.pop_back();
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		if (n > 1) {
			bad = proof;
			std::swap(bad.layer[0], bad.layer[1]);
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
	}
	// a prover with other weights than the committed ones : the output of the proof is that of the other weights, and the verifier rejects
	{
		typename MA::ProverModel pm2 = pm;
		// a change which moves the output : the bias of the last layer by 2^shift
		pm2.weights.bias[n - 1][0] += (int64_t(1) << model.layers[n - 1].shift) * (expect[0] > 0 ? -1 : 1);
		std::vector<int64_t> out2;
		Proof p2;
		CYBOZU_TEST_ASSERT(MA::prove(p2, out2, ck, pk, model, pm2, input));
		CYBOZU_TEST_ASSERT(out2 != output);
		CYBOZU_TEST_ASSERT(!MA::verify(p2, vk, ck, model, pm.comm, input, out2));
		// a weight of the first layer
		pm2 = pm;
		pm2.weights.W[0][0] += 1;
		CYBOZU_TEST_ASSERT(MA::prove(p2, out2, ck, pk, model, pm2, input));
		if (input[0] != 0) CYBOZU_TEST_ASSERT(!MA::verify(p2, vk, ck, model, pm.comm, input, out2));
	}
	// wrong sizes or a too short key
	{
		Proof p2;
		std::vector<int64_t> out2, bad = input;
		bad.push_back(0);
		CYBOZU_TEST_ASSERT(!MA::prove(p2, out2, ck, pk, model, pm, bad));
		bad = input;
		bad[0] = int64_t(1) << 60;
		CYBOZU_TEST_ASSERT(!MA::prove(p2, out2, ck, pk, model, pm, bad));
		CommitmentKey<G> small = ck;
		small.gen.resize(model.keySize() - 1);
		CYBOZU_TEST_ASSERT(!MA::prove(p2, out2, ck, pk, model, pm, bad));
		CYBOZU_TEST_ASSERT(!MA::prove(p2, out2, small, pk, model, pm, input));
	}
}

template<class MA, class G, class F>
void testAll(const char *name, const CommitmentKey<G>& ck)
{
	{
		const LayerDef def[] = { { 3, false } };
		testMLP<MA, G, F>(name, ck, 5, def, 1, 4, 3);
	}
	{
		const LayerDef def[] = { { 6, true }, { 3, false } };
		testMLP<MA, G, F>(name, ck, 5, def, 2, 4, 3);
	}
	{
		const LayerDef def[] = { { 8, true }, { 5, true }, { 4, true }, { 2, false } };
		testMLP<MA, G, F>(name, ck, 7, def, 4, 5, 4);
	}
}

CYBOZU_TEST_AUTO(model)
{
	typedef mcl::Fr F;
	MLPModel<F> model;
	CYBOZU_TEST_ASSERT(!model.finalize());
	CYBOZU_TEST_ASSERT(!model.isValid());
	CYBOZU_TEST_ASSERT(model.addLayer(4, 3, 5, true));
	CYBOZU_TEST_ASSERT(!model.addLayer(2, 3, 5, false));
	CYBOZU_TEST_ASSERT(!model.addLayer(2, 4, 5, false, 8)); // another bits
	CYBOZU_TEST_ASSERT(model.addLayer(2, 4, 5, false));
	CYBOZU_TEST_ASSERT(!model.isValid());
	CYBOZU_TEST_ASSERT(model.finalize());
	CYBOZU_TEST_ASSERT(model.isValid());
	CYBOZU_TEST_EQUAL(model.numIn(), size_t(3));
	CYBOZU_TEST_EQUAL(model.numOut(), size_t(2));
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("mlp", 1024);
		testAll<MLPArgumentT<BnEngine>, mcl::G1, mcl::Fr>("IPA", ck);
	}
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("mlp", 1024);
		const LayerDef def[] = { { 6, true }, { 3, false } };
		testMLP<MLPArgumentT<GrumpkinEngine>, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 5, def, 2, 4, 3);
	}
}

template<class HK>
void testKZG(const char *name)
{
	const size_t size = 1024;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "mlp"));
	testAll<MLPArgumentT<BnEngine, HK>, mcl::G1, mcl::Fr>(name, ck);
}

CYBOZU_TEST_AUTO(argumentHyperKZG)
{
	testKZG<HyperKZGc2<BnEngine> >("HyperKZGc2");
	testKZG<HyperKZGc1<BnEngine> >("HyperKZGc1");
}

// 12 bits : 64 -> 32 -> 10
CYBOZU_TEST_AUTO(bits12)
{
	const size_t size = size_t(1) << 16;
	KZGSRS srs;
	srs.setupInsecure(size);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, size, "mlp"));
	typedef MLPArgumentT<BnEngine, HyperKZG<BnEngine> > MA;
	const LayerDef def[] = { { 32, true }, { 10, false } };
	testMLP<MA, mcl::G1, mcl::Fr>("HyperKZG", ck, 64, def, 2, 12, 12, true);
	testMLP<MA, mcl::G1, mcl::Fr>("HyperKZG", ck, 64, def, 2, 12, 12);
}
