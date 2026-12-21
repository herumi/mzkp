#include <mzkp/mzkp.hpp>
#include <mzkp/spartan/mlp.hpp>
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

/*
	testPacked and testPackedMulti check only the reductions, so the transcripts do not absorb the layouts and the claims.
	A caller must absorb them before prove / verify (see the comment before PackedOpenProof in packed.hpp).
*/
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
	// a broken layout: the offset of a slot with a claim must be aligned and in the table, and vars <= numVars
	{
		const size_t s = claims[0].slot;
		const size_t n = size_t(1) << lay.vars[s];
		CYBOZU_TEST_ASSERT(lay.isValidSlot(s));
		const size_t tbl[] = { lay.offset[s] + 1, lay.offset[s] + n - 1, lay.offset[s] + lay.size(), lay.size() };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
			if (tbl[i] == lay.offset[s]) continue; // a slot of one element
			PackedLayout bad = lay;
			bad.offset[s] = tbl[i];
			CYBOZU_TEST_ASSERT(!bad.isValidSlot(s));
			Transcript<F> T("packed");
			CYBOZU_TEST_ASSERT(!proof.verify(rho2, bad, claims, T));
		}
		PackedLayout bad = lay;
		bad.vars[s] = lay.numVars + 1;
		typename P::Claims c2 = claims;
		c2[0].point.resize(bad.vars[s]);
		Transcript<F> T("packed");
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, bad, c2, T));
		bad = lay;
		bad.numVars = sizeof(size_t) * 8;
		CYBOZU_TEST_ASSERT(!bad.isValidSlot(s));
		bad = lay;
		bad.offset.pop_back();
		CYBOZU_TEST_ASSERT(!bad.isValidSlot(s));
	}
}

// the claims of several packed polynomials of the different sizes are reduced to the evaluations at one point
template<class F>
void testPackedMulti(size_t numPoly)
{
	typedef PackedOpenMulti<F> P;
	typedef PackedClaim<F> C;
	const size_t varsTbl[3][4] = { { 2, 3, 0, 1 }, { 5, 4, 5, 2 }, { 0, 1, 0, 0 } };
	std::vector<PackedLayout> lay(numPoly);
	std::vector<std::vector<F> > poly(numPoly);
	std::vector<typename P::Claims> claims(numPoly);
	size_t n = 0;
	for (size_t i = 0; i < numPoly; i++) {
		for (size_t j = 0; j < 4; j++) lay[i].add(varsTbl[i][j]);
		CYBOZU_TEST_ASSERT(lay[i].finalize());
		n = (std::max)(n, lay[i].numVars);
		poly[i].resize(lay[i].size());
		for (size_t j = 0; j < poly[i].size(); j++) setRand(poly[i][j]);
		for (size_t j = 0; j < 4; j++) {
			for (int k = 0; k < (j == 1 ? 2 : 1); k++) {
				std::vector<F> r(lay[i].vars[j]);
				for (size_t t = 0; t < r.size(); t++) setRand(r[t]);
				const std::vector<F> slot(poly[i].begin() + lay[i].offset[j], poly[i].begin() + lay[i].offset[j] + (size_t(1) << lay[i].vars[j]));
				claims[i].push_back(C(j, r, MultilinearPoly<F>(slot).evaluate(r)));
			}
		}
	}
	std::vector<const PackedLayout*> pl;
	std::vector<const std::vector<F>*> pp;
	for (size_t i = 0; i < numPoly; i++) {
		pl.push_back(&lay[i]);
		pp.push_back(&poly[i]);
	}
	P proof;
	std::vector<F> rho, rho2;
	{
		Transcript<F> T("multi");
		CYBOZU_TEST_ASSERT(proof.prove(rho, pl, claims, pp, T));
	}
	CYBOZU_TEST_EQUAL(rho.size(), n);
	CYBOZU_TEST_EQUAL(proof.evals.size(), numPoly);
	// the evaluations of the tables padded by zeros
	for (size_t i = 0; i < numPoly; i++) {
		std::vector<F> t(size_t(1) << n);
		for (size_t j = 0; j < t.size(); j++) t[j].clear();
		for (size_t j = 0; j < poly[i].size(); j++) t[j] = poly[i][j];
		CYBOZU_TEST_EQUAL(proof.evals[i], MultilinearPoly<F>(t).evaluate(rho));
	}
	{
		Transcript<F> T("multi");
		CYBOZU_TEST_ASSERT(proof.verify(rho2, pl, claims, T));
	}
	CYBOZU_TEST_ASSERT(rho == rho2);
	// each claim and each evaluation are bound
	for (size_t i = 0; i < numPoly; i++) {
		for (size_t k = 0; k < claims[i].size(); k++) {
			std::vector<typename P::Claims> bad = claims;
			bad[i][k].value += 1;
			Transcript<F> T("multi");
			CYBOZU_TEST_ASSERT(!proof.verify(rho2, pl, bad, T));
			if (!claims[i][k].point.empty()) {
				bad = claims;
				bad[i][k].point[0] += 1;
				Transcript<F> T2("multi");
				CYBOZU_TEST_ASSERT(!proof.verify(rho2, pl, bad, T2));
			}
		}
		P bad = proof;
		bad.evals[i] += 1;
		Transcript<F> T("multi");
		CYBOZU_TEST_ASSERT(!bad.verify(rho2, pl, claims, T));
	}
	// a claim moved to another polynomial
	if (numPoly > 1) {
		std::vector<typename P::Claims> bad = claims;
		std::swap(bad[0], bad[1]);
		Transcript<F> T("multi");
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, pl, bad, T));
	}
	// a wrong claim : the prover runs and the verifier rejects
	{
		std::vector<typename P::Claims> bad = claims;
		bad[numPoly - 1][0].value += 1;
		P p2;
		Transcript<F> T("multi");
		CYBOZU_TEST_ASSERT(p2.prove(rho, pl, bad, pp, T));
		Transcript<F> T2("multi");
		CYBOZU_TEST_ASSERT(!p2.verify(rho2, pl, bad, T2));
	}
	// wrong shapes
	{
		P bad = proof;
		bad.evals.pop_back();
		Transcript<F> T("multi");
		CYBOZU_TEST_ASSERT(!bad.verify(rho2, pl, claims, T));
		std::vector<typename P::Claims> c2 = claims;
		c2.pop_back();
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, pl, c2, T));
		c2 = claims;
		c2[0].clear();
		CYBOZU_TEST_ASSERT(!proof.verify(rho2, pl, c2, T));
	}
}

CYBOZU_TEST_AUTO(packed)
{
	testPacked<mcl::Fr>();
	testPacked<mcl::Fp>();
	for (size_t n = 1; n <= 3; n++) {
		testPackedMulti<mcl::Fr>(n);
		testPackedMulti<mcl::Fp>(n);
	}
}

/*
	The commitments, the evaluations and the point must be bound to the challenge g of PackedOpening.
	If g does not depend on the commitments, then a prover chooses poly0 = (-g, 0) and poly1 = (1, 0) after g:
	the claims poly0~(0) = 0 and poly1~(0) = 0 are false, but poly0 + g poly1 = 0, so the opening of the combination was accepted.
	This test takes g from the transcript which does not absorb them:
	it is that of the verifier (and the false claims are accepted) if PackedOpening does not absorb them.
*/
CYBOZU_TEST_AUTO(packedOpeningBinding)
{
	typedef mcl::Fr F;
	typedef mcl::G1 G;
	typedef IPA<G> EE;
	typedef PackedOpening<F, G, EE> PO;
	CommitmentKey<G> ck;
	ck.setup("po", 2);
	EE::ProverKey pk;
	EE::VerifierKey vk;
	CYBOZU_TEST_ASSERT(EE::setup(pk, vk, ck));
	const std::vector<F> evals(2, F(0)), rho(1, F(0));
	// the transcript which has the evaluations and the point
	Transcript<F> T0("po");
	T0.absorb("v", evals);
	T0.absorb("r", rho);
	F g;
	{
		Transcript<F> T = T0;
		T.squeeze("og", g);
	}
	std::vector<F> poly0(2), poly1(2);
	poly0[0] = -g;
	poly0[1] = 0;
	poly1[0] = 1;
	poly1[1] = 0;
	std::vector<G> comm(2);
	CYBOZU_TEST_ASSERT(ck.commit(comm[0], poly0, F(0)));
	CYBOZU_TEST_ASSERT(ck.commit(comm[1], poly1, F(0)));
	// the two claims are false
	CYBOZU_TEST_ASSERT(MultilinearPoly<F>(poly0).evaluate(rho) != evals[0]);
	CYBOZU_TEST_ASSERT(MultilinearPoly<F>(poly1).evaluate(rho) != evals[1]);
	const std::vector<const std::vector<F>*> poly = { &poly0, &poly1 };
	EE::Proof ee;
	Transcript<F> tp = T0;
	const bool proved = PO::prove(ee, ck, pk, rho, evals, poly, comm, tp);
	Transcript<F> tv = T0;
	CYBOZU_TEST_ASSERT(!(proved && PO::verify(ee, vk, ck, rho, evals, comm, tv)));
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
		// the layer l with another activation or another shift
		for (size_t l = 0; l < n; l++) {
			for (int mode = 0; mode < 2; mode++) {
				MLPModel<F> m2;
				for (size_t i = 0; i < n; i++) {
					const CNNLayer& L = model.layers[i];
					const bool relu = (i == l && mode == 0) ? !L.relu : L.relu;
					const uint32_t shift = (i == l && mode == 1) ? L.shift + 1 : L.shift;
					CYBOZU_TEST_ASSERT(m2.addLayer(L.out.c, L.in.c, shift, relu, model.bits));
				}
				CYBOZU_TEST_ASSERT(m2.finalize());
				CYBOZU_TEST_ASSERT(!MA::verify(proof, vk, ck, m2, pm.comm, input, output));
			}
		}
	}
	// the parts of the proof are bound
	{
		Proof bad = proof;
		bad.commWit += ck.gen[0];
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.core.logup.evalM += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t c = 0; c < 3; c++) {
			bad = proof;
			bad.core.logup.evalW[c] += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		CYBOZU_TEST_EQUAL(proof.core.open.evals.size(), size_t(2));
		for (size_t i = 0; i < 2; i++) {
			bad = proof;
			bad.core.open.evals[i] += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.core.open.evals.pop_back();
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		bad = proof;
		bad.core.open.sc.polys[0][0] += 1;
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		for (size_t l = 0; l < n; l++) {
			// q, out, bias and the limbs
			CYBOZU_TEST_EQUAL(proof.core.layer[l].ev.size(), 3 + model.layers[l].numLimbs());
			for (size_t i = 0; i < proof.core.layer[l].ev.size(); i++) {
				bad = proof;
				bad.core.layer[l].ev[i] += 1;
				CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			}
			bad = proof;
			bad.core.layer[l].mm.evalA += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
			bad = proof;
			bad.core.layer[l].mm.evalB += 1;
			CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		}
		bad = proof;
		bad.core.layer.pop_back();
		CYBOZU_TEST_ASSERT(!MA::verify(bad, vk, ck, model, pm.comm, input, output));
		if (n > 1) {
			bad = proof;
			std::swap(bad.core.layer[0], bad.core.layer[1]);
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
		bad[0] = int64_t(1) << 50;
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
	// the table does not depend on the activations
	CYBOZU_TEST_EQUAL(model.table[0].size(), size_t(2) << 12);
}

CYBOZU_TEST_AUTO(argumentIPA)
{
	{
		CommitmentKey<mcl::G1> ck;
		ck.setup("mlp", 1024);
		testAll<MLPArgumentT<BnEngine>, mcl::G1, mcl::Fr>("IPA", ck);
	}
#if MCL_USE_GRUMPKIN != 0
	{
		CommitmentKey<mcl::GG> ck;
		ck.setup("mlp", 1024);
		const LayerDef def[] = { { 6, true }, { 3, false } };
		testMLP<MLPArgumentT<GrumpkinEngine>, mcl::GG, mcl::Fp>("IPA Grumpkin", ck, 5, def, 2, 4, 3);
	}
#endif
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
