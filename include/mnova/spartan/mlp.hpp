#pragma once
/**
	@file
	@brief argument for a quantized multilayer perceptron (a chain of the fully connected layers of spartan/dense.hpp)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The statement : output = model(input) for the committed weights and the public input and output.
	- The weights and the biases of all the layers are packed into one polynomial (spartan/packed.hpp), which is committed once (commModel).
	- The prover packs the outputs of the hidden layers, the quotients, the limbs and the multiplicities of the lookups of all the layers
	  into one polynomial and commits it (commWit). The multiplicities do not depend on the challenges, so they are in the same commitment.
	- Each layer runs DenseLayerProof. The output of a hidden layer is the input of the next one, so it has two claims on the same slot.
	  The verifier evaluates the input and the output by itself.
	- The claims are reduced to one claim for each of the two polynomials (PackedOpenProof), so there are two openings.

	It is not zero-knowledge.
*/
#include <mnova/spartan/dense.hpp>
#include <mnova/spartan/packed.hpp>

namespace mnova {

template<class F>
struct MLPModel {
	std::vector<DenseLayer<F> > layers;
	// the slots of the two packed polynomials
	PackedLayout layModel, layWit;
	std::vector<size_t> slotW, slotB; // the model
	std::vector<size_t> slotQ, slotM, slotAct; // the witness. slotAct[l] : the input of the layer l (l >= 1)
	std::vector<std::vector<size_t> > slotLo;

	// numIn must be numOut of the previous layer
	bool addLayer(size_t numOut, size_t numIn, uint32_t shift, bool relu, uint32_t bits = 12)
	{
		if (!layers.empty() && layers.back().numOut != numIn) return false;
		DenseLayer<F> L;
		if (!L.init(numOut, numIn, shift, relu, bits)) return false;
		layers.push_back(L);
		return true;
	}
	// call this after all the layers are added
	bool finalize()
	{
		const size_t n = layers.size();
		if (n == 0) return false;
		layModel = PackedLayout();
		layWit = PackedLayout();
		slotW.resize(n);
		slotB.resize(n);
		slotQ.resize(n);
		slotM.resize(n);
		slotAct.assign(n, 0);
		slotLo.resize(n);
		for (size_t l = 0; l < n; l++) {
			const DenseLayer<F>& L = layers[l];
			slotW[l] = layModel.add(L.outVars() + L.inVars());
			slotB[l] = layModel.add(L.outVars());
			if (l > 0) slotAct[l] = layWit.add(L.inVars());
			slotQ[l] = layWit.add(L.outVars());
			slotLo[l].resize(L.numLimbs());
			for (size_t k = 0; k < L.numLimbs(); k++) slotLo[l][k] = layWit.add(L.outVars());
			slotM[l] = layWit.add(log2ceil(L.table[0].size()));
		}
		return layModel.finalize() && layWit.finalize();
	}
	bool isValid() const { return !layers.empty() && slotW.size() == layers.size() && layModel.numVars > 0 && layWit.numVars > 0; }
	size_t numIn() const { return layers[0].numIn; }
	size_t numOut() const { return layers.back().numOut; }
	// the size of the commitment key
	size_t keySize() const { return std::max(layModel.size(), layWit.size()); }
};

/*
	the weights as integers (W[l] is numOut x numIn of the layer l, row-major)
*/
struct MLPWeights {
	std::vector<std::vector<int64_t> > W, bias;
};

template<class E, class EE = IPA<typename E::Point> >
struct MLPArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef MLPModel<F> Model;
	typedef DenseLayerWitness<F> Witness;
	typedef typename PackedOpenProof<F>::Claims Claims;
	typedef typename EE::ProverKey ProverKey;
	typedef typename EE::VerifierKey VerifierKey;

	// the model of the prover
	struct ProverModel {
		MLPWeights weights;
		std::vector<F> poly; // the packed polynomial of the weights and the biases
		G comm;
	};
	struct Proof {
		G commWit;
		std::vector<DenseLayerProof<F> > ip;
		PackedOpenProof<F> openModel, openWit;
		typename EE::Proof eeModel, eeWit;
		void save(local::Writer& w) const
		{
			w.writeElem(commWit);
			w.writeU64(ip.size());
			for (size_t i = 0; i < ip.size(); i++) ip[i].save(w);
			openModel.save(w);
			openWit.save(w);
			eeModel.save(w);
			eeWit.save(w);
		}
		void load(local::Reader& r)
		{
			r.readElem(commWit);
			size_t n = r.readLen(1);
			if (!r.ok || n > 4096) {
				r.fail();
				return;
			}
			ip.resize(n);
			for (size_t i = 0; i < n; i++) ip[i].load(r);
			openModel.load(r);
			openWit.load(r);
			eeModel.load(r);
			eeWit.load(r);
		}
		size_t getSerializedByteSize() const
		{
			local::Writer w(0, 0);
			save(w);
			return w.pos;
		}
	};
	static bool setup(ProverKey& pk, VerifierKey& vk, const CommitmentKey<G>& ck)
	{
		return EE::setup(pk, vk, ck);
	}
private:
	static bool commitTable(G& comm, const CommitmentKey<G>& ck, const std::vector<F>& v)
	{
		F zero;
		zero.clear();
		return ck.commit(comm, v, zero);
	}
	static void clearTable(std::vector<F>& t, size_t n)
	{
		t.resize(n);
		F *p = t.data();
		parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) p[i].clear();
		});
	}
	static void toField(std::vector<F>& y, const std::vector<int64_t>& v)
	{
		Witness::toField(y, v);
	}
	static void absorbStatement(Transcript<F>& T, const Model& model, const G& commModel, const std::vector<F>& in, const std::vector<F>& out)
	{
		for (size_t l = 0; l < model.layers.size(); l++) {
			const DenseLayer<F>& L = model.layers[l];
			const F v[5] = { F(int64_t(L.numOut)), F(int64_t(L.numIn)), F(int64_t(L.shift)), F(int64_t(L.bits)), F(int64_t(L.relu ? 1 : 0)) };
			T.absorb("layer", v, 5);
		}
		T.absorbPoint("model", commModel);
		T.absorb("in", in);
		T.absorb("out", out);
	}
	// the claims of the layer l after DenseLayerProof
	static void addClaims(Claims& cm, Claims& cw, const Model& model, size_t l, const DenseLayerProof<F>& ip, const std::vector<F>& ri, const std::vector<F>& rj, const std::vector<F>& rt)
	{
		typedef PackedClaim<F> C;
		std::vector<F> rij = ri;
		rij.insert(rij.end(), rj.begin(), rj.end());
		cm.push_back(C(model.slotW[l], rij, ip.mm.evalA));
		cm.push_back(C(model.slotB[l], ri, ip.evalBias));
		cw.push_back(C(model.slotQ[l], ri, ip.evalQ));
		for (size_t k = 0; k < ip.evalLo.size(); k++) cw.push_back(C(model.slotLo[l][k], ri, ip.evalLo[k]));
		cw.push_back(C(model.slotM[l], rt, ip.logup.evalM));
		if (l > 0) cw.push_back(C(model.slotAct[l], rj, ip.mm.evalB));
		if (l + 1 < model.layers.size()) cw.push_back(C(model.slotAct[l + 1], ri, ip.evalOut));
	}
public:
	// pack and commit the weights. return false if the sizes are wrong
	static bool setupModel(ProverModel& pm, const CommitmentKey<G>& ck, const Model& model, const MLPWeights& weights)
	{
		if (!model.isValid()) return false;
		const size_t n = model.layers.size();
		if (weights.W.size() != n || weights.bias.size() != n) return false;
		if (ck.size() < model.keySize()) return false;
		clearTable(pm.poly, model.layModel.size());
		std::vector<F> t;
		for (size_t l = 0; l < n; l++) {
			const DenseLayer<F>& L = model.layers[l];
			if (weights.W[l].size() != L.numOut * L.numIn || weights.bias[l].size() != L.numOut) return false;
			DenseMatrix<F> M;
			M.rows = L.numOut;
			M.cols = L.numIn;
			toField(M.v, weights.W[l]);
			local::PoolGuard<F> gt(t);
			M.getTable(t);
			model.layModel.set(pm.poly, model.slotW[l], t.data(), t.size());
			std::vector<F> b;
			toField(b, weights.bias[l]);
			model.layModel.set(pm.poly, model.slotB[l], b.data(), b.size());
		}
		pm.weights = weights;
		return commitTable(pm.comm, ck, pm.poly);
	}
	// output = model(input) without the proof. return false if a value is out of the range
	static bool eval(std::vector<int64_t>& output, const Model& model, const MLPWeights& weights, const std::vector<int64_t>& input)
	{
		if (!model.isValid() || weights.W.size() != model.layers.size() || weights.bias.size() != model.layers.size()) return false;
		std::vector<int64_t> x = input, out, q;
		std::vector<std::vector<int64_t> > lo;
		for (size_t l = 0; l < model.layers.size(); l++) {
			if (!model.layers[l].eval(out, q, lo, weights.W[l], weights.bias[l], x)) return false;
			x.swap(out);
		}
		output.swap(x);
		return true;
	}
	/*
		prover : output = model(input) is computed.
		return false if the sizes are wrong or a value is out of the range of a layer
	*/
	static bool prove(Proof& proof, std::vector<int64_t>& output, const CommitmentKey<G>& ck, const ProverKey& pk, const Model& model, const ProverModel& pm, const std::vector<int64_t>& input)
	{
		if (!model.isValid()) return false;
		const size_t n = model.layers.size();
		if (pm.weights.W.size() != n || pm.weights.bias.size() != n || pm.poly.size() != model.layModel.size()) return false;
		if (input.size() != model.numIn() || ck.size() < model.keySize()) return false;
		// the witnesses of the layers and the packed polynomial
		std::vector<Witness> w(n);
		std::vector<std::vector<F> > m(n);
		std::vector<F> polyWit;
		clearTable(polyWit, model.layWit.size());
		for (size_t l = 0; l < n; l++) {
			const DenseLayer<F>& L = model.layers[l];
			if (!w[l].set(L, pm.weights.W[l], pm.weights.bias[l], l == 0 ? input : w[l - 1].outInt)) return false;
			if (!DenseLayerProof<F>::makeMultiplicities(m[l], L, w[l])) return false;
			if (l > 0) model.layWit.set(polyWit, model.slotAct[l], w[l].x.data(), w[l].x.size());
			model.layWit.set(polyWit, model.slotQ[l], w[l].q.data(), w[l].q.size());
			for (size_t k = 0; k < L.numLimbs(); k++) model.layWit.set(polyWit, model.slotLo[l][k], w[l].lo[k].data(), w[l].lo[k].size());
			model.layWit.set(polyWit, model.slotM[l], m[l].data(), m[l].size());
		}
		output = w[n - 1].outInt;
		if (!commitTable(proof.commWit, ck, polyWit)) return false;
		Transcript<F> T("MLPArgument");
		absorbStatement(T, model, pm.comm, w[0].x, w[n - 1].out);
		T.absorbPoint("wit", proof.commWit);
		proof.ip.clear();
		proof.ip.resize(n);
		Claims cm, cw;
		for (size_t l = 0; l < n; l++) {
			std::vector<F> ri, rj, rt;
			if (!proof.ip[l].prove(ri, rj, rt, model.layers[l], w[l], m[l], T)) return false;
			addClaims(cm, cw, model, l, proof.ip[l], ri, rj, rt);
		}
		std::vector<F> rho;
		if (!proof.openWit.prove(rho, model.layWit, cw, polyWit, T)) return false;
		if (!EE::prove(proof.eeWit, ck, pk, T, proof.commWit, polyWit, rho, proof.openWit.eval)) return false;
		if (!proof.openModel.prove(rho, model.layModel, cm, pm.poly, T)) return false;
		return EE::prove(proof.eeModel, ck, pk, T, pm.comm, pm.poly, rho, proof.openModel.eval);
	}
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const Model& model, const G& commModel, const std::vector<int64_t>& input, const std::vector<int64_t>& output)
	{
		if (!model.isValid()) return false;
		const size_t n = model.layers.size();
		if (proof.ip.size() != n || input.size() != model.numIn() || output.size() != model.numOut()) return false;
		if (!commModel.isValid() || !proof.commWit.isValid()) return false;
		std::vector<F> in, out;
		toField(in, input);
		toField(out, output);
		Transcript<F> T("MLPArgument");
		absorbStatement(T, model, commModel, in, out);
		T.absorbPoint("wit", proof.commWit);
		Claims cm, cw;
		for (size_t l = 0; l < n; l++) {
			std::vector<F> ri, rj, rt;
			if (!proof.ip[l].verify(ri, rj, rt, model.layers[l], T)) return false;
			// the public input and output
			if (l == 0 && proof.ip[l].mm.evalB != LogUpProof<F>::evalPadded(in, rj)) return false;
			if (l == n - 1 && proof.ip[l].evalOut != LogUpProof<F>::evalPadded(out, ri)) return false;
			addClaims(cm, cw, model, l, proof.ip[l], ri, rj, rt);
		}
		std::vector<F> rho;
		if (!proof.openWit.verify(rho, model.layWit, cw, T)) return false;
		if (!EE::verify(vk, ck, T, proof.commWit, rho, proof.openWit.eval, proof.eeWit)) return false;
		if (!proof.openModel.verify(rho, model.layModel, cm, T)) return false;
		return EE::verify(vk, ck, T, commModel, rho, proof.openModel.eval, proof.eeModel);
	}
};

} // mnova
