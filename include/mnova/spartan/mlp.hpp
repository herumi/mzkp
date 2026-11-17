#pragma once
/**
	@file
	@brief argument for a quantized multilayer perceptron (a chain of the fully connected layers of spartan/dense.hpp)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The statement : output = model(input) for the committed weights and the public input and output.
	The layers are those of DenseLayer (z = W x + bias, q = floor(z / 2^shift), out = act(q)) with the same `bits`.
	- The weights and the biases of all the layers are packed into one polynomial (spartan/packed.hpp), which is committed once (commModel).
	- The prover packs the outputs of the hidden layers, the quotients, the limbs of all the layers and the multiplicities of the lookup
	  into one polynomial and commits it (commWit). The multiplicities do not depend on the challenges, so they are in the same commitment.
	- One lookup for the whole model. The table has a tag column :
	    (0, h, max(h, 0)) and (1, l, 0) for the 2^bits values of h and l, and (2, h, h) if there is a layer without ReLU.
	  The witness of the lookup is the blocks of all the layers placed by a PackedLayout :
	    (act tag, q, out), (1, lo_k, 0) for each limb, and (1, 2^(bits - w) lo_k, 0) for the last limb if it has w < bits bits
	    (lo_k < 2^w iff lo_k and 2^(bits - w) lo_k are less than 2^bits).
	  All the paddings are (tag, 0, 0) or (0, 0, 0), which are in the table.
	  The lookup returns one point rw, and the claim of a column at rw is the sum of the claims of the blocks at the last elements of rw
	  with the weights PackedLayout::prefixWeight. So ri of the layer l is the last outVars elements of rw.
	- Each layer runs the sum-check of the product at ri. The output of a hidden layer is the input of the next one,
	  so it has two claims on the same slot. The verifier evaluates the input and the output by itself.
	- The claims are reduced to one claim for each of the two polynomials (PackedOpenProof), so there are two openings.

	It is not zero-knowledge.
*/
#include <mnova/spartan/dense.hpp>
#include <mnova/spartan/packed.hpp>

namespace mnova {

template<class F>
struct MLPModel {
	typedef std::vector<std::vector<F> > Cols;
	enum {
		TagRelu = 0,
		TagRange = 1,
		TagIdentity = 2
	};
	std::vector<DenseLayer<F> > layers;
	uint32_t bits;
	Cols table; // (tag, value, act)
	// the slots of the two packed polynomials
	PackedLayout layModel, layWit;
	std::vector<size_t> slotW, slotB; // the model
	std::vector<size_t> slotQ, slotAct; // the witness. slotAct[l] : the input of the layer l (l >= 1)
	std::vector<std::vector<size_t> > slotLo;
	size_t slotM;
	// the blocks of the witness of the lookup
	PackedLayout layLook;
	std::vector<size_t> blkAct;
	std::vector<std::vector<size_t> > blkLo;
	std::vector<size_t> blkScaled; // the block of 2^(bits - w) lo_k of the last limb (valid if scaleBits[l] > 0)
	std::vector<uint32_t> scaleBits; // bits - w, or 0 if there is no short limb

	MLPModel() : bits(0), slotM(0) {}
	// numIn must be numOut of the previous layer, and bits must be the same
	bool addLayer(size_t numOut, size_t numIn, uint32_t shift, bool relu, uint32_t bits_ = 12)
	{
		if (!layers.empty() && (layers.back().numOut != numIn || layers.back().bits != bits_)) return false;
		DenseLayer<F> L;
		if (!L.init(numOut, numIn, shift, relu, bits_)) return false;
		layers.push_back(L);
		table.clear();
		return true;
	}
	int actTag(size_t l) const { return layers[l].relu ? TagRelu : TagIdentity; }
	// call this after all the layers are added
	bool finalize()
	{
		const size_t n = layers.size();
		table.clear();
		if (n == 0) return false;
		bits = layers[0].bits;
		bool hasIdentity = false;
		for (size_t l = 0; l < n; l++) {
			if (layers[l].bits != bits || (l > 0 && layers[l].numIn != layers[l - 1].numOut)) return false;
			if (!layers[l].relu) hasIdentity = true;
		}
		layModel = PackedLayout();
		layWit = PackedLayout();
		layLook = PackedLayout();
		slotW.resize(n);
		slotB.resize(n);
		slotQ.resize(n);
		slotAct.assign(n, 0);
		slotLo.resize(n);
		blkAct.resize(n);
		blkLo.resize(n);
		blkScaled.assign(n, 0);
		scaleBits.assign(n, 0);
		const size_t N = size_t(1) << bits;
		const size_t tableSize = (hasIdentity ? 3 : 2) * N;
		for (size_t l = 0; l < n; l++) {
			const DenseLayer<F>& L = layers[l];
			const size_t ka = L.outVars();
			slotW[l] = layModel.add(ka + L.inVars());
			slotB[l] = layModel.add(ka);
			if (l > 0) slotAct[l] = layWit.add(L.inVars());
			slotQ[l] = layWit.add(ka);
			blkAct[l] = layLook.add(ka);
			slotLo[l].resize(L.numLimbs());
			blkLo[l].resize(L.numLimbs());
			for (size_t k = 0; k < L.numLimbs(); k++) {
				slotLo[l][k] = layWit.add(ka);
				blkLo[l][k] = layLook.add(ka);
			}
			if (L.numLimbs() > 0 && L.limbBits.back() != bits) {
				scaleBits[l] = bits - L.limbBits.back();
				blkScaled[l] = layLook.add(ka);
			}
		}
		slotM = layWit.add(log2ceil(tableSize));
		if (!layModel.finalize() || !layWit.finalize() || !layLook.finalize()) return false;
		const int64_t half = int64_t(1) << (bits - 1);
		table.assign(3, std::vector<F>(tableSize));
		for (size_t h = 0; h < N; h++) {
			const int64_t q = int64_t(h) - half;
			table[0][h].clear();
			table[1][h] = F(q);
			table[2][h] = F(std::max<int64_t>(q, 0));
			table[0][N + h] = F(int64_t(TagRange));
			table[1][N + h] = F(int64_t(h));
			table[2][N + h].clear();
			if (hasIdentity) {
				table[0][2 * N + h] = F(int64_t(TagIdentity));
				table[1][2 * N + h] = F(q);
				table[2][2 * N + h] = F(q);
			}
		}
		return true;
	}
	bool isValid() const { return !layers.empty() && table.size() == 3; }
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

/*
	the part of a layer of the proof : the claims at ri and the sum-check of the product
	  q~(ri) = evalQ, lo_k~(ri) = evalLo[k], out~(ri) = evalOut, bias~(ri) = evalBias, W~(ri, rj) = mm.evalA, x~(rj) = mm.evalB
*/
template<class F>
struct MLPLayerProof {
	F evalQ, evalOut, evalBias;
	std::vector<F> evalLo;
	MatMulProof<F> mm;
	void save(local::Writer& w) const
	{
		w.writeElem(evalQ);
		w.writeElem(evalOut);
		w.writeElem(evalBias);
		w.writeVec(evalLo);
		mm.save(w);
	}
	void load(local::Reader& r)
	{
		r.readElem(evalQ);
		r.readElem(evalOut);
		r.readElem(evalBias);
		r.readVec(evalLo);
		mm.load(r);
	}
	void absorb(Transcript<F>& T) const
	{
		const F v[3] = { evalQ, evalOut, evalBias };
		T.absorb("y", v, 3);
		T.absorb("y", evalLo);
	}
	// the claim of (W x)~(ri) = 2^shift q~(ri) + sum_k 2^(bits k) lo_k~(ri) - bias~(ri)
	F claimOfProduct(const DenseLayer<F>& L) const
	{
		F c = evalQ;
		for (uint32_t i = 0; i < L.shift; i++) c += c;
		F pw = 1;
		for (size_t k = 0; k < evalLo.size(); k++) {
			c += evalLo[k] * pw;
			for (uint32_t i = 0; i < L.bits; i++) pw += pw;
		}
		c -= evalBias;
		return c;
	}
};

template<class E, class EE = IPA<typename E::Point> >
struct MLPArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef MLPModel<F> Model;
	typedef DenseLayerWitness<F> Witness;
	typedef typename LogUpProof<F>::Cols Cols;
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
		LogUpProof<F> logup;
		std::vector<MLPLayerProof<F> > layer;
		PackedOpenProof<F> openModel, openWit;
		typename EE::Proof eeModel, eeWit;
		void save(local::Writer& w) const
		{
			w.writeElem(commWit);
			logup.save(w);
			w.writeU64(layer.size());
			for (size_t i = 0; i < layer.size(); i++) layer[i].save(w);
			openModel.save(w);
			openWit.save(w);
			eeModel.save(w);
			eeWit.save(w);
		}
		void load(local::Reader& r)
		{
			r.readElem(commWit);
			logup.load(r);
			size_t n = r.readLen(1);
			if (!r.ok || n > 4096) {
				r.fail();
				return;
			}
			layer.resize(n);
			for (size_t i = 0; i < n; i++) layer[i].load(r);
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
	// the last k elements of rw
	static std::vector<F> suffix(const std::vector<F>& rw, size_t k)
	{
		return std::vector<F>(rw.end() - k, rw.end());
	}
	// the witness of the lookup
	static void makeLookupWitness(Cols& wc, const Model& model, const std::vector<Witness>& w)
	{
		const PackedLayout& lay = model.layLook;
		wc.resize(3);
		for (size_t c = 0; c < 3; c++) {
			wc[c].resize(lay.size());
			for (size_t i = 0; i < wc[c].size(); i++) wc[c][i].clear();
		}
		const F tagRange = F(int64_t(Model::TagRange));
		for (size_t l = 0; l < model.layers.size(); l++) {
			const DenseLayer<F>& L = model.layers[l];
			const size_t a = L.numOut;
			const size_t P = size_t(1) << L.outVars();
			{
				const size_t off = lay.offset[model.blkAct[l]];
				if (!L.relu) {
					const F tag = F(int64_t(Model::TagIdentity));
					for (size_t i = 0; i < P; i++) wc[0][off + i] = tag;
				}
				for (size_t i = 0; i < a; i++) {
					wc[1][off + i] = w[l].q[i];
					wc[2][off + i] = w[l].out[i];
				}
			}
			for (size_t k = 0; k < L.numLimbs(); k++) {
				const size_t off = lay.offset[model.blkLo[l][k]];
				for (size_t i = 0; i < P; i++) wc[0][off + i] = tagRange;
				for (size_t i = 0; i < a; i++) wc[1][off + i] = w[l].lo[k][i];
			}
			if (model.scaleBits[l] > 0) {
				const size_t off = lay.offset[model.blkScaled[l]];
				const F s = F(int64_t(1) << model.scaleBits[l]);
				const std::vector<F>& lo = w[l].lo.back();
				for (size_t i = 0; i < P; i++) wc[0][off + i] = tagRange;
				for (size_t i = 0; i < a; i++) F::mul(wc[1][off + i], lo[i], s);
			}
		}
	}
	// the values of the three columns of the witness of the lookup at rw from the claims of the layers
	static void columnsAt(F col[3], const Model& model, const std::vector<MLPLayerProof<F> >& layer, const std::vector<F>& rw)
	{
		const PackedLayout& lay = model.layLook;
		for (int c = 0; c < 3; c++) col[c].clear();
		const F tagRange = F(int64_t(Model::TagRange));
		for (size_t l = 0; l < model.layers.size(); l++) {
			const MLPLayerProof<F>& p = layer[l];
			F wt = lay.prefixWeight(model.blkAct[l], rw);
			col[0] += wt * F(int64_t(model.actTag(l)));
			col[1] += wt * p.evalQ;
			col[2] += wt * p.evalOut;
			for (size_t k = 0; k < p.evalLo.size(); k++) {
				wt = lay.prefixWeight(model.blkLo[l][k], rw);
				col[0] += wt * tagRange;
				col[1] += wt * p.evalLo[k];
			}
			if (model.scaleBits[l] > 0) {
				wt = lay.prefixWeight(model.blkScaled[l], rw);
				col[0] += wt * tagRange;
				col[1] += wt * p.evalLo.back() * F(int64_t(1) << model.scaleBits[l]);
			}
		}
	}
	// the claims of the layer l
	static void addClaims(Claims& cm, Claims& cw, const Model& model, size_t l, const MLPLayerProof<F>& p, const std::vector<F>& ri, const std::vector<F>& rj)
	{
		typedef PackedClaim<F> C;
		std::vector<F> rij = ri;
		rij.insert(rij.end(), rj.begin(), rj.end());
		cm.push_back(C(model.slotW[l], rij, p.mm.evalA));
		cm.push_back(C(model.slotB[l], ri, p.evalBias));
		cw.push_back(C(model.slotQ[l], ri, p.evalQ));
		for (size_t k = 0; k < p.evalLo.size(); k++) cw.push_back(C(model.slotLo[l][k], ri, p.evalLo[k]));
		if (l > 0) cw.push_back(C(model.slotAct[l], rj, p.mm.evalB));
		if (l + 1 < model.layers.size()) cw.push_back(C(model.slotAct[l + 1], ri, p.evalOut));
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
		// the witnesses of the layers, the lookup and the packed polynomial
		std::vector<Witness> w(n);
		for (size_t l = 0; l < n; l++) {
			if (!w[l].set(model.layers[l], pm.weights.W[l], pm.weights.bias[l], l == 0 ? input : w[l - 1].outInt)) return false;
		}
		output = w[n - 1].outInt;
		Cols wc;
		makeLookupWitness(wc, model, w);
		std::vector<F> m;
		if (!LogUpProof<F>::computeMultiplicities(m, wc, model.table)) return false;
		std::vector<F> polyWit;
		clearTable(polyWit, model.layWit.size());
		for (size_t l = 0; l < n; l++) {
			if (l > 0) model.layWit.set(polyWit, model.slotAct[l], w[l].x.data(), w[l].x.size());
			model.layWit.set(polyWit, model.slotQ[l], w[l].q.data(), w[l].q.size());
			for (size_t k = 0; k < w[l].lo.size(); k++) model.layWit.set(polyWit, model.slotLo[l][k], w[l].lo[k].data(), w[l].lo[k].size());
		}
		model.layWit.set(polyWit, model.slotM, m.data(), m.size());
		if (!commitTable(proof.commWit, ck, polyWit)) return false;
		Transcript<F> T("MLPArgument");
		absorbStatement(T, model, pm.comm, w[0].x, w[n - 1].out);
		T.absorbPoint("wit", proof.commWit);
		// the lookup
		std::vector<F> rw, rt;
		if (!proof.logup.prove(rw, rt, wc, model.table, m, T)) return false;
		wc.clear();
		// the claims at ri of the layers
		proof.layer.clear();
		proof.layer.resize(n);
		std::vector<std::vector<F> > ri(n);
		for (size_t l = 0; l < n; l++) {
			const size_t a = model.layers[l].numOut;
			MLPLayerProof<F>& p = proof.layer[l];
			ri[l] = suffix(rw, model.layers[l].outVars());
			std::vector<F> e;
			local::PoolGuard<F> ge(e);
			EqPoly<F>::evals(e, ri[l]);
			p.evalQ = local::matDot(w[l].q.data(), e.data(), a);
			p.evalOut = local::matDot(w[l].out.data(), e.data(), a);
			p.evalBias = local::matDot(w[l].bias.data(), e.data(), a);
			p.evalLo.resize(w[l].lo.size());
			for (size_t k = 0; k < w[l].lo.size(); k++) p.evalLo[k] = local::matDot(w[l].lo[k].data(), e.data(), a);
			p.absorb(T);
		}
		// the products
		Claims cm, cw;
		cw.push_back(PackedClaim<F>(model.slotM, rt, proof.logup.evalM));
		for (size_t l = 0; l < n; l++) {
			DenseMatrix<F> X;
			X.rows = model.layers[l].numIn;
			X.cols = 1;
			X.v = w[l].x;
			const std::vector<F> rk;
			std::vector<F> rj;
			F claim;
			if (!proof.layer[l].mm.prove(rj, claim, w[l].W, X, ri[l], rk, T)) return false;
			addClaims(cm, cw, model, l, proof.layer[l], ri[l], rj);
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
		if (proof.layer.size() != n || input.size() != model.numIn() || output.size() != model.numOut()) return false;
		if (!commModel.isValid() || !proof.commWit.isValid() || proof.logup.evalW.size() != 3) return false;
		for (size_t l = 0; l < n; l++) {
			if (proof.layer[l].evalLo.size() != model.layers[l].numLimbs()) return false;
		}
		std::vector<F> in, out;
		toField(in, input);
		toField(out, output);
		Transcript<F> T("MLPArgument");
		absorbStatement(T, model, commModel, in, out);
		T.absorbPoint("wit", proof.commWit);
		std::vector<F> rw, rt;
		if (!proof.logup.verify(rw, rt, model.layLook.size(), model.table, T)) return false;
		if (rw.size() != model.layLook.numVars) return false;
		// the columns of the witness of the lookup are the blocks of the layers
		{
			F col[3];
			columnsAt(col, model, proof.layer, rw);
			for (int c = 0; c < 3; c++) {
				if (proof.logup.evalW[c] != col[c]) return false;
			}
		}
		std::vector<std::vector<F> > ri(n);
		for (size_t l = 0; l < n; l++) {
			ri[l] = suffix(rw, model.layers[l].outVars());
			proof.layer[l].absorb(T);
		}
		// the public output
		if (proof.layer[n - 1].evalOut != LogUpProof<F>::evalPadded(out, ri[n - 1])) return false;
		Claims cm, cw;
		cw.push_back(PackedClaim<F>(model.slotM, rt, proof.logup.evalM));
		for (size_t l = 0; l < n; l++) {
			const MLPLayerProof<F>& p = proof.layer[l];
			std::vector<F> rj;
			if (!p.mm.verify(rj, p.claimOfProduct(model.layers[l]), model.layers[l].inVars(), T)) return false;
			// the public input
			if (l == 0 && p.mm.evalB != LogUpProof<F>::evalPadded(in, rj)) return false;
			addClaims(cm, cw, model, l, p, ri[l], rj);
		}
		std::vector<F> rho;
		if (!proof.openWit.verify(rho, model.layWit, cw, T)) return false;
		if (!EE::verify(vk, ck, T, proof.commWit, rho, proof.openWit.eval, proof.eeWit)) return false;
		if (!proof.openModel.verify(rho, model.layModel, cm, T)) return false;
		return EE::verify(vk, ck, T, commModel, rho, proof.openModel.eval, proof.eeModel);
	}
};

} // mnova
