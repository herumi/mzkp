#pragma once
/**
	@file
	@brief argument for a quantized fully connected layer (matrix multiplication by the sum-check + requantization and activation by the lookup)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The layer of numIn inputs and numOut outputs:
	  z = W x + bias (integers), q = floor(z / 2^shift) which must be in [-2^(bits-1), 2^(bits-1)), out = relu ? max(q, 0) : q
	The prover commits q and the limbs of lo = z - 2^shift q = sum_k 2^(bits k) lo_k (each limb has at most `bits` bits), and shows
	(1) the rows (q_i, out_i) are in the table { (h, act(h)) } and the limbs are in their ranges.
	    They are one lookup (spartan/logup.hpp) into a table with a tag column:
	    (0, h, act(h)) for the 2^bits values of h, (1, l, 0) for l < 2^bits (if there is a full limb) and (2, l, 0) for l < 2^w (if the last limb has w < bits bits).
	    The witness is 1 + numLimbs blocks of 2^outVars rows (the number of the blocks is padded to a power of two): (0, q, out), (tag_k, lo_k, 0).
	    All the paddings are the row (tag, 0, 0), which is in the table.
	    The lookup gives the claims at rw = (rb, ri), which are the combinations by eq~(rb, k) of the claims of q, lo_k and out at ri.
	(2) (W x)~(ri) = 2^shift q~(ri) + sum_k 2^(bits k) lo_k~(ri) - bias~(ri) by the sum-check of spartan/matmul.hpp,
	    which gives the claims W~(ri, rj) and x~(rj). ri of the lookup is used because all its elements are challenges after the commitments.
	DenseLayerProof is this interactive part, and DenseLayerArgumentT adds the commitments and the openings for one layer.

	It is not zero-knowledge. numOut >= 2 and numIn >= 2.
	The relation z = W x + bias is proved in the field: the argument does not check that W, x and bias are small integers
	nor that the padded rows of the committed tables are zero, so the commitments of W, bias and x must come from a trusted party
	or from another proof (in a chain of layers, x is the output of the previous layer, which the lookup bounds).
	The order of the variables is that of spartan/poly.hpp (the first variable is the most significant bit of the index).
*/
#include <mzkp/spartan/logup.hpp>
#include <mzkp/spartan/matmul.hpp>

namespace mzkp {

/*
	the parameters of a layer and the table of the lookup
	Set the members only by init. limbBits and table are made from (shift, bits, relu) there,
	so a layer whose member is changed after init is inconsistent and the argument is not sound for it.
*/
template<class F>
struct DenseLayer {
	typedef std::vector<std::vector<F> > Cols;
	size_t numOut, numIn;
	uint32_t shift, bits;
	bool relu;
	std::vector<uint32_t> limbBits; // the widths of the limbs of lo (the lowest first)
	Cols table; // (tag, value, act)

	DenseLayer() : numOut(0), numIn(0), shift(0), bits(0), relu(false) {}
	// shift + bits <= 62 (z is computed by int64_t), 1 <= bits <= 20
	bool init(size_t numOut_, size_t numIn_, uint32_t shift_, bool relu_, uint32_t bits_ = 12)
	{
		const uint64_t lim = uint64_t(1) << 32;
		if (numOut_ < 2 || numIn_ < 2 || numOut_ >= lim || numIn_ >= lim) return false;
		if (bits_ == 0 || bits_ > 20 || uint64_t(shift_) + bits_ > 62) return false;
		numOut = numOut_;
		numIn = numIn_;
		shift = shift_;
		bits = bits_;
		relu = relu_;
		limbBits.clear();
		for (uint32_t rem = shift; rem > 0;) {
			const uint32_t w = (std::min)(rem, bits);
			limbBits.push_back(w);
			rem -= w;
		}
		const size_t n0 = size_t(1) << bits;
		const size_t n1 = (!limbBits.empty() && limbBits[0] == bits) ? n0 : 0;
		const size_t n2 = (!limbBits.empty() && limbBits.back() != bits) ? (size_t(1) << limbBits.back()) : 0;
		table.assign(3, std::vector<F>(n0 + n1 + n2));
		const int64_t half = int64_t(1) << (bits - 1);
		for (size_t h = 0; h < n0; h++) {
			const int64_t q = int64_t(h) - half;
			table[0][h].clear();
			table[1][h] = F(q);
			table[2][h] = F(relu ? (std::max<int64_t>)(q, 0) : q);
		}
		for (size_t l = 0; l < n1 + n2; l++) {
			const size_t pos = n0 + l;
			table[0][pos] = F(int64_t(l < n1 ? 1 : 2));
			table[1][pos] = F(int64_t(l < n1 ? l : l - n1));
			table[2][pos].clear();
		}
		return true;
	}
	// the same ranges as init, and limbBits is that made by init from shift and bits
	bool isValid() const
	{
		const uint64_t lim = uint64_t(1) << 32;
		if (numOut < 2 || numIn < 2 || numOut >= lim || numIn >= lim || table.size() != 3) return false;
		if (bits == 0 || bits > 20 || uint64_t(shift) + bits > 62) return false;
		uint32_t rem = shift;
		for (size_t k = 0; k < limbBits.size(); k++) {
			const uint32_t w = (std::min)(rem, bits);
			if (w == 0 || limbBits[k] != w) return false;
			rem -= w;
		}
		return rem == 0;
	}
	size_t outVars() const { return log2ceil(numOut); }
	size_t inVars() const { return log2ceil(numIn); }
	size_t numLimbs() const { return limbBits.size(); }
	// the number of the blocks of the witness of the lookup (a power of two)
	size_t numBlocks() const { return local::nextPow2(1 + limbBits.size()); }
	int limbTag(size_t k) const { return limbBits[k] == bits ? 1 : 2; }
	/*
		the plain evaluation: W is numOut x numIn (row-major)
		out, q: numOut values, lo[k]: the limbs
		return false if the sizes are wrong or q is out of the range
	*/
	bool eval(std::vector<int64_t>& out, std::vector<int64_t>& q, std::vector<std::vector<int64_t> >& lo, const std::vector<int64_t>& W, const std::vector<int64_t>& bias, const std::vector<int64_t>& x) const
	{
		if (!isValid() || W.size() != numOut * numIn || bias.size() != numOut || x.size() != numIn) return false;
		out.resize(numOut);
		q.resize(numOut);
		lo.resize(numLimbs());
		for (size_t k = 0; k < lo.size(); k++) lo[k].resize(numOut);
		const int64_t half = int64_t(1) << (bits - 1);
		std::atomic<bool> ok(true);
		parallelFor(numOut, (std::max<size_t>)(1, local::SC_MIN_CHUNK / numIn), [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				const int64_t *w = &W[i * numIn];
				int64_t z = bias[i];
				for (size_t j = 0; j < numIn; j++) z += w[j] * x[j];
				const int64_t qi = z >> shift; // floor
				if (qi < -half || qi >= half) {
					ok.store(false, std::memory_order_relaxed);
					return;
				}
				q[i] = qi;
				out[i] = relu ? (std::max<int64_t>)(qi, 0) : qi;
				uint64_t r = uint64_t(z - qi * (int64_t(1) << shift));
				for (size_t k = 0; k < lo.size(); k++) {
					lo[k][i] = int64_t(r & ((uint64_t(1) << limbBits[k]) - 1));
					r >>= limbBits[k];
				}
			}
		});
		return ok.load();
	}
};

/*
	the witness of a layer as the elements of the field
*/
template<class F>
struct DenseLayerWitness {
	DenseMatrix<F> W;
	std::vector<F> bias, x, out, q;
	std::vector<std::vector<F> > lo;
	std::vector<int64_t> outInt; // out as integers (the input of the next layer)

	static void toField(std::vector<F>& y, const std::vector<int64_t>& v)
	{
		y.resize(v.size());
		F *py = y.data();
		const int64_t *pv = v.data();
		parallelFor(v.size(), local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) py[i] = F(pv[i]);
		});
	}
	// return false if the sizes are wrong or the values are out of the range of the layer
	bool set(const DenseLayer<F>& L, const std::vector<int64_t>& W_, const std::vector<int64_t>& bias_, const std::vector<int64_t>& x_)
	{
		std::vector<int64_t> qi;
		std::vector<std::vector<int64_t> > loi;
		if (!L.eval(outInt, qi, loi, W_, bias_, x_)) return false;
		W.rows = L.numOut;
		W.cols = L.numIn;
		toField(W.v, W_);
		toField(bias, bias_);
		toField(x, x_);
		toField(out, outInt);
		toField(q, qi);
		lo.resize(loi.size());
		for (size_t k = 0; k < loi.size(); k++) toField(lo[k], loi[k]);
		return true;
	}
};

/*
	the interactive part of a layer: the lookup and the sum-check of the product.
	It leaves the claims
	  q~(ri) = evalQ, lo_k~(ri) = evalLo[k], out~(ri) = evalOut, bias~(ri) = evalBias,
	  W~(ri, rj) = mm.evalA, x~(rj) = mm.evalB, m~(rt) = logup.evalM
	to the caller, where m is the multiplicities of the lookup.
	The caller must absorb the commitments of all of them to the transcript before prove / verify.
*/
template<class F>
struct DenseLayerProof {
	typedef DenseLayer<F> Layer;
	typedef DenseLayerWitness<F> Witness;
	typedef typename LogUpProof<F>::Cols Cols;
	LogUpProof<F> logup;
	F evalQ, evalOut, evalBias;
	std::vector<F> evalLo;
	MatMulProof<F> mm;

	void save(local::Writer& w) const
	{
		logup.save(w);
		w.writeElem(evalQ);
		w.writeElem(evalOut);
		w.writeElem(evalBias);
		w.writeVec(evalLo);
		mm.save(w);
	}
	void load(local::Reader& r)
	{
		logup.load(r);
		r.readElem(evalQ);
		r.readElem(evalOut);
		r.readElem(evalBias);
		r.readVec(evalLo);
		mm.load(r);
	}
	static bool isValidWitness(const Layer& L, const Witness& w)
	{
		if (!L.isValid()) return false;
		const size_t a = L.numOut;
		const size_t b = L.numIn;
		if (!w.W.isValid() || w.W.rows != a || w.W.cols != b || w.bias.size() != a || w.x.size() != b || w.out.size() != a || w.q.size() != a || w.lo.size() != L.numLimbs()) return false;
		for (size_t k = 0; k < w.lo.size(); k++) {
			if (w.lo[k].size() != a) return false;
		}
		return true;
	}
	// the witness of the lookup: the blocks (0, q, out) and (tag_k, lo_k, 0) of 2^outVars rows
	static void makeLookupWitness(Cols& wc, const Layer& L, const Witness& w)
	{
		const size_t a = L.numOut;
		const size_t P = size_t(1) << L.outVars();
		const size_t B = L.numBlocks();
		wc.resize(3);
		for (size_t c = 0; c < 3; c++) {
			wc[c].resize(B * P);
			for (size_t i = 0; i < wc[c].size(); i++) wc[c][i].clear();
		}
		for (size_t i = 0; i < a; i++) {
			wc[1][i] = w.q[i];
			wc[2][i] = w.out[i];
		}
		for (size_t k = 0; k < L.numLimbs(); k++) {
			const F tag = F(int64_t(L.limbTag(k)));
			F *p0 = &wc[0][(1 + k) * P];
			F *p1 = &wc[1][(1 + k) * P];
			for (size_t i = 0; i < P; i++) p0[i] = tag;
			for (size_t i = 0; i < a; i++) p1[i] = w.lo[k][i];
		}
	}
	// the multiplicities of the lookup. return false if a row is not in the table
	static bool makeMultiplicities(std::vector<F>& m, const Layer& L, const Witness& w)
	{
		if (!isValidWitness(L, w)) return false;
		Cols wc;
		makeLookupWitness(wc, L, w);
		return LogUpProof<F>::computeMultiplicities(m, wc, L.table);
	}
private:
	void absorbEvals(Transcript<F>& T) const
	{
		const F v[3] = { evalQ, evalOut, evalBias };
		T.absorb("y", v, 3);
		T.absorb("y", evalLo);
	}
	// the claim of (W x)~(ri)
	F claimOfProduct(const Layer& L) const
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
public:
	/*
		prover: m is makeMultiplicities(m, L, w)
		ri (outVars elements), rj (inVars elements), rt (log2ceil of the size of the table elements)
	*/
	bool prove(std::vector<F>& ri, std::vector<F>& rj, std::vector<F>& rt, const Layer& L, const Witness& w, const std::vector<F>& m, Transcript<F>& T)
	{
		if (!isValidWitness(L, w)) return false;
		const size_t a = L.numOut;
		const size_t kB = log2ceil(L.numBlocks());
		{
			Cols wc;
			makeLookupWitness(wc, L, w);
			std::vector<F> rw;
			if (!logup.prove(rw, rt, wc, L.table, m, T)) return false;
			ri.assign(rw.begin() + kB, rw.end());
		}
		{
			std::vector<F> e;
			local::PoolGuard<F> ge(e);
			EqPoly<F>::evals(e, ri);
			evalQ = local::matDot(w.q.data(), e.data(), a);
			evalOut = local::matDot(w.out.data(), e.data(), a);
			evalBias = local::matDot(w.bias.data(), e.data(), a);
			evalLo.resize(w.lo.size());
			for (size_t k = 0; k < w.lo.size(); k++) evalLo[k] = local::matDot(w.lo[k].data(), e.data(), a);
		}
		absorbEvals(T);
		DenseMatrix<F> X;
		X.rows = L.numIn;
		X.cols = 1;
		X.v = w.x;
		const std::vector<F> rk;
		F claim;
		return mm.prove(rj, claim, w.W, X, ri, rk, T);
	}
	bool verify(std::vector<F>& ri, std::vector<F>& rj, std::vector<F>& rt, const Layer& L, Transcript<F>& T) const
	{
		if (!L.isValid()) return false;
		const size_t nLimb = L.numLimbs();
		if (evalLo.size() != nLimb || logup.evalW.size() != 3) return false;
		const size_t ka = L.outVars();
		const size_t B = L.numBlocks();
		const size_t kB = log2ceil(B);
		std::vector<F> rw;
		if (!logup.verify(rw, rt, B << ka, L.table, T)) return false;
		if (rw.size() != kB + ka) return false;
		const std::vector<F> rb(rw.begin(), rw.begin() + kB);
		ri.assign(rw.begin() + kB, rw.end());
		// the columns of the witness of the lookup are the blocks
		std::vector<F> eb;
		EqPoly<F>::evals(eb, rb);
		F tag, val;
		tag.clear();
		val = eb[0] * evalQ;
		for (size_t k = 0; k < nLimb; k++) {
			tag += eb[1 + k] * F(int64_t(L.limbTag(k)));
			val += eb[1 + k] * evalLo[k];
		}
		if (logup.evalW[0] != tag) return false;
		if (logup.evalW[1] != val) return false;
		if (logup.evalW[2] != eb[0] * evalOut) return false;
		absorbEvals(T);
		return mm.verify(rj, claimOfProduct(L), L.inVars(), T);
	}
};

/*
	the argument for a layer: commW (the table of W, DenseMatrix::getTable), commBias, commX and commOut are the commitments (blind 0)
	The openings are four: the random linear combination of q, lo_k, out and bias at ri, x at rj, W at (ri, rj) and the multiplicities at rt.
	EE: the evaluation argument (IPA<G> or HyperKZG<E> with a KZG key). The size of the key must be >= 2^(outVars + inVars) and the size of the table.
*/
template<class E, class EE = IPA<typename E::Point> >
struct DenseLayerArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DenseLayer<F> Layer;
	typedef DenseLayerWitness<F> Witness;
	typedef typename EE::ProverKey ProverKey;
	typedef typename EE::VerifierKey VerifierKey;

	struct Proof {
		G commQ, commM;
		std::vector<G> commLo;
		DenseLayerProof<F> ip;
		typename EE::Proof eeY, eeX, eeW, eeM;
		void save(local::Writer& w) const
		{
			w.writeElem(commQ);
			w.writeElem(commM);
			w.writeVec(commLo);
			ip.save(w);
			eeY.save(w);
			eeX.save(w);
			eeW.save(w);
			eeM.save(w);
		}
		void load(local::Reader& r)
		{
			r.readElem(commQ);
			r.readElem(commM);
			r.readVec(commLo);
			ip.load(r);
			eeY.load(r);
			eeX.load(r);
			eeW.load(r);
			eeM.load(r);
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
	// the size of the key which the layer needs
	static size_t keySize(const Layer& L)
	{
		return (std::max)(size_t(1) << (L.outVars() + L.inVars()), local::nextPow2(L.table[0].size()));
	}
	static bool commit(G& comm, const CommitmentKey<G>& ck, const std::vector<F>& v)
	{
		F zero;
		zero.clear();
		return ck.commit(comm, v, zero);
	}
	static bool commit(G& comm, const CommitmentKey<G>& ck, const DenseMatrix<F>& M)
	{
		if (!M.isValid()) return false;
		std::vector<F> t;
		local::PoolGuard<F> gt(t);
		M.getTable(t);
		return commit(comm, ck, t);
	}
private:
	static void absorbStatement(Transcript<F>& T, const Layer& L, const G& commW, const G& commBias, const G& commX, const G& commOut)
	{
		const F v[5] = { F(int64_t(L.numOut)), F(int64_t(L.numIn)), F(int64_t(L.shift)), F(int64_t(L.bits)), F(int64_t(L.relu ? 1 : 0)) };
		T.absorb("layer", v, 5);
		T.absorbPoint("W", commW);
		T.absorbPoint("b", commBias);
		T.absorbPoint("x", commX);
		T.absorbPoint("o", commOut);
	}
	static void absorbAux(Transcript<F>& T, const Proof& proof)
	{
		T.absorbPoint("q", proof.commQ);
		for (size_t k = 0; k < proof.commLo.size(); k++) T.absorbPoint("l", proof.commLo[k]);
		T.absorbPoint("M", proof.commM);
	}
	static void padCopy(std::vector<F>& out, const std::vector<F>& v, size_t size)
	{
		local::poolTake(out, size);
		for (size_t i = 0; i < size; i++) {
			if (i < v.size()) {
				out[i] = v[i];
			} else {
				out[i].clear();
			}
		}
	}
	// the commitment and the value of q + g lo_0 + ... + g^(n) out + g^(n+1) bias
	static void combineY(G& comm, F& eval, const F& g, const Proof& proof, const G& commOut, const G& commBias)
	{
		const DenseLayerProof<F>& ip = proof.ip;
		comm = proof.commQ;
		eval = ip.evalQ;
		F pw = g;
		G P;
		for (size_t k = 0; k < proof.commLo.size(); k++) {
			G::mul(P, proof.commLo[k], pw);
			comm += P;
			eval += ip.evalLo[k] * pw;
			pw *= g;
		}
		G::mul(P, commOut, pw);
		comm += P;
		eval += ip.evalOut * pw;
		pw *= g;
		G::mul(P, commBias, pw);
		comm += P;
		eval += ip.evalBias * pw;
	}
public:
	/*
		return false if the sizes are wrong or the witness is not that of the layer (a row out of the table).
		A witness which passes the lookup but does not satisfy z = W x + bias makes a proof which the verifier rejects.
	*/
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey& pk, const Layer& L, const G& commW, const G& commBias, const G& commX, const G& commOut, const Witness& w)
	{
		if (!DenseLayerProof<F>::isValidWitness(L, w)) return false;
		if (ck.size() < keySize(L)) return false;
		const size_t a = L.numOut;
		const size_t nLimb = L.numLimbs();
		const size_t P = size_t(1) << L.outVars();
		if (!commit(proof.commQ, ck, w.q)) return false;
		proof.commLo.resize(nLimb);
		for (size_t k = 0; k < nLimb; k++) {
			if (!commit(proof.commLo[k], ck, w.lo[k])) return false;
		}
		std::vector<F> m;
		if (!DenseLayerProof<F>::makeMultiplicities(m, L, w)) return false;
		if (!commit(proof.commM, ck, m)) return false;
		Transcript<F> T("DenseLayerArgument");
		absorbStatement(T, L, commW, commBias, commX, commOut);
		absorbAux(T, proof);
		std::vector<F> ri, rj, rt;
		if (!proof.ip.prove(ri, rj, rt, L, w, m, T)) return false;
		// the openings
		F g;
		T.squeeze("g", g);
		std::vector<F> poly;
		local::PoolGuard<F> gPoly(poly);
		{
			G commY;
			F evalY;
			combineY(commY, evalY, g, proof, commOut, commBias);
			local::poolTake(poly, P);
			F *py = poly.data();
			parallelFor(P, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					if (i >= a) {
						py[i].clear();
						continue;
					}
					// Horner from bias
					F t = w.bias[i];
					t *= g;
					t += w.out[i];
					for (size_t k = nLimb; k > 0; k--) {
						t *= g;
						t += w.lo[k - 1][i];
					}
					t *= g;
					t += w.q[i];
					py[i] = t;
				}
			});
			if (!EE::prove(proof.eeY, ck, pk, T, commY, poly, ri, evalY)) return false;
		}
		padCopy(poly, w.x, size_t(1) << L.inVars());
		if (!EE::prove(proof.eeX, ck, pk, T, commX, poly, rj, proof.ip.mm.evalB)) return false;
		{
			w.W.getTable(poly);
			std::vector<F> point = ri;
			point.insert(point.end(), rj.begin(), rj.end());
			if (!EE::prove(proof.eeW, ck, pk, T, commW, poly, point, proof.ip.mm.evalA)) return false;
		}
		padCopy(poly, m, local::nextPow2(L.table[0].size()));
		return EE::prove(proof.eeM, ck, pk, T, proof.commM, poly, rt, proof.ip.logup.evalM);
	}
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const Layer& L, const G& commW, const G& commBias, const G& commX, const G& commOut)
	{
		if (!L.isValid()) return false;
		const size_t nLimb = L.numLimbs();
		if (proof.commLo.size() != nLimb) return false;
		if (!commW.isValid() || !commBias.isValid() || !commX.isValid() || !commOut.isValid() || !proof.commQ.isValid() || !proof.commM.isValid()) return false;
		for (size_t k = 0; k < nLimb; k++) {
			if (!proof.commLo[k].isValid()) return false;
		}
		Transcript<F> T("DenseLayerArgument");
		absorbStatement(T, L, commW, commBias, commX, commOut);
		absorbAux(T, proof);
		std::vector<F> ri, rj, rt;
		if (!proof.ip.verify(ri, rj, rt, L, T)) return false;
		F g;
		T.squeeze("g", g);
		{
			G commY;
			F evalY;
			combineY(commY, evalY, g, proof, commOut, commBias);
			if (!EE::verify(vk, ck, T, commY, ri, evalY, proof.eeY)) return false;
		}
		if (!EE::verify(vk, ck, T, commX, rj, proof.ip.mm.evalB, proof.eeX)) return false;
		{
			std::vector<F> point = ri;
			point.insert(point.end(), rj.begin(), rj.end());
			if (!EE::verify(vk, ck, T, commW, point, proof.ip.mm.evalA, proof.eeW)) return false;
		}
		return EE::verify(vk, ck, T, proof.commM, rt, proof.ip.logup.evalM, proof.eeM);
	}
};

} // mzkp
