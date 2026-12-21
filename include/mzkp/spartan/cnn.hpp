#pragma once
/**
	@file
	@brief argument for a quantized convolutional neural network (convolution, max pooling and fully connected layers)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The statement: output = model(input) for the committed weights and the public input and output.
	A tensor of the shape (c, h, w) is a table of 2^(cb + hb + wb) elements at the index (ci << (hb + wb)) | (y << wb) | x,
	where cb = log2ceil(c) and so on, and the other elements are zero. The input and the output of the API are flat (the order of c, h, w).
	The elements of the input must be in [-2^(bits - 1), 2^(bits - 1)), which is the range of the outputs of the layers (the others are rejected).
	The layers:
	- Dense: z = W x + bias for the flat x, q = floor(z / 2^shift), out = relu ? max(q, 0) : q (spartan/dense.hpp)
	- Conv:  z[o][y][x] = sum_{c, dy, dx} K[o][c][dy][dx] in[c][y + dy][x + dx] + bias[o] (stride 1, no padding), and the same q and out
	- Pool:  out[c][y][x] = max_{by, bx < 2} in[c][2 y + by][2 x + bx] (h and w are even)
	The structure is that of spartan/mlp.hpp: the weights are packed into one polynomial (commModel), the outputs of the layers
	except for the last one, the quotients, the limbs and the multiplicities are packed into another one (commWit),
	one lookup for the whole model gives the claims of the layer l at ri = the last outVars elements of rw, and there is one opening (PackedOpening).
	CNNCore is the verifier of the interactive part, which depends only on the field.
	The differences are the followings.
	- The table is (0, h, max(h, 0)) and (1, l, 0) only. A layer without ReLU looks up (1, q + 2^(bits - 1), 0) for the range of q,
	  and the verifier checks out~(ri) = q~(ri).
	- Conv: (K * in)~(ro, ry, rx) = sum_j K~(ro, j) X'(j) for j = (c, dy, dx) and
	    X'(c, dy, dx) = sum_{y < oh, x < ow} eq~(ry, y) eq~(rx, x) in[c][y + dy][x + dx],
	  which is the sum-check of spartan/matmul.hpp. It gives K~(ro, rj) and X'~(rj) for rj = (rc, rdy, rdx).
	  X'~(rj) = sum_{c, Y, X} in[c][Y][X] eq~(rc, c) A(Y) B(X) for A(Y) = sum_{dy + y = Y} eq~(rdy, dy) eq~(ry, y) and the same B
	  is the second sum-check, which gives in~(s). The verifier computes A~ and B~ by itself (kh oh + kw ow multiplications).
	  The bias is bias~(ro) (sum_{y < oh} eq~(ry, y)) (sum_{x < ow} eq~(rx, x)).
	- Dense for an input which is not flat: the sum-check of the product gives the claim of the flat x at rj, and
	  x~(rj) = sum_i in(i) M(i) for M(index of f) = eq~(rj, f) is the second sum-check.
	- Pool: in_k(i) = in[c][2 y + by][2 x + bx] for k = 2 by + bx is in~(rc, ry, by, rx, bx), so they are claims of the input.
	  out - in_k is in the range [0, 2^bits) by the lookup (four blocks), and
	  sum_i eq~(tau, i) prod_k (out - in_k)(i) = 0 by the sum-check of degree 5.

	It is not zero-knowledge. All the layers use the same `bits`.

	What the commitment of the model means: the verifier does not check that the committed polynomial is a well-formed model.
	- The tables of the weights and the biases are padded to powers of two (the rows of the output channels, the columns of the input
	  channels and of the offsets of the kernel), and nothing forces the padded entries to be zero.
	- Nothing forces the weights to be small integers. They may be any elements of the field.
	The output is still determined uniquely by the commitment and the input, so a prover can not choose the output of a proof.
	But the function which is proved is that of the committed polynomial: if the padded entries are not zero, it is a model wider than
	the declared one (the padded channels have values), and if the weights are not small, the integer relation z = W x + bias holds only mod p.
	So the commitment must be made by a party the verifier trusts (ArgumentT::setupModel makes a well-formed one),
	or the verifier must recompute it from the weights. A proof of the well-formedness for a commitment made by the prover is not implemented:
	it would be, once for a model, a sum-check which shows that the padded entries are zero and a range lookup of all the weights.
*/
#include <mzkp/spartan/dense.hpp>
#include <mzkp/spartan/packed.hpp>

namespace mzkp {

struct TensorShape {
	size_t c, h, w;
	TensorShape(size_t c = 0, size_t h = 0, size_t w = 0) : c(c), h(h), w(w) {}
	size_t cb() const { return log2ceil(c); }
	size_t hb() const { return log2ceil(h); }
	size_t wb() const { return log2ceil(w); }
	size_t vars() const { return cb() + hb() + wb(); }
	size_t size() const { return c * h * w; }
	size_t paddedSize() const { return size_t(1) << vars(); }
	size_t index(size_t ci, size_t y, size_t x) const { return (ci << (hb() + wb())) | (y << wb()) | x; }
	// the index of the table is that of the flat vector
	bool isFlat() const { return h == 1 && w == 1; }
	bool isValid() const
	{
		const size_t lim = size_t(1) << 20;
		return c > 0 && h > 0 && w > 0 && c < lim && h < lim && w < lim && vars() < 40;
	}
	bool operator==(const TensorShape& rhs) const { return c == rhs.c && h == rhs.h && w == rhs.w; }
	// the table from the flat vector
	template<class T>
	void toTable(std::vector<T>& out, const std::vector<T>& flat) const
	{
		assert(flat.size() == size());
		out.assign(paddedSize(), T(0));
		size_t pos = 0;
		for (size_t ci = 0; ci < c; ci++) {
			for (size_t y = 0; y < h; y++) {
				T *p = &out[index(ci, y, 0)];
				for (size_t x = 0; x < w; x++) p[x] = flat[pos++];
			}
		}
	}
	template<class T>
	void toFlat(std::vector<T>& out, const std::vector<T>& table) const
	{
		assert(table.size() == paddedSize());
		out.resize(size());
		size_t pos = 0;
		for (size_t ci = 0; ci < c; ci++) {
			for (size_t y = 0; y < h; y++) {
				const T *p = &table[index(ci, y, 0)];
				for (size_t x = 0; x < w; x++) out[pos++] = p[x];
			}
		}
	}
};

struct CNNLayer {
	enum {
		Dense = 0,
		Conv = 1,
		Pool = 2
	};
	int type;
	TensorShape in, out;
	size_t kh, kw; // Conv
	uint32_t shift; // Dense, Conv
	bool relu;
	std::vector<uint32_t> limbBits; // the widths of the limbs of lo (the lowest first)
	CNNLayer() : type(Dense), kh(0), kw(0), shift(0), relu(false) {}
	bool isLinear() const { return type != Pool; }
	size_t outVars() const { return out.vars(); }
	size_t numLimbs() const { return limbBits.size(); }
	// limbBits of lo (shift bits): each limb has at most `bits` bits (bits >= 1). none for Pool
	void makeLimbBits(uint32_t bits)
	{
		limbBits.clear();
		if (!isLinear()) return;
		for (uint32_t rem = shift; rem > 0;) {
			const uint32_t w = (std::min)(rem, bits);
			limbBits.push_back(w);
			rem -= w;
		}
	}
	size_t khb() const { return log2ceil(kh); }
	size_t kwb() const { return log2ceil(kw); }
	// the matrix of the weights: out.c rows and numCols columns
	size_t numCols() const { return type == Dense ? in.size() : (size_t(1) << colVars()); }
	size_t colVars() const { return type == Dense ? log2ceil(in.size()) : in.cb() + khb() + kwb(); }
	size_t rowVars() const { return out.cb(); }
	// the column of the kernel
	size_t kernelIndex(size_t ci, size_t dy, size_t dx) const { return (ci << (khb() + kwb())) | (dy << kwb()) | dx; }
	// the number of the weights of the API
	size_t numWeights() const { return type == Dense ? out.c * in.size() : type == Conv ? out.c * in.c * kh * kw : 0; }
	// the second sum-check for the input
	bool hasReindex() const { return type == Conv || (type == Dense && !in.isFlat()); }
	// the number of the claims of a layer of the proof
	size_t numEvals() const { return type == Pool ? 10 : 3 + numLimbs() + (hasReindex() ? 1 : 0); }
	// Pool: the index of the input of the k-th element (k = 2 by + bx) of the window of the output i
	size_t poolIndex(size_t i, int k) const
	{
		const size_t owb = out.wb();
		const size_t ohb = out.hb();
		const size_t x = i & ((size_t(1) << owb) - 1);
		const size_t y = (i >> owb) & ((size_t(1) << ohb) - 1);
		const size_t ci = i >> (owb + ohb);
		return in.index(ci, 2 * y + (k >> 1), 2 * x + (k & 1));
	}
	// Pool: the point of the input for the point r of the output
	template<class F>
	std::vector<F> poolPoint(const std::vector<F>& r, int k) const
	{
		assert(r.size() == out.vars());
		const size_t n = out.cb() + out.hb();
		std::vector<F> p(r.begin(), r.begin() + n);
		p.push_back(F(k >> 1));
		p.insert(p.end(), r.begin() + n, r.end());
		p.push_back(F(k & 1));
		return p;
	}
};

/*
	the model: the shape of the input and the layers
	Make it only by setInput, addDense / addConv / addPool and finalize.
	The table, the layouts and limbBits of the layers are made by finalize from the other members,
	so a model whose member is changed after finalize is inconsistent (the argument is not sound for it) until finalize is called again.
*/
template<class F>
struct CNNModel {
	typedef std::vector<std::vector<F> > Cols;
	enum {
		TagRelu = 0,
		TagRange = 1
	};
	TensorShape input;
	uint32_t bits;
	std::vector<CNNLayer> layers;
	Cols table; // (tag, value, act)
	// the slots of the two packed polynomials
	PackedLayout layModel, layWit;
	std::vector<size_t> slotW, slotB; // the model (the linear layers)
	std::vector<size_t> slotQ, slotAct; // the witness. slotAct[l]: the input of the layer l (l >= 1)
	std::vector<std::vector<size_t> > slotLo;
	size_t slotM;
	// the blocks of the witness of the lookup
	PackedLayout layLook;
	std::vector<size_t> blkAct;
	std::vector<std::vector<size_t> > blkLo;
	std::vector<size_t> blkScaled; // the block of 2^(bits - w) lo_k of the last limb (valid if scaleBits[l] > 0)
	std::vector<uint32_t> scaleBits; // bits - w, or 0 if there is no short limb
	std::vector<std::vector<size_t> > blkPool; // the four blocks of out - in_k

	CNNModel() : bits(0), slotM(0) {}
	// call this at first
	bool setInput(size_t c, size_t h, size_t w, uint32_t bits_ = 12)
	{
		layers.clear();
		table.clear();
		input = TensorShape(c, h, w);
		bits = bits_;
		return input.isValid() && input.size() >= 2 && bits >= 1 && bits <= 20;
	}
	// the shape of the output of the last layer
	const TensorShape& cur() const { return layers.empty() ? input : layers.back().out; }
private:
	bool addLinear(CNNLayer& L, uint32_t shift, bool relu)
	{
		if (bits == 0 || uint64_t(shift) + bits > 62 || !L.out.isValid()) return false;
		L.shift = shift;
		L.relu = relu;
		L.makeLimbBits(bits);
		layers.push_back(L);
		table.clear();
		return true;
	}
public:
	bool addDense(size_t numOut, uint32_t shift, bool relu)
	{
		CNNLayer L;
		L.type = CNNLayer::Dense;
		L.in = cur();
		if (!L.in.isValid() || numOut < 2 || L.in.size() < 2) return false;
		L.out = TensorShape(numOut, 1, 1);
		return addLinear(L, shift, relu);
	}
	bool addConv(size_t numOut, size_t kh, size_t kw, uint32_t shift, bool relu)
	{
		CNNLayer L;
		L.type = CNNLayer::Conv;
		L.in = cur();
		if (!L.in.isValid() || numOut < 2 || kh == 0 || kw == 0 || kh > L.in.h || kw > L.in.w || L.in.c * kh * kw < 2) return false;
		L.kh = kh;
		L.kw = kw;
		L.out = TensorShape(numOut, L.in.h - kh + 1, L.in.w - kw + 1);
		return addLinear(L, shift, relu);
	}
	bool addPool()
	{
		CNNLayer L;
		L.type = CNNLayer::Pool;
		L.in = cur();
		if (bits == 0 || !L.in.isValid() || (L.in.h & 1) || (L.in.w & 1)) return false;
		L.out = TensorShape(L.in.c, L.in.h / 2, L.in.w / 2);
		if (L.out.vars() == 0) return false;
		layers.push_back(L);
		table.clear();
		return true;
	}
	/*
		call this after all the layers are added
		limbBits of the layers are made again from (shift, bits), so they always agree with the statement.
		return false if bits or shift is out of the range of setInput / addDense / addConv,
		or the shapes of a layer are not those made by addDense / addConv / addPool
		(in is the output of the previous layer and out is determined by in and the type).
	*/
	bool finalize()
	{
		const size_t n = layers.size();
		table.clear();
		if (n == 0 || bits == 0 || bits > 20) return false;
		if (!input.isValid() || input.size() < 2) return false;
		bool hasLinear = false;
		for (size_t l = 0; l < n; l++) {
			CNNLayer& L = layers[l];
			if (!isValidShape(L, l == 0 ? input : layers[l - 1].out)) return false;
			if (L.isLinear()) {
				hasLinear = true;
				if (uint64_t(L.shift) + bits > 62) return false;
			}
			L.makeLimbBits(bits);
		}
		if (!hasLinear) return false;
		layModel = PackedLayout();
		layWit = PackedLayout();
		layLook = PackedLayout();
		slotW.assign(n, 0);
		slotB.assign(n, 0);
		slotQ.assign(n, 0);
		slotAct.assign(n, 0);
		slotLo.assign(n, std::vector<size_t>());
		blkAct.assign(n, 0);
		blkLo.assign(n, std::vector<size_t>());
		blkScaled.assign(n, 0);
		scaleBits.assign(n, 0);
		blkPool.assign(n, std::vector<size_t>());
		const size_t N = size_t(1) << bits;
		const size_t tableSize = 2 * N;
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = layers[l];
			const size_t ka = L.outVars();
			if (l > 0) slotAct[l] = layWit.add(L.in.vars());
			if (!L.isLinear()) {
				for (int k = 0; k < 4; k++) blkPool[l].push_back(layLook.add(ka));
				continue;
			}
			slotW[l] = layModel.add(L.rowVars() + L.colVars());
			slotB[l] = layModel.add(L.rowVars());
			slotQ[l] = layWit.add(ka);
			blkAct[l] = layLook.add(ka);
			for (size_t k = 0; k < L.numLimbs(); k++) {
				slotLo[l].push_back(layWit.add(ka));
				blkLo[l].push_back(layLook.add(ka));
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
			table[2][h] = F((std::max<int64_t>)(q, 0));
			table[0][N + h] = F(int64_t(TagRange));
			table[1][N + h] = F(int64_t(h));
			table[2][N + h].clear();
		}
		return true;
	}
	bool isValid() const { return !layers.empty() && table.size() == 3; }
	// in and out of the layer are those made by addDense / addConv / addPool after the layer whose output is prev
	static bool isValidShape(const CNNLayer& L, const TensorShape& prev)
	{
		if (!(L.in == prev) || !L.in.isValid() || !L.out.isValid()) return false;
		switch (L.type) {
		case CNNLayer::Dense:
			return L.out.c >= 2 && L.out.h == 1 && L.out.w == 1 && L.in.size() >= 2;
		case CNNLayer::Conv:
			if (L.out.c < 2 || L.kh == 0 || L.kw == 0 || L.kh > L.in.h || L.kw > L.in.w || L.in.c * L.kh * L.kw < 2) return false;
			return L.out.h == L.in.h - L.kh + 1 && L.out.w == L.in.w - L.kw + 1;
		case CNNLayer::Pool:
			if ((L.in.h & 1) || (L.in.w & 1)) return false;
			return L.out == TensorShape(L.in.c, L.in.h / 2, L.in.w / 2) && L.out.vars() != 0;
		default:
			return false;
		}
	}
	// the same model over another field (the symbolic one)
	template<class F2>
	bool copyTo(CNNModel<F2>& m) const
	{
		m.input = input;
		m.bits = bits;
		m.layers = layers;
		return m.finalize();
	}
	size_t numIn() const { return input.size(); }
	size_t numOut() const { return layers.back().out.size(); }
	// the size of the commitment key
	size_t keySize() const { return (std::max)(layModel.size(), layWit.size()); }
};

/*
	the weights as integers
	Dense: W[l] is numOut x (the size of the input), row-major, bias[l] is numOut values
	Conv:  W[l] is K[o][c][dy][dx] in this order, bias[l] is the values of the output channels
	Pool:  empty
*/
struct CNNWeights {
	std::vector<std::vector<int64_t> > W, bias;
};

/*
	the part of a layer of the proof
	Dense, Conv: ev = (q~(ri), out~(ri), bias~(ro), lo_k~(ri) ..., [the input at the point of sc]), mm is the sum-check of the product,
	  sc is the second sum-check (Conv, or Dense for an input which is not flat)
	Pool: ev = (out~(ri), in_k~(ri) for the four k, out~(s), in_k~(s) for the four k), sc is the sum-check of the product of out - in_k, s is its point
*/
template<class F>
struct CNNLayerProof {
	std::vector<F> ev;
	MatMulProof<F> mm;
	SumcheckProof<F> sc;
	// mm is saved only if it is used (it has a round for Dense and Conv)
	void save(local::Writer& w) const
	{
		w.writeVec(ev);
		const uint8_t hasMM = mm.sc.numRounds() > 0 ? 1 : 0;
		w.write(&hasMM, 1);
		if (hasMM) mm.save(w);
		sc.save(w);
	}
	void load(local::Reader& r)
	{
		r.readVec(ev);
		uint8_t hasMM = 0;
		r.read(&hasMM, 1);
		if (hasMM > 1) {
			r.fail();
			return;
		}
		if (hasMM) {
			mm.load(r);
			if (r.ok && mm.sc.numRounds() == 0) r.fail();
		} else {
			mm = MatMulProof<F>();
		}
		sc.load(r);
	}
};

/*
	the interactive part of the proof (without the commitments and the evaluation argument)
*/
template<class F>
struct CNNCoreProof {
	LogUpProof<F> logup;
	std::vector<CNNLayerProof<F> > layer;
	PackedOpenMulti<F> open; // the claims of the witness and the model are reduced to their evaluations at one point
	void save(local::Writer& w) const
	{
		logup.save(w);
		w.writeU64(layer.size());
		for (size_t i = 0; i < layer.size(); i++) layer[i].save(w);
		open.save(w);
	}
	void load(local::Reader& r)
	{
		logup.load(r);
		size_t n = r.readLen(1);
		if (!r.ok || n > 4096) {
			r.fail();
			return;
		}
		layer.resize(n);
		for (size_t i = 0; i < n; i++) layer[i].load(r);
		open.load(r);
	}
};

/*
	the verifier of the interactive part. It depends only on the field,
	so it runs with the symbolic field elements too (spartan/sym.hpp, spartan/zkcnn.hpp).
*/
template<class F>
struct CNNCore {
	typedef CNNModel<F> Model;
	typedef CNNCoreProof<F> Proof;
	typedef PackedClaim<F> Claim;
	typedef typename PackedOpenMulti<F>::Claims Claims;
	typedef std::vector<F> Vec;
	static F evalAt(const Vec& v, const Vec& r)
	{
		return LogUpProof<F>::evalPadded(v, r);
	}
	static Vec part(const Vec& r, size_t pos, size_t n)
	{
		return Vec(r.begin() + pos, r.begin() + pos + n);
	}
	// the last k elements of rw
	static Vec suffix(const Vec& rw, size_t k)
	{
		return Vec(rw.end() - k, rw.end());
	}
	// sum_{i < n} eq~(r, i)
	static F sumEq(const Vec& r, size_t n)
	{
		Vec e;
		local::PoolGuard<F> ge(e);
		EqPoly<F>::evals(e, r);
		F s;
		s.clear();
		for (size_t i = 0; i < n; i++) s += e[i];
		return s;
	}
	// A[Y] = sum_{d < k, y < o, d + y = Y} eq~(rd, d) eq~(ry, y) for Y < o + k - 1
	static void convTable(Vec& A, const Vec& rd, const Vec& ry, size_t k, size_t o)
	{
		Vec ed, ey;
		local::PoolGuard<F> g1(ed), g2(ey);
		EqPoly<F>::evals(ed, rd);
		EqPoly<F>::evals(ey, ry);
		A.resize(o + k - 1);
		for (size_t i = 0; i < A.size(); i++) A[i].clear();
		F t;
		for (size_t d = 0; d < k; d++) {
			for (size_t y = 0; y < o; y++) {
				F::mul(t, ed[d], ey[y]);
				A[d + y] += t;
			}
		}
	}
	// the values of the three columns of the witness of the lookup at rw from the claims of the layers
	static void columnsAt(F col[3], const Model& model, const std::vector<CNNLayerProof<F> >& layer, const Vec& rw)
	{
		const PackedLayout& lay = model.layLook;
		for (int c = 0; c < 3; c++) col[c].clear();
		const F tagRange = F(int64_t(Model::TagRange));
		for (size_t l = 0; l < model.layers.size(); l++) {
			const CNNLayer& L = model.layers[l];
			const Vec& ev = layer[l].ev;
			if (!L.isLinear()) {
				for (int k = 0; k < 4; k++) {
					const F wt = lay.prefixWeight(model.blkPool[l][k], rw);
					col[0] += wt * tagRange;
					col[1] += wt * (ev[0] - ev[1 + k]);
				}
				continue;
			}
			F wt = lay.prefixWeight(model.blkAct[l], rw);
			if (L.relu) {
				col[1] += wt * ev[0];
				col[2] += wt * ev[1];
			} else {
				col[0] += wt * tagRange;
				col[1] += wt * (ev[0] + F(int64_t(1) << (model.bits - 1)));
			}
			for (size_t k = 0; k < L.numLimbs(); k++) {
				wt = lay.prefixWeight(model.blkLo[l][k], rw);
				col[0] += wt * tagRange;
				col[1] += wt * ev[3 + k];
			}
			if (model.scaleBits[l] > 0) {
				wt = lay.prefixWeight(model.blkScaled[l], rw);
				col[0] += wt * tagRange;
				col[1] += wt * ev[3 + L.numLimbs() - 1] * F(int64_t(1) << model.scaleBits[l]);
			}
		}
	}
	// the number of the claims at ri, which are absorbed after the lookup
	static size_t numFirst(const CNNLayer& L)
	{
		return L.isLinear() ? 3 + L.numLimbs() : 5;
	}
	/*
		the claim of the product at ri = (ro, ry, rx):
		2^shift q~(ri) + sum_k 2^(bits k) lo_k~(ri) - bias~(ro) (sum_{y < oh} eq~(ry, y)) (sum_{x < ow} eq~(rx, x))
	*/
	static F claimOfProduct(const CNNLayer& L, uint32_t bits, const Vec& ev, const Vec& ri)
	{
		F c = ev[0];
		for (uint32_t i = 0; i < L.shift; i++) c += c;
		F pw = 1;
		for (size_t k = 0; k < L.numLimbs(); k++) {
			c += ev[3 + k] * pw;
			for (uint32_t i = 0; i < bits; i++) pw += pw;
		}
		F b = ev[2];
		if (L.type == CNNLayer::Conv) {
			b *= sumEq(part(ri, L.out.cb(), L.out.hb()), L.out.h);
			b *= sumEq(part(ri, L.out.cb() + L.out.hb(), L.out.wb()), L.out.w);
		}
		c -= b;
		return c;
	}
	// the point of the slot of the weights: (ro, rj)
	static Vec weightPoint(const CNNLayer& L, const Vec& ri, const Vec& rj)
	{
		Vec p = part(ri, 0, L.rowVars());
		p.insert(p.end(), rj.begin(), rj.end());
		return p;
	}
	// M~(s) of the second sum-check of Dense: sum_f eq~(rj, f) eq~(s, the index of f)
	static F reindexWeight(const CNNLayer& L, const Vec& rj, const Vec& s)
	{
		Vec ej, es;
		local::PoolGuard<F> g1(ej), g2(es);
		EqPoly<F>::evals(ej, rj);
		EqPoly<F>::evals(es, s);
		F sum, t;
		sum.clear();
		size_t f = 0;
		for (size_t ci = 0; ci < L.in.c; ci++) {
			for (size_t y = 0; y < L.in.h; y++) {
				const F *p = &es[L.in.index(ci, y, 0)];
				for (size_t x = 0; x < L.in.w; x++) {
					F::mul(t, ej[f++], p[x]);
					sum += t;
				}
			}
		}
		return sum;
	}
	// M~(s) of the second sum-check of Conv: eq~(rc, sc) A~(sY) B~(sX)
	static F convWeight(const CNNLayer& L, const Vec& ri, const Vec& rj, const Vec& s)
	{
		const TensorShape& in = L.in;
		const TensorShape& out = L.out;
		F m = EqPoly<F>::evaluate(part(rj, 0, in.cb()), part(s, 0, in.cb()));
		Vec A;
		convTable(A, part(rj, in.cb(), L.khb()), part(ri, out.cb(), out.hb()), L.kh, out.h);
		m *= evalAt(A, part(s, in.cb(), in.hb()));
		convTable(A, part(rj, in.cb() + L.khb(), L.kwb()), part(ri, out.cb() + out.hb(), out.wb()), L.kw, out.w);
		m *= evalAt(A, part(s, in.cb() + in.hb(), in.wb()));
		return m;
	}
	/*
		the verifier of the interactive part: in and out are the tables of the public input and output.
		The commitments and the statement must be absorbed before this.
		rho: the point, proof.open.evals: the evaluations at rho of the witness and the model (padded by zeros to rho.size() variables),
		which the caller must check by the commitments.
	*/
	static bool verify(Vec& rho, const Proof& proof, const Model& model, const Vec& in, const Vec& out, Transcript<F>& T)
	{
		if (!model.isValid()) return false;
		const size_t n = model.layers.size();
		if (proof.layer.size() != n || proof.logup.evalW.size() != 3) return false;
		if (in.size() != model.input.paddedSize() || out.size() != model.layers.back().out.paddedSize()) return false;
		for (size_t l = 0; l < n; l++) {
			if (proof.layer[l].ev.size() != model.layers[l].numEvals()) return false;
		}
		Vec rw, rt;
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
		std::vector<Vec> ri(n);
		for (size_t l = 0; l < n; l++) {
			ri[l] = suffix(rw, model.layers[l].outVars());
			T.absorb("y", proof.layer[l].ev.data(), numFirst(model.layers[l]));
		}
		Claims cm, cw;
		cw.push_back(Claim(model.slotM, rt, proof.logup.evalM));
		bool ok = true;
		// the input and the output are public
		auto addAct = [&](size_t a, const Vec& point, const F& value) {
			if (a == 0) {
				if (evalAt(in, point) != value) ok = false;
			} else if (a == n) {
				if (evalAt(out, point) != value) ok = false;
			} else {
				cw.push_back(Claim(model.slotAct[a], point, value));
			}
		};
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = model.layers[l];
			const CNNLayerProof<F>& p = proof.layer[l];
			const Vec& ev = p.ev;
			if (!L.isLinear()) {
				// mm is not used (it is not in the serialized proof)
				if (p.mm.sc.numRounds() != 0 || !p.mm.evalA.isZero() || !p.mm.evalB.isZero()) return false;
				Vec tau(L.outVars());
				T.squeeze("pt", tau.data(), tau.size());
				Vec s;
				F e, zero;
				zero.clear();
				if (!p.sc.verify(e, s, zero, L.outVars(), 5, T)) return false;
				F t = EqPoly<F>::evaluate(tau, s);
				for (int k = 0; k < 4; k++) t *= ev[5] - ev[6 + k];
				if (e != t) return false;
				T.absorb("pz", &ev[5], 5);
				addAct(l + 1, ri[l], ev[0]);
				addAct(l + 1, s, ev[5]);
				for (int k = 0; k < 4; k++) {
					addAct(l, L.poolPoint(ri[l], k), ev[1 + k]);
					addAct(l, L.poolPoint(s, k), ev[6 + k]);
				}
				if (!ok) return false;
				continue;
			}
			if (!L.relu && ev[1] != ev[0]) return false; // out = q
			if (!L.hasReindex() && p.sc.numRounds() != 0) return false; // not used
			Vec rj;
			if (!p.mm.verify(rj, claimOfProduct(L, model.bits, ev, ri[l]), L.colVars(), T)) return false;
			cm.push_back(Claim(model.slotW[l], weightPoint(L, ri[l], rj), p.mm.evalA));
			cm.push_back(Claim(model.slotB[l], part(ri[l], 0, L.rowVars()), ev[2]));
			cw.push_back(Claim(model.slotQ[l], ri[l], ev[0]));
			for (size_t k = 0; k < L.numLimbs(); k++) cw.push_back(Claim(model.slotLo[l][k], ri[l], ev[3 + k]));
			addAct(l + 1, ri[l], ev[1]);
			if (L.hasReindex()) {
				Vec s;
				F e;
				if (!p.sc.verify(e, s, p.mm.evalB, L.in.vars(), 2, T)) return false;
				const F& evalX = ev.back();
				const F ms = L.type == CNNLayer::Dense ? reindexWeight(L, rj, s) : convWeight(L, ri[l], rj, s);
				if (e != evalX * ms) return false;
				T.absorb("px", evalX);
				addAct(l, s, evalX);
			} else {
				addAct(l, rj, p.mm.evalB);
			}
			if (!ok) return false;
		}
		const std::vector<const PackedLayout*> lay = { &model.layWit, &model.layModel };
		const std::vector<Claims> claims = { cw, cm };
		return proof.open.verify(rho, lay, claims, T);
	}
};

template<class E, class EE = IPA<typename E::Point> >
struct CNNArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef CNNModel<F> Model;
	typedef typename LogUpProof<F>::Cols Cols;
	typedef PackedClaim<F> Claim;
	typedef typename PackedOpenMulti<F>::Claims Claims;
	typedef CNNCore<F> Core;
	typedef typename EE::ProverKey ProverKey;
	typedef typename EE::VerifierKey VerifierKey;
	typedef std::vector<F> Vec;
	typedef std::vector<int64_t> IntVec;

	// the model of the prover
	struct ProverModel {
		CNNWeights weights;
		std::vector<DenseMatrix<F> > Wm; // the matrices of the weights
		std::vector<Vec> bias;
		Vec poly; // the packed polynomial of the weights and the biases
		G comm;
	};
	struct Proof {
		G commWit;
		CNNCoreProof<F> core;
		typename EE::Proof ee; // the opening of the witness and the model
		void save(local::Writer& w) const
		{
			w.writeElem(commWit);
			core.save(w);
			ee.save(w);
		}
		void load(local::Reader& r)
		{
			r.readElem(commWit);
			core.load(r);
			ee.load(r);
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
	// the witness of a layer (tables). out is the table of the next activation
	struct LayerWit {
		Vec q;
		std::vector<Vec> lo;
	};
	// the witness of the prover
	struct ProverState {
		std::vector<LayerWit> w;
		std::vector<Vec> act; // act[l] is the table of the input of the layer l
		Cols wc; // the witness of the lookup
		Vec m; // the multiplicities
		Vec polyWit; // the packed polynomial of the witness
	};
private:
	// the results of a layer as integers (tables)
	struct LayerInt {
		IntVec out, q;
		std::vector<IntVec> lo;
	};
	static F evalAt(const Vec& v, const Vec& r) { return Core::evalAt(v, r); }
	static Vec part(const Vec& r, size_t pos, size_t n) { return Core::part(r, pos, n); }
	static Vec suffix(const Vec& rw, size_t k) { return Core::suffix(rw, k); }
	static void convTable(Vec& A, const Vec& rd, const Vec& ry, size_t k, size_t o) { Core::convTable(A, rd, ry, k, o); }
	static Vec weightPoint(const CNNLayer& L, const Vec& ri, const Vec& rj) { return Core::weightPoint(L, ri, rj); }
	static bool commitTable(G& comm, const CommitmentKey<G>& ck, const Vec& v)
	{
		F zero;
		zero.clear();
		return ck.commit(comm, v, zero);
	}
	static void clearTable(Vec& t, size_t n)
	{
		t.resize(n);
		F *p = t.data();
		parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) p[i].clear();
		});
	}
	static void toField(Vec& y, const IntVec& v)
	{
		DenseLayerWitness<F>::toField(y, v);
	}
	static void absorbStatement(Transcript<F>& T, const Model& model, const G& commModel, const Vec& in, const Vec& out)
	{
		const F h[4] = { F(int64_t(model.bits)), F(int64_t(model.input.c)), F(int64_t(model.input.h)), F(int64_t(model.input.w)) };
		T.absorb("cnn", h, 4);
		for (size_t l = 0; l < model.layers.size(); l++) {
			const CNNLayer& L = model.layers[l];
			const F v[8] = { F(int64_t(L.type)), F(int64_t(L.out.c)), F(int64_t(L.out.h)), F(int64_t(L.out.w)), F(int64_t(L.kh)), F(int64_t(L.kw)), F(int64_t(L.shift)), F(int64_t(L.relu ? 1 : 0)) };
			T.absorb("layer", v, 8);
		}
		T.absorbPoint("model", commModel);
		T.absorb("in", in);
		T.absorb("out", out);
	}
	/*
		the plain evaluation of a layer: x is the table of the input
		return false if q is out of the range
	*/
	static bool evalLayer(LayerInt& r, const CNNLayer& L, uint32_t bits, const IntVec& W, const IntVec& bias, const IntVec& x)
	{
		const size_t N = L.out.paddedSize();
		r.out.assign(N, 0);
		if (L.type == CNNLayer::Pool) {
			for (size_t i = 0; i < N; i++) {
				int64_t m = x[L.poolIndex(i, 0)];
				for (int k = 1; k < 4; k++) m = (std::max)(m, x[L.poolIndex(i, k)]);
				r.out[i] = m;
			}
			return true;
		}
		r.q.assign(N, 0);
		r.lo.assign(L.numLimbs(), IntVec(N, 0));
		const int64_t half = int64_t(1) << (bits - 1);
		std::atomic<bool> ok(true);
		auto requant = [&](size_t idx, int64_t z) {
			const int64_t qi = z >> L.shift; // floor
			if (qi < -half || qi >= half) {
				ok.store(false, std::memory_order_relaxed);
				return;
			}
			r.q[idx] = qi;
			r.out[idx] = L.relu ? (std::max<int64_t>)(qi, 0) : qi;
			uint64_t rem = uint64_t(z - qi * (int64_t(1) << L.shift));
			for (size_t k = 0; k < r.lo.size(); k++) {
				r.lo[k][idx] = int64_t(rem & ((uint64_t(1) << L.limbBits[k]) - 1));
				rem >>= L.limbBits[k];
			}
		};
		if (L.type == CNNLayer::Dense) {
			IntVec flat;
			L.in.toFlat(flat, x);
			const size_t numIn = flat.size();
			parallelFor(L.out.c, (std::max<size_t>)(1, local::SC_MIN_CHUNK / numIn), [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					const int64_t *w = &W[i * numIn];
					int64_t z = bias[i];
					for (size_t j = 0; j < numIn; j++) z += w[j] * flat[j];
					requant(i, z);
				}
			});
			return ok.load();
		}
		const size_t oh = L.out.h;
		const size_t ow = L.out.w;
		const size_t nc = L.in.c;
		parallelFor(L.out.c * oh, 1, [&](size_t begin, size_t end, size_t) {
			for (size_t t = begin; t < end; t++) {
				const size_t o = t / oh;
				const size_t y = t % oh;
				const int64_t *K = &W[o * nc * L.kh * L.kw];
				for (size_t u = 0; u < ow; u++) {
					int64_t z = bias[o];
					for (size_t ci = 0; ci < nc; ci++) {
						for (size_t dy = 0; dy < L.kh; dy++) {
							const int64_t *px = &x[L.in.index(ci, y + dy, u)];
							const int64_t *pk = &K[(ci * L.kh + dy) * L.kw];
							for (size_t dx = 0; dx < L.kw; dx++) z += pk[dx] * px[dx];
						}
					}
					requant(L.out.index(o, y, u), z);
				}
			}
		});
		return ok.load();
	}
	static bool checkWeights(const Model& model, const CNNWeights& weights)
	{
		const size_t n = model.layers.size();
		if (weights.W.size() != n || weights.bias.size() != n) return false;
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = model.layers[l];
			if (weights.W[l].size() != L.numWeights() || weights.bias[l].size() != (L.isLinear() ? L.out.c : 0)) return false;
		}
		return true;
	}
	// the table of in_k of Pool
	static void poolGather(Vec& g, const CNNLayer& L, const Vec& in, int k)
	{
		g.resize(L.out.paddedSize());
		for (size_t i = 0; i < g.size(); i++) g[i] = in[L.poolIndex(i, k)];
	}
	// the witness of the lookup. act[l] is the table of the input of the layer l
	static void makeLookupWitness(Cols& wc, const Model& model, const std::vector<LayerWit>& w, const std::vector<Vec>& act)
	{
		const PackedLayout& lay = model.layLook;
		wc.resize(3);
		for (size_t c = 0; c < 3; c++) clearTable(wc[c], lay.size());
		const F tagRange = F(int64_t(Model::TagRange));
		for (size_t l = 0; l < model.layers.size(); l++) {
			const CNNLayer& L = model.layers[l];
			const size_t P = L.out.paddedSize();
			const Vec& out = act[l + 1];
			if (!L.isLinear()) {
				for (int k = 0; k < 4; k++) {
					const size_t off = lay.offset[model.blkPool[l][k]];
					for (size_t i = 0; i < P; i++) {
						wc[0][off + i] = tagRange;
						F::sub(wc[1][off + i], out[i], act[l][L.poolIndex(i, k)]);
					}
				}
				continue;
			}
			{
				const size_t off = lay.offset[model.blkAct[l]];
				if (L.relu) {
					for (size_t i = 0; i < P; i++) {
						wc[1][off + i] = w[l].q[i];
						wc[2][off + i] = out[i];
					}
				} else {
					const F half = F(int64_t(1) << (model.bits - 1));
					for (size_t i = 0; i < P; i++) {
						wc[0][off + i] = tagRange;
						F::add(wc[1][off + i], w[l].q[i], half);
					}
				}
			}
			for (size_t k = 0; k < L.numLimbs(); k++) {
				const size_t off = lay.offset[model.blkLo[l][k]];
				for (size_t i = 0; i < P; i++) {
					wc[0][off + i] = tagRange;
					wc[1][off + i] = w[l].lo[k][i];
				}
			}
			if (model.scaleBits[l] > 0) {
				const size_t off = lay.offset[model.blkScaled[l]];
				const F s = F(int64_t(1) << model.scaleBits[l]);
				const Vec& lo = w[l].lo.back();
				for (size_t i = 0; i < P; i++) {
					wc[0][off + i] = tagRange;
					F::mul(wc[1][off + i], lo[i], s);
				}
			}
		}
	}
	// X'(c, dy, dx) = sum_{y < oh, x < ow} eq~(ry, y) eq~(rx, x) in[c][y + dy][x + dx] as a matrix of one column
	static void convBind(DenseMatrix<F>& X, const CNNLayer& L, const Vec& x, const Vec& ri)
	{
		const TensorShape& in = L.in;
		const TensorShape& out = L.out;
		Vec ey, ex;
		local::PoolGuard<F> g1(ey), g2(ex);
		EqPoly<F>::evals(ey, part(ri, out.cb(), out.hb()));
		EqPoly<F>::evals(ex, part(ri, out.cb() + out.hb(), out.wb()));
		// U[(c h + Y) kw + dx] = sum_{x < ow} eq~(rx, x) in[c][Y][x + dx]
		Vec U(in.c * in.h * L.kw);
		parallelFor(in.c * in.h, 1, [&](size_t begin, size_t end, size_t) {
			F t, s;
			for (size_t i = begin; i < end; i++) {
				const F *p = &x[in.index(i / in.h, i % in.h, 0)];
				for (size_t dx = 0; dx < L.kw; dx++) {
					s.clear();
					for (size_t u = 0; u < out.w; u++) {
						F::mul(t, ex[u], p[u + dx]);
						s += t;
					}
					U[i * L.kw + dx] = s;
				}
			}
		});
		X.resize(L.numCols(), 1);
		F t, s;
		for (size_t ci = 0; ci < in.c; ci++) {
			for (size_t dy = 0; dy < L.kh; dy++) {
				for (size_t dx = 0; dx < L.kw; dx++) {
					s.clear();
					for (size_t y = 0; y < out.h; y++) {
						F::mul(t, ey[y], U[(ci * in.h + y + dy) * L.kw + dx]);
						s += t;
					}
					X.v[L.kernelIndex(ci, dy, dx)] = s;
				}
			}
		}
	}
	// the table M of the second sum-check of Conv
	static void convMask(Vec& M, const CNNLayer& L, const Vec& ri, const Vec& rj)
	{
		const TensorShape& in = L.in;
		const TensorShape& out = L.out;
		Vec ec, A, B;
		local::PoolGuard<F> g(ec);
		EqPoly<F>::evals(ec, part(rj, 0, in.cb()));
		convTable(A, part(rj, in.cb(), L.khb()), part(ri, out.cb(), out.hb()), L.kh, out.h);
		convTable(B, part(rj, in.cb() + L.khb(), L.kwb()), part(ri, out.cb() + out.hb(), out.wb()), L.kw, out.w);
		clearTable(M, in.paddedSize());
		const size_t padC = size_t(1) << in.cb();
		parallelFor(padC * in.h, 1, [&](size_t begin, size_t end, size_t) {
			F t;
			for (size_t i = begin; i < end; i++) {
				const size_t ci = i / in.h;
				const size_t y = i % in.h;
				F::mul(t, ec[ci], A[y]);
				F *p = &M[in.index(ci, y, 0)];
				for (size_t x = 0; x < in.w; x++) F::mul(p[x], t, B[x]);
			}
		});
	}
	// the table M of the second sum-check of Dense
	static void reindexMask(Vec& M, const CNNLayer& L, const Vec& rj)
	{
		Vec ej;
		local::PoolGuard<F> g(ej);
		EqPoly<F>::evals(ej, rj);
		clearTable(M, L.in.paddedSize());
		size_t f = 0;
		for (size_t ci = 0; ci < L.in.c; ci++) {
			for (size_t y = 0; y < L.in.h; y++) {
				F *p = &M[L.in.index(ci, y, 0)];
				for (size_t x = 0; x < L.in.w; x++) p[x] = ej[f++];
			}
		}
	}
public:
	// pack and commit the weights. return false if the sizes are wrong
	static bool setupModel(ProverModel& pm, const CommitmentKey<G>& ck, const Model& model, const CNNWeights& weights)
	{
		if (!model.isValid() || !checkWeights(model, weights)) return false;
		if (ck.size() < model.keySize()) return false;
		const size_t n = model.layers.size();
		clearTable(pm.poly, model.layModel.size());
		pm.Wm.assign(n, DenseMatrix<F>());
		pm.bias.assign(n, Vec());
		Vec t;
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = model.layers[l];
			if (!L.isLinear()) continue;
			DenseMatrix<F>& M = pm.Wm[l];
			if (L.type == CNNLayer::Dense) {
				M.rows = L.out.c;
				M.cols = L.numCols();
				toField(M.v, weights.W[l]);
			} else {
				M.resize(L.out.c, L.numCols());
				size_t pos = 0;
				for (size_t o = 0; o < L.out.c; o++) {
					for (size_t ci = 0; ci < L.in.c; ci++) {
						for (size_t dy = 0; dy < L.kh; dy++) {
							for (size_t dx = 0; dx < L.kw; dx++) M(o, L.kernelIndex(ci, dy, dx)) = F(weights.W[l][pos++]);
						}
					}
				}
			}
			local::PoolGuard<F> gt(t);
			M.getTable(t);
			model.layModel.set(pm.poly, model.slotW[l], t.data(), t.size());
			toField(pm.bias[l], weights.bias[l]);
			model.layModel.set(pm.poly, model.slotB[l], pm.bias[l].data(), pm.bias[l].size());
		}
		pm.weights = weights;
		return commitTable(pm.comm, ck, pm.poly);
	}
	/*
		the range of the public input: [-2^(bits - 1), 2^(bits - 1)), which is that of the outputs of the layers.
		The max pooling (out - in_k in [0, 2^bits) means out >= in_k) and the requantization (the equation of z holds over the integers)
		assume that the inputs are small integers, so eval, prove and verify reject the others.
	*/
	static bool isInputInRange(const Model& model, const IntVec& input)
	{
		if (model.bits == 0 || model.bits > 62) return false;
		const int64_t half = int64_t(1) << (model.bits - 1);
		for (size_t i = 0; i < input.size(); i++) {
			if (input[i] < -half || input[i] >= half) return false;
		}
		return true;
	}
	// output = model(input) without the proof. return false if a value is out of the range
	static bool eval(IntVec& output, const Model& model, const CNNWeights& weights, const IntVec& input)
	{
		if (!model.isValid() || !checkWeights(model, weights) || input.size() != model.numIn()) return false;
		if (!isInputInRange(model, input)) return false;
		IntVec x;
		model.input.toTable(x, input);
		LayerInt r;
		for (size_t l = 0; l < model.layers.size(); l++) {
			if (!evalLayer(r, model.layers[l], model.bits, weights.W[l], weights.bias[l], x)) return false;
			x.swap(r.out);
		}
		model.layers.back().out.toFlat(output, x);
		return true;
	}
	/*
		the witness of the prover: output = model(input) is computed.
		return false if the sizes are wrong or a value is out of the range of a layer
	*/
	static bool makeState(ProverState& st, IntVec& output, const Model& model, const ProverModel& pm, const IntVec& input)
	{
		if (!model.isValid() || !checkWeights(model, pm.weights)) return false;
		const size_t n = model.layers.size();
		if (pm.Wm.size() != n || pm.bias.size() != n || pm.poly.size() != model.layModel.size()) return false;
		if (input.size() != model.numIn() || !isInputInRange(model, input)) return false;
		// the witnesses of the layers. act[l] is the table of the input of the layer l
		std::vector<LayerWit>& w = st.w;
		std::vector<Vec>& act = st.act;
		w.assign(n, LayerWit());
		act.assign(n + 1, Vec());
		{
			IntVec x;
			model.input.toTable(x, input);
			toField(act[0], x);
			LayerInt r;
			for (size_t l = 0; l < n; l++) {
				if (!evalLayer(r, model.layers[l], model.bits, pm.weights.W[l], pm.weights.bias[l], x)) return false;
				toField(act[l + 1], r.out);
				if (model.layers[l].isLinear()) {
					toField(w[l].q, r.q);
					w[l].lo.resize(r.lo.size());
					for (size_t k = 0; k < r.lo.size(); k++) toField(w[l].lo[k], r.lo[k]);
				}
				x.swap(r.out);
			}
			model.layers.back().out.toFlat(output, x);
		}
		Cols& wc = st.wc;
		Vec& m = st.m;
		Vec& polyWit = st.polyWit;
		makeLookupWitness(wc, model, w, act);
		if (!LogUpProof<F>::computeMultiplicities(m, wc, model.table)) return false;
		clearTable(polyWit, model.layWit.size());
		for (size_t l = 0; l < n; l++) {
			if (l > 0) model.layWit.set(polyWit, model.slotAct[l], act[l].data(), act[l].size());
			if (!model.layers[l].isLinear()) continue;
			model.layWit.set(polyWit, model.slotQ[l], w[l].q.data(), w[l].q.size());
			for (size_t k = 0; k < w[l].lo.size(); k++) model.layWit.set(polyWit, model.slotLo[l][k], w[l].lo[k].data(), w[l].lo[k].size());
		}
		model.layWit.set(polyWit, model.slotM, m.data(), m.size());
		return true;
	}
	// the statement and the commitment of the witness
	static void startTranscript(Transcript<F>& T, const Model& model, const G& commModel, const Vec& in, const Vec& out, const G& commWit)
	{
		absorbStatement(T, model, commModel, in, out);
		T.absorbPoint("wit", commWit);
	}
	/*
		the prover of the interactive part (the transcript is after startTranscript): st.wc is cleared.
		rho: the point of the evaluations core.open.evals of st.polyWit and pm.poly
	*/
	static bool proveCore(CNNCoreProof<F>& core, Vec& rho, ProverState& st, const Model& model, const ProverModel& pm, Transcript<F>& T)
	{
		const size_t n = model.layers.size();
		std::vector<LayerWit>& w = st.w;
		std::vector<Vec>& act = st.act;
		Cols& wc = st.wc;
		const Vec& m = st.m;
		// the lookup
		Vec rw, rt;
		if (!core.logup.prove(rw, rt, wc, model.table, m, T)) return false;
		wc.clear();
		// the claims at ri of the layers
		core.layer.clear();
		core.layer.resize(n);
		std::vector<Vec> ri(n);
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = model.layers[l];
			const size_t P = L.out.paddedSize();
			Vec& ev = core.layer[l].ev;
			ri[l] = suffix(rw, L.outVars());
			Vec e;
			local::PoolGuard<F> ge(e);
			EqPoly<F>::evals(e, ri[l]);
			if (L.isLinear()) {
				ev.push_back(local::matDot(w[l].q.data(), e.data(), P));
				ev.push_back(local::matDot(act[l + 1].data(), e.data(), P));
				ev.push_back(evalAt(pm.bias[l], part(ri[l], 0, L.rowVars())));
				for (size_t k = 0; k < w[l].lo.size(); k++) ev.push_back(local::matDot(w[l].lo[k].data(), e.data(), P));
			} else {
				ev.push_back(local::matDot(act[l + 1].data(), e.data(), P));
				Vec g;
				for (int k = 0; k < 4; k++) {
					poolGather(g, L, act[l], k);
					ev.push_back(local::matDot(g.data(), e.data(), P));
				}
			}
			T.absorb("y", ev);
		}
		// the claims of the two packed polynomials. The input and the output are public
		Claims cm, cw;
		cw.push_back(Claim(model.slotM, rt, core.logup.evalM));
		auto addAct = [&](size_t a, const Vec& point, const F& value) {
			if (a > 0 && a < n) cw.push_back(Claim(model.slotAct[a], point, value));
		};
		for (size_t l = 0; l < n; l++) {
			const CNNLayer& L = model.layers[l];
			CNNLayerProof<F>& p = core.layer[l];
			if (!L.isLinear()) {
				// sum_i eq~(tau, i) prod_k (out - in_k)(i) = 0
				Vec tau(L.outVars());
				T.squeeze("pt", tau.data(), tau.size());
				std::vector<Vec> D(4);
				for (int k = 0; k < 4; k++) {
					poolGather(D[k], L, act[l], k);
					for (size_t i = 0; i < D[k].size(); i++) F::sub(D[k][i], act[l + 1][i], D[k][i]);
				}
				Vec s, d;
				F zero;
				zero.clear();
				if (!p.sc.proveProdWithEq(s, d, zero, tau, D, T)) return false;
				const F outS = evalAt(act[l + 1], s);
				p.ev.push_back(outS);
				for (int k = 0; k < 4; k++) p.ev.push_back(outS - d[k]);
				T.absorb("pz", &p.ev[5], 5);
				addAct(l + 1, ri[l], p.ev[0]);
				addAct(l + 1, s, p.ev[5]);
				for (int k = 0; k < 4; k++) {
					addAct(l, L.poolPoint(ri[l], k), p.ev[1 + k]);
					addAct(l, L.poolPoint(s, k), p.ev[6 + k]);
				}
				continue;
			}
			// the product
			DenseMatrix<F> X;
			if (L.type == CNNLayer::Dense) {
				X.rows = L.numCols();
				X.cols = 1;
				L.in.toFlat(X.v, act[l]);
			} else {
				convBind(X, L, act[l], ri[l]);
			}
			const Vec rk;
			Vec rj;
			F claim;
			if (!p.mm.prove(rj, claim, pm.Wm[l], X, part(ri[l], 0, L.rowVars()), rk, T)) return false;
			cm.push_back(Claim(model.slotW[l], weightPoint(L, ri[l], rj), p.mm.evalA));
			cm.push_back(Claim(model.slotB[l], part(ri[l], 0, L.rowVars()), p.ev[2]));
			cw.push_back(Claim(model.slotQ[l], ri[l], p.ev[0]));
			for (size_t k = 0; k < L.numLimbs(); k++) cw.push_back(Claim(model.slotLo[l][k], ri[l], p.ev[3 + k]));
			addAct(l + 1, ri[l], p.ev[1]);
			if (!L.hasReindex()) {
				addAct(l, rj, p.mm.evalB);
				continue;
			}
			// the second sum-check: the claim of X at rj is that of the input at s
			Vec M;
			if (L.type == CNNLayer::Dense) {
				reindexMask(M, L, rj);
			} else {
				convMask(M, L, ri[l], rj);
			}
			MultilinearPoly<F> pa(act[l]), pb(std::move(M));
			Vec s;
			F e2[2];
			if (!p.sc.proveQuadProd(s, e2, p.mm.evalB, pa, pb, T)) return false;
			p.ev.push_back(e2[0]);
			T.absorb("px", e2[0]);
			addAct(l, s, e2[0]);
		}
		const std::vector<const PackedLayout*> lay = { &model.layWit, &model.layModel };
		const std::vector<Claims> claims = { cw, cm };
		const std::vector<const std::vector<F>*> poly = { &st.polyWit, &pm.poly };
		return core.open.prove(rho, lay, claims, poly, T);
	}
	/*
		prover: output = model(input) is computed.
		return false if the sizes are wrong or a value is out of the range of a layer
	*/
	static bool prove(Proof& proof, IntVec& output, const CommitmentKey<G>& ck, const ProverKey& pk, const Model& model, const ProverModel& pm, const IntVec& input)
	{
		if (ck.size() < model.keySize()) return false;
		ProverState st;
		if (!makeState(st, output, model, pm, input)) return false;
		if (!commitTable(proof.commWit, ck, st.polyWit)) return false;
		Transcript<F> T("CNNArgument");
		startTranscript(T, model, pm.comm, st.act[0], st.act.back(), proof.commWit);
		Vec rho;
		if (!proveCore(proof.core, rho, st, model, pm, T)) return false;
		// one opening for the two polynomials
		const std::vector<const std::vector<F>*> poly = { &st.polyWit, &pm.poly };
		const std::vector<G> comm = { proof.commWit, pm.comm };
		return PackedOpening<F, G, EE>::prove(proof.ee, ck, pk, rho, proof.core.open.evals, poly, comm, T);
	}
	// the tables of the public input and output. return false if the input is out of the range
	static bool makePublic(Vec& in, Vec& out, const Model& model, const IntVec& input, const IntVec& output)
	{
		if (!model.isValid() || input.size() != model.numIn() || output.size() != model.numOut()) return false;
		if (!isInputInRange(model, input)) return false;
		IntVec t;
		model.input.toTable(t, input);
		toField(in, t);
		model.layers.back().out.toTable(t, output);
		toField(out, t);
		return true;
	}
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const Model& model, const G& commModel, const IntVec& input, const IntVec& output)
	{
		Vec in, out;
		if (!makePublic(in, out, model, input, output)) return false;
		if (!commModel.isValid() || !proof.commWit.isValid()) return false;
		Transcript<F> T("CNNArgument");
		startTranscript(T, model, commModel, in, out, proof.commWit);
		Vec rho;
		if (!Core::verify(rho, proof.core, model, in, out, T)) return false;
		const std::vector<G> comm = { proof.commWit, commModel };
		return PackedOpening<F, G, EE>::verify(proof.ee, vk, ck, rho, proof.core.open.evals, comm, T);
	}
};

} // mzkp
