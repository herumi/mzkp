#pragma once
/**
	@file
	@brief zero-knowledge argument for a quantized convolutional neural network (CNNArgument of spartan/cnn.hpp made zero-knowledge)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The statement is that of CNNArgument : output = model(input) for the committed weights and the public input and output.
	The proof reveals nothing about the weights and the values of the hidden layers.

	The interactive part of CNNArgument (the lookup, the sum-checks, the reduction of the claims : CNNCore) is compiled by commit-and-prove.
	1. The commitments of the two packed polynomials are blinded : Com(P) + r h (h of the commitment key).
	2. The prover runs the prover of CNNCore, and sends a Pedersen commitment of each message (the field elements between two challenges)
	   instead of the message : seg_j = sum_k m_{j,k} G_k + r_j h with the same generators G_k for all j.
	   The challenges are made from these commitments and the lengths of the messages (TranscriptHook).
	3. The verifier of CNNCore runs with the symbolic field elements (spartan/sym.hpp), where the messages are variables :
	   its checks become an R1CS over the messages and the auxiliary variables (the products). Its matrices depend on the challenges.
	   The prover commits the witness W of the R1CS (commW) and proves it by DirectSNARK, which is zero-knowledge.
	4. linking : W must hold the messages of the commitments seg_j. After commW, the challenges x and y are taken,
	   S = sum_{j,k} x^j y^k m_{j,k} is sent, the row "sum_{j,k} x^j y^k W_{j,k} = S" is added to the R1CS, and
	   a sigma protocol shows that sum_j x^j seg_j is a commitment of a vector v with sum_k y^k v_k = S.
	   The last message is a random element only for this, so S is uniformly random.
	5. the opening : the claims are the evaluations e_w and e_m (messages, hidden) of the two polynomials at rho.
	   The prover commits a uniformly random polynomial M (commMask, blinded) and sends m = M(rho) as a message.
	   After the challenge c, P* = M + c (P_w + g P_m), its evaluation v* at rho and its blinding factor are revealed and
	   P* is opened by the evaluation argument. The R1CS has the constraint v* = m + c (e_w + g e_m).
	   P* is uniformly random, so the opening reveals nothing.
	The proof has the sizes of the messages (the skeleton of the proof of CNNCore) instead of their values.

	soundness : each message is fixed by its commitment before the next challenge (the binding of the Pedersen commitment
	with the generators G_k and h), the sigma protocol and the random x, y force W to hold them, and the R1CS is the verifier of CNNCore.
	- binding : it is that no nontrivial relation among G_k and h is found. For a KZG key (G_k = tau^k G) it is the q-DL assumption,
	  which is that of the binding of KZG, so the key adds no assumption (h is derived independently of the SRS).
	- linking : the special soundness of the sigma protocol gives an opening (v, rv) of sum_j x^j seg_j with sum_k y^k v_k = S.
	  With the row of the R1CS and the random y, v_k = sum_{j : len_j > k} x^j W_{j,k} for all k, so the elements of the opening
	  after the length of a message are zero. The openings of each seg_j are extracted by rewinding :
	  numSeg accepting transcripts of distinct x (two challenges of the sigma protocol for each) and the inverse of the Vandermonde matrix.
	  The extractor loses a polynomial factor.
	zero knowledge : the commitments are perfectly hiding, S and P* are uniformly random, the sigma protocol is honest-verifier
	zero-knowledge, and DirectSNARK is zero-knowledge.
	- It is in the programmable random oracle model as usual for Fiat-Shamir : the simulator programs the oracle for
	  the challenge c (commMask is sent before it), the challenge of the sigma protocol, and the folding challenge of DirectSNARK.
	- S is uniformly random only if x != 0 (the coefficient of the last message is a power of x). The prover fails for x = 0 (probability 1/p).

	The commitment of the model is hiding, so the verifier can not recompute it from the weights : as in CNNArgument, it is not checked that
	the committed polynomial is a well-formed model (zero in the padded entries, small integers), and the function which is proved is that of
	the committed polynomial. The commitment must come from a party the verifier trusts, or the well-formedness must be shown by another proof
	(not implemented, see spartan/cnn.hpp).
	The prover fails if a value of a hidden layer is out of the range of the quantization, which reveals this fact for the input.

	The verifier key is that of CNNArgument. The prover key has the tables of the fixed bases for the commitments of the messages.
	The model must be committed by ZKCNNArgumentT::setupModel.
*/
#include <mzkp/spartan/cnn.hpp>
#include <mzkp/spartan/sym.hpp>
#include <mzkp/direct.hpp>
#include <mcl/window_method.hpp>
#include <memory>

namespace mzkp {

template<class E, class EE = IPA<typename E::Point> >
struct ZKCNNArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef Sym<F> S;
	typedef CNNArgumentT<E, EE> Base;
	typedef CNNModel<F> Model;
	typedef RelaxedR1CSSNARK<E, EE> Snark;
	typedef DirectSNARKT<E, Snark> Direct;
	typedef DirectPublicParamsT<E> DirectPP;
	typedef typename EE::VerifierKey VerifierKey;
	typedef std::vector<F> Vec;
	typedef std::vector<int64_t> IntVec;
	static constexpr size_t MaxMsgLen = 64; // the maximum number of the elements of a message
	static constexpr size_t MaxSkel = size_t(1) << 22;

	/*
		the tables of the fixed bases for the commitments of the messages :
		the first NumBase generators and h of the commitment key (a prover commits several hundreds of short messages one by one)
	*/
	struct FixedBase {
		static constexpr size_t NumBase = 8;
		static constexpr size_t WinSize = 8;
		mcl::fp::WindowMethod<G> win[NumBase + 1]; // win[NumBase] is for h
		size_t n;
		FixedBase() : n(0) {}
		void init(const CommitmentKey<G>& ck)
		{
			n = (std::min<size_t>)(NumBase, ck.size());
			const size_t bitSize = F::getBitSize();
			parallelFor(n + 1, 1, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					if (i < n) {
						win[i].init(ck.gen[i], bitSize, WinSize);
					} else {
						win[NumBase].init(ck.h, bitSize, WinSize);
					}
				}
			});
		}
		// C = sum_{k < len} v[k] gen[k] + r h for len <= n
		void commit(G& C, const F *v, size_t len, const F& r) const
		{
			G t;
			win[NumBase].mul(C, r);
			for (size_t k = 0; k < len; k++) {
				win[k].mul(t, v[k]);
				C += t;
			}
		}
	};
	struct ProverKey {
		typename EE::ProverKey ee;
		std::shared_ptr<FixedBase> fb;
	};

	// the model of the prover : comm is the blinded commitment
	struct ProverModel {
		typename Base::ProverModel pm;
		F blind;
		G comm;
	};
	struct Proof {
		G commWit; // blinded
		std::vector<uint8_t> skel; // the proof of CNNCore without the values
		std::vector<G> segs; // the commitments of the messages
		G commMask; // the commitment of the mask polynomial (blinded)
		F evalStar, blindStar; // the evaluation at rho and the blinding factor of the masked polynomial
		typename EE::Proof ee; // the opening of the masked polynomial
		// linking
		F sum;
		G dotD;
		F dotBeta;
		Vec dotZ;
		F dotZr;
		Direct snark; // the R1CS of the verifier of CNNCore
		void save(local::Writer& w) const
		{
			w.writeElem(commWit);
			w.writeU64(skel.size());
			w.write(skel.data(), skel.size());
			w.writeVec(segs);
			w.writeElem(commMask);
			w.writeElem(evalStar);
			w.writeElem(blindStar);
			ee.save(w);
			w.writeElem(sum);
			w.writeElem(dotD);
			w.writeElem(dotBeta);
			w.writeVec(dotZ);
			w.writeElem(dotZr);
			const size_t n = snark.getSerializedByteSize();
			w.writeU64(n);
			if (w.buf) {
				if (!w.ok || w.pos + n > w.maxSize || snark.serialize(w.buf + w.pos, n) != n) {
					w.ok = false;
					return;
				}
			}
			w.pos += n;
		}
		void load(local::Reader& r)
		{
			r.readElem(commWit);
			size_t n = r.readLen(1);
			if (!r.ok || n > MaxSkel) {
				r.fail();
				return;
			}
			skel.resize(n);
			r.read(skel.data(), n);
			r.readVec(segs);
			r.readElem(commMask);
			r.readElem(evalStar);
			r.readElem(blindStar);
			ee.load(r);
			r.readElem(sum);
			r.readElem(dotD);
			r.readElem(dotBeta);
			r.readVec(dotZ);
			r.readElem(dotZr);
			n = r.readLen(1);
			if (!r.ok || snark.deserialize(r.buf + r.pos, n) != n) {
				r.fail();
				return;
			}
			r.pos += n;
		}
		size_t getSerializedByteSize() const
		{
			local::Writer w(0, 0);
			save(w);
			return w.pos;
		}
	};
	/*
		an upper bound of the size of the skeleton of a proof for the model.
		The skeleton is read before the checks of its sizes, and each byte of it may become a variable,
		so the verifier rejects a longer one at first (the limit of Proof::load is that of the format, which is much larger).
		v bounds the number of the rounds of every sum-check. A round is at most 8 + 5 bytes (the length and the coefficients of degree <= 5).
		- the lookup : two FracSumProof of at most v layers, the layer i has i rounds : less than 2 * 13 * v^2 / 2 + O(v)
		- a layer : ev (at most 3 + MaxMsgLen elements), and two sum-checks of at most v rounds
		- the opening : a sum-check of at most v rounds
	*/
	static size_t maxSkelSize(const Model& model)
	{
		size_t n = (std::max)(model.keySize(), model.layLook.size());
		n = (std::max)(n, model.input.paddedSize());
		if (!model.table.empty()) n = (std::max)(n, model.table[0].size());
		const size_t v = log2ceil(n) + 2;
		return 32 * v * v + model.layers.size() * (32 * v + 256) + 1024;
	}
	static bool setup(ProverKey& pk, VerifierKey& vk, const CommitmentKey<G>& ck)
	{
		if (!Base::setup(pk.ee, vk, ck)) return false;
		pk.fb = std::make_shared<FixedBase>();
		pk.fb->init(ck);
		return true;
	}
	// pack and commit the weights with a random blinding factor
	static bool setupModel(ProverModel& pm, const CommitmentKey<G>& ck, const Model& model, const CNNWeights& weights)
	{
		if (!Base::setupModel(pm.pm, ck, model, weights)) return false;
		pm.blind.setByCSPRNG();
		G t;
		G::mul(t, ck.h, pm.blind);
		pm.comm = pm.pm.comm + t;
		return true;
	}
	static bool eval(IntVec& output, const Model& model, const CNNWeights& weights, const IntVec& input)
	{
		return Base::eval(output, model, weights, input);
	}
private:
	/*
		a message is absorbed as its length and its commitment :
		the length is fixed before the next challenge as the value is (the skeleton of the proof is not absorbed by itself).
	*/
	static void absorbSeg(Transcript<F>& T, std::string_view label, size_t n, const G& C)
	{
		const uint64_t n64 = n;
		T.absorbBytes(label, &n64, sizeof(n64));
		T.absorbPoint(label, C);
	}
	// the prover commits each message and absorbs the commitment
	struct Hook : TranscriptHook<F> {
		const CommitmentKey<G>& ck;
		const FixedBase *fb;
		Vec msg, blinds;
		std::vector<G> segs;
		std::vector<size_t> sizes;
		bool ok;
		Hook(const CommitmentKey<G>& ck, const FixedBase *fb) : ck(ck), fb(fb), ok(true) {}
		void absorb(Transcript<F>& T, std::string_view label, const F *v, size_t n)
		{
			G C;
			F r;
			r.setByCSPRNG();
			if (fb && n <= fb->n) {
				fb->commit(C, v, n, r);
			} else if (n > MaxMsgLen || !ck.commit(C, v, n, r)) {
				ok = false;
				C.clear();
			}
			msg.insert(msg.end(), v, v + n);
			blinds.push_back(r);
			segs.push_back(C);
			sizes.push_back(n);
			absorbSeg(T, label, n, C);
		}
	};
	// the symbolic verifier takes the commitments of the messages
	struct IO : SymIO<F> {
		Transcript<F>& T;
		const std::vector<G>& segs;
		size_t pos;
		IO(Transcript<F>& T, const std::vector<G>& segs) : T(T), segs(segs), pos(0) {}
		bool absorbMessage(std::string_view label, size_t n)
		{
			if (n > MaxMsgLen || pos >= segs.size()) return false;
			absorbSeg(T, label, n, segs[pos++]);
			return true;
		}
		void squeeze(std::string_view label, F& out) { T.squeeze(label, out); }
	};
	// the result of the symbolic verifier
	struct Replay {
		SymCtx<F> ctx;
		Vec rho;
		F g, c; // the challenges of the opening
	};
	static void toSym(std::vector<S>& y, const Vec& x)
	{
		y.resize(x.size());
		for (size_t i = 0; i < x.size(); i++) y[i] = S(x[i]);
	}
	/*
		the verifier up to the last message (the prover runs this too) :
		the constraints of the verifier of CNNCore and of the opening are recorded in R.ctx.
		T is the transcript before startTranscript, and it is after the last message at the end.
	*/
	static bool replay(Replay& R, const Proof& proof, const Model& model, const G& commModel, const Vec& in, const Vec& out, Transcript<F>& T)
	{
		if (proof.skel.size() > maxSkelSize(model)) return false;
		Base::startTranscript(T, model, commModel, in, out, proof.commWit);
		IO io(T, proof.segs);
		SymCtx<F>& ctx = R.ctx;
		ctx.io = &io;
		struct Reset {
			SymCtx<F>& ctx;
			~Reset() { ctx.io = 0; }
		} reset = { ctx };
		SymScope<F> scope(ctx);
		CNNCoreProof<S> core;
		{
			local::Reader rd(proof.skel.data(), proof.skel.size());
			core.load(rd);
			if (!rd.ok || rd.pos != proof.skel.size() || !ctx.ok) return false;
		}
		CNNModel<S> ms;
		if (!model.copyTo(ms)) return false;
		std::vector<S> inS, outS, rhoS;
		toSym(inS, in);
		toSym(outS, out);
		Transcript<S> TS(ctx);
		if (!CNNCore<S>::verify(rhoS, core, ms, inS, outS, TS)) return false;
		if (!ctx.ok || core.open.evals.size() != 2) return false;
		R.rho.resize(rhoS.size());
		for (size_t i = 0; i < rhoS.size(); i++) {
			if (!rhoS[i].isConst()) return false;
			R.rho[i] = rhoS[i].c;
		}
		// the opening : v* = m + c (e_w + g e_m)
		T.squeeze("og", R.g);
		T.absorbPoint("zm", proof.commMask);
		S m;
		if (!ctx.newVar(m)) return false;
		TS.absorb("zv", m);
		T.squeeze("zg", R.c);
		{
			const F v[2] = { proof.evalStar, proof.blindStar };
			T.absorb("zs", v, 2);
		}
		{
			S e = core.open.evals[1];
			e *= S(R.g);
			e += core.open.evals[0];
			e *= S(R.c);
			e += m;
			if (e != S(proof.evalStar)) return false;
		}
		// the random message for the linking
		S b;
		if (!ctx.newVar(b)) return false;
		TS.absorb("zb", b);
		return ctx.ok && io.pos == proof.segs.size();
	}
	/*
		the challenges x, y of the linking and the coefficients x^j y^k of the messages (in the order of the message variables).
		xPow[j] = x^j for the messages j. The row sum_i coef[i] W[i] = sum is added to ctx.
		T has absorbed commW.
	*/
	static bool addLinking(Vec& xPow, F& y, Vec& coef, SymCtx<F>& ctx, const F& sum, Transcript<F>& T)
	{
		F x;
		T.squeeze("zx", x);
		T.squeeze("zy", y);
		T.absorb("zS", sum);
		const size_t numSeg = ctx.segSize.size();
		xPow.resize(numSeg);
		coef.resize(ctx.numMsg());
		F px = 1;
		size_t pos = 0;
		for (size_t j = 0; j < numSeg; j++) {
			xPow[j] = px;
			F t = px;
			for (size_t k = 0; k < ctx.segSize[j]; k++) {
				coef[pos++] = t;
				t *= y;
			}
			px *= x;
		}
		if (pos != coef.size()) return false;
		// the row is made directly (not by the sums of Sym, which would cost the square of the number of the messages)
		S lc;
		lc.c = -sum;
		std::vector<typename S::Term> terms(coef.size());
		for (size_t i = 0; i < coef.size(); i++) terms[i] = typename S::Term(ctx.msgId[i], coef[i]);
		std::sort(terms.begin(), terms.end(), [](const typename S::Term& a, const typename S::Term& b) { return a.first < b.first; });
		for (size_t i = 0; i < terms.size(); i++) {
			if (!terms[i].second.isZero()) lc.t.push_back(terms[i]);
		}
		typename SymCtx<F>::Con con;
		con.a = lc;
		con.b = S(1);
		ctx.cons.push_back(con);
		return true;
	}
	// the maximum size of the messages
	static size_t maxLen(const SymCtx<F>& ctx)
	{
		size_t n = 0;
		for (size_t i = 0; i < ctx.segSize.size(); i++) n = (std::max)(n, ctx.segSize[i]);
		return n;
	}
	// the parameters of DirectSNARK for the R1CS of ctx (the first generators and h of ck)
	static bool makeDirect(DirectPP& pp, typename Direct::ProverKey *dpk, typename Direct::VerifierKey& dvk, const SymCtx<F>& ctx, const CommitmentKey<G>& ck)
	{
		if (!ctx.getShape(pp.shape)) return false;
		const size_t n = pp.shape.paddedNumCons();
		if (ck.size() < n) return false;
		pp.ck.gen.assign(ck.gen.begin(), ck.gen.begin() + n);
		pp.ck.h = ck.h;
		pp.ck.kzgG2 = ck.kzgG2;
		pp.computeDigest();
		typename Direct::ProverKey tmp;
		return Direct::setup(dpk ? *dpk : tmp, dvk, pp);
	}
	// C = commMask + c (commWit + g commModel) - blindStar h
	static void maskedCommitment(G& C, const Proof& proof, const G& commModel, const F& g, const F& c, const G& h)
	{
		G t;
		G::mul(t, commModel, g);
		t += proof.commWit;
		G::mul(C, t, c);
		C += proof.commMask;
		G::mul(t, h, proof.blindStar);
		C -= t;
	}
public:
	/*
		prover : output = model(input) is computed.
		return false if the sizes are wrong or a value is out of the range of a layer
	*/
	static bool prove(Proof& proof, IntVec& output, const CommitmentKey<G>& ck, const ProverKey& pk, const Model& model, const ProverModel& pm, const IntVec& input)
	{
		if (ck.size() < model.keySize() || ck.size() < MaxMsgLen) return false;
		typename Base::ProverState st;
		if (!Base::makeState(st, output, model, pm.pm, input)) return false;
		F zero;
		zero.clear();
		F blindWit;
		blindWit.setByCSPRNG();
		if (!ck.commit(proof.commWit, st.polyWit, blindWit)) return false;
		const Vec in = st.act[0];
		const Vec out = st.act.back();
		Transcript<F> T("ZKCNNArgument");
		Base::startTranscript(T, model, pm.comm, in, out, proof.commWit);
		Hook hook(ck, pk.fb.get());
		T.setHook(&hook);
		CNNCoreProof<F> core;
		Vec rho;
		if (!Base::proveCore(core, rho, st, model, pm.pm, T)) return false;
		// the skeleton of the proof of CNNCore
		{
			local::Writer w0(0, 0);
			w0.skeleton = true;
			core.save(w0);
			proof.skel.resize(w0.pos);
			local::Writer w(proof.skel.data(), proof.skel.size());
			w.skeleton = true;
			core.save(w);
			if (!w.ok) return false;
		}
		// the opening : P* = M + c (P_w + g P_m)
		const size_t N = size_t(1) << rho.size();
		F g, c;
		T.squeeze("og", g);
		Vec M;
		local::PoolGuard<F> gM(M);
		local::poolTake(M, N);
		if (!local::fillRandom(M.data(), N)) return false;
		F blindMask;
		blindMask.setByCSPRNG();
		if (!ck.commit(proof.commMask, M, blindMask)) return false;
		T.absorbPoint("zm", proof.commMask);
		const F m = LogUpProof<F>::evalPadded(M, rho);
		T.absorb("zv", m); // a message
		T.squeeze("zg", c);
		{
			const Vec& pw = st.polyWit;
			const Vec& pmod = pm.pm.poly;
			F *pM = M.data();
			parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t x = begin; x < end; x++) {
					t.clear();
					if (x < pmod.size()) F::mul(t, pmod[x], g);
					if (x < pw.size()) t += pw[x];
					t *= c;
					pM[x] += t;
				}
			});
		}
		proof.evalStar = m + c * (core.open.evals[0] + g * core.open.evals[1]);
		proof.blindStar = blindMask + c * (blindWit + g * pm.blind);
		T.setHook(0);
		{
			const F v[2] = { proof.evalStar, proof.blindStar };
			T.absorb("zs", v, 2);
		}
		// the random message for the linking
		T.setHook(&hook);
		{
			F b;
			b.setByCSPRNG();
			T.absorb("zb", b);
		}
		T.setHook(0);
		if (!hook.ok) return false;
		proof.segs = hook.segs;
		// the R1CS of the verifier
		Replay R;
		{
			Transcript<F> T2("ZKCNNArgument");
			if (!replay(R, proof, model, pm.comm, in, out, T2)) return false;
		}
		SymCtx<F>& ctx = R.ctx;
		if (ctx.segSize != hook.sizes || R.rho != rho) return false;
		Vec W;
		if (!ctx.computeWitness(W, hook.msg)) return false;
		F blindW;
		blindW.setByCSPRNG();
		G commW;
		if (!ck.commit(commW, W, blindW)) return false;
		T.absorbPoint("zw", commW);
		// linking
		Vec xPow, coef;
		F y;
		{
			// sum is needed before the transcript gives x and y : the challenges do not depend on it (it is absorbed after them)
			Transcript<F> T3 = T;
			F x;
			T3.squeeze("zx", x);
			T3.squeeze("zy", y);
			// sum is uniformly random by the coefficient x^(numSeg - 1) of the last message : x = 0 would reveal a combination of the first message
			if (x.isZero()) return false;
			proof.sum.clear();
			F px = 1;
			size_t pos = 0;
			for (size_t j = 0; j < hook.sizes.size(); j++) {
				F t = px;
				for (size_t k = 0; k < hook.sizes[j]; k++) {
					proof.sum += t * hook.msg[pos++];
					t *= y;
				}
				px *= x;
			}
		}
		if (!addLinking(xPow, y, coef, ctx, proof.sum, T)) return false;
		{
			// sum_j x^j seg_j is the commitment of v with the blinding factor rv, and sum_k y^k v_k = sum
			const size_t L = maxLen(ctx);
			Vec v(L), d(L);
			for (size_t k = 0; k < L; k++) {
				v[k].clear();
				d[k].setByCSPRNG();
			}
			F rv, rd;
			rv.clear();
			rd.setByCSPRNG();
			size_t pos = 0;
			for (size_t j = 0; j < hook.sizes.size(); j++) {
				for (size_t k = 0; k < hook.sizes[j]; k++) v[k] += xPow[j] * hook.msg[pos++];
				rv += xPow[j] * hook.blinds[j];
			}
			if (!ck.commit(proof.dotD, d, rd)) return false;
			proof.dotBeta.clear();
			F py = 1;
			for (size_t k = 0; k < L; k++) {
				proof.dotBeta += d[k] * py;
				py *= y;
			}
			T.absorbPoint("zD", proof.dotD);
			T.absorb("zB", proof.dotBeta);
			F e;
			T.squeeze("zc", e);
			proof.dotZ.resize(L);
			for (size_t k = 0; k < L; k++) proof.dotZ[k] = e * v[k] + d[k];
			proof.dotZr = e * rv + rd;
		}
		// the SNARK
		{
			DirectPP pp;
			typename Direct::ProverKey dpk;
			typename Direct::VerifierKey dvk;
			if (!makeDirect(pp, &dpk, dvk, ctx, ck)) return false;
			const Vec X;
			if (!proof.snark.prove(pp, dpk, W, X, 0, &blindW)) return false;
			if (proof.snark.commW != commW) return false;
		}
		// the opening of the masked polynomial
		G C;
		maskedCommitment(C, proof, pm.comm, g, c, ck.h);
		return EE::prove(proof.ee, ck, pk.ee, T, C, M, rho, proof.evalStar);
	}
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const Model& model, const G& commModel, const IntVec& input, const IntVec& output)
	{
		Vec in, out;
		if (!Base::makePublic(in, out, model, input, output)) return false;
		if (!commModel.isValid() || !proof.commWit.isValid() || !proof.commMask.isValid() || !proof.dotD.isValid() || !proof.snark.commW.isValid()) return false;
		for (size_t i = 0; i < proof.segs.size(); i++) {
			if (!proof.segs[i].isValid()) return false;
		}
		if (ck.size() < MaxMsgLen) return false;
		Transcript<F> T("ZKCNNArgument");
		Replay R;
		if (!replay(R, proof, model, commModel, in, out, T)) return false;
		SymCtx<F>& ctx = R.ctx;
		T.absorbPoint("zw", proof.snark.commW);
		Vec xPow, coef;
		F y;
		if (!addLinking(xPow, y, coef, ctx, proof.sum, T)) return false;
		{
			const size_t L = maxLen(ctx);
			if (proof.dotZ.size() != L || xPow.size() != proof.segs.size()) return false;
			T.absorbPoint("zD", proof.dotD);
			T.absorb("zB", proof.dotBeta);
			F e;
			T.squeeze("zc", e);
			// Com(z, zr) = e sum_j x^j seg_j + D
			G lhs, rhs;
			if (!ck.commit(lhs, proof.dotZ, proof.dotZr)) return false;
			local::msm(rhs, proof.segs.data(), xPow.data(), xPow.size());
			G::mul(rhs, rhs, e);
			rhs += proof.dotD;
			if (lhs != rhs) return false;
			// sum_k y^k z_k = e sum + beta
			F s, py = 1;
			s.clear();
			for (size_t k = 0; k < L; k++) {
				s += proof.dotZ[k] * py;
				py *= y;
			}
			if (s != e * proof.sum + proof.dotBeta) return false;
		}
		{
			DirectPP pp;
			typename Direct::VerifierKey dvk;
			if (!makeDirect(pp, 0, dvk, ctx, ck)) return false;
			const Vec X;
			if (!proof.snark.verify(dvk, pp, X)) return false;
		}
		if (R.rho.size() != (std::max)(model.layWit.numVars, model.layModel.numVars)) return false;
		G C;
		maskedCommitment(C, proof, commModel, R.g, R.c, ck.h);
		return EE::verify(vk, ck, T, C, R.rho, proof.evalStar, proof.ee);
	}
};

} // mzkp
