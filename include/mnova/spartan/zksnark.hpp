#pragma once
/**
	@file
	@brief zero-knowledge Spartan (without preprocessing) for a committed R1CS whose witness is not masked
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The statement is that of DirectSNARK : (commW, X) with commW = Com(W, rW) and (W, 1, X) satisfies the shape.
	DirectSNARK folds the pair with a random relaxed pair of the size of the circuit (two MSMs of random scalars and a cross term)
	and proves the folded pair, which is dense. Here the sum-checks run on the original witness, and only the checks of the verifier
	are folded with a random pair (the idea of "Succinct NovaBlindFold" of Vega, ePrint 2025/2094, section 6, written for this protocol).

	1. The prover runs the two sum-checks of Spartan for (W, 1, X) (u = 1, E = 0, so there is no E and no batching of the evaluations).
	   Each message is replaced by its Pedersen commitment seg = sum_k m_k G_k + r h (the first generators of the key, TranscriptHook) :
	   the compressed round polynomials (3 elements for the outer, 2 for the inner), (Az, Bz, Cz)(r_x) and v = W~(r_y[1..]).
	2. The checks of the verifier on the messages w are two constraints whose coefficients depend on the challenges :
	   (1) alpha a b = c' + E,  c' = <Cv, w>, alpha = eq~(tau, r_x)    (the final check of the outer sum-check ; E = 0)
	   (2) <Lam, w> = kappa                                            (the final check of the inner sum-check)
	   The consistency of the rounds needs no constraint : a round polynomial is compressed (the linear coefficient is taken from
	   the claim), so the final claim of a sum-check is a linear form of the messages.
	3. The relaxed form is alpha a b = u <Cv, w> + E and <Lam, w> = kappa u. The prover samples a random pair (w_r, u_r, E_r) of it,
	   sends the commitments of its segments, of E_r and of the cross term T, and after the challenge rho reveals the folded
	   w' = w + rho w_r, u' = 1 + rho u_r, E' = rho T + rho^2 E_r and the folded blinding factors.
	   The verifier folds the commitments segment by segment and checks the openings and the two relaxed constraints.
	4. v is hidden, so the evaluation is proved for the commitments : the prover commits a uniformly random polynomial d (D) and
	   e_d = d~(point) (commEd), and after the challenge c reveals y = c v + e_d and the blinding factors of c commW + D and c commV + commEd.
	   z = c W + d is uniformly random and is opened by the evaluation argument EE at the point with the value y.

	soundness : a message is fixed by its commitment before the next challenge. The special soundness of the folding (two rho for
	a fixed first message) gives the openings of the segments which satisfy (1) and (2) with u = 1 and E = 0, that is a transcript
	which the verifier of Spartan accepts. That of step 4 (two c) gives W and v with commW = Com(W), commV = Com(v) and W~(point) = v.
	The evaluation argument is given c commW + D - r_z h, and it is sound for a commitment without the component of h
	(IPA takes its extra generator from h after the commitment is absorbed).
	zero knowledge : the commitments are perfectly hiding. w' is uniformly random in the solutions of (2) for the uniformly random u',
	E' is determined by them, the folded blinding factors and z are uniformly random, and the other commitments are determined
	by the checks. (in the programmable random oracle model as usual for Fiat-Shamir)

	The prover has one MSM of random scalars (D) instead of three, and the vectors of the sum-checks keep the small values of the witness.

	rows (rowBits = a, the commitment of Hyrax) : the padded witness of n = 2^nv elements is a matrix of R = 2^a rows and C = n / R columns,
	and commW is the R commitments of the rows, row_i = <W_i, G[0..C)> + r_i h. For point = (p_hi, p_lo) with a elements in p_hi and L = eq~(p_hi, .),
	W~(point) = LZ~(p_lo) for LZ = sum_i L_i W_i, whose commitment sum_i L_i row_i the verifier computes.
	Step 4 runs for LZ : d, z and the evaluation argument have C elements, and the key has C generators.
	a = 0 is one commitment of the whole witness. A larger a makes the evaluation argument cheaper (O(C)) and the proof larger by R - 1 points.
	The soundness is that of Hyrax : the rows are fixed before the point, so the opening of sum_i L_i row_i gives W~(point).

	hidden public inputs (HiddenInput, the statement of HiddenInputSNARK of hidden.hpp) : the last k public inputs X_hid are not given to the verifier,
	who has commX = Com_hk(X_hid ; rX) for another key hk. The public inputs appear only in (2) by (1, X)~(r_y[1..]), which is linear in X :
	X_hid is one more segment of the messages whose commitment is commX (with the generators of hk), and its coefficients in Lam are
	- evM r_y[0] beta_j for the weights beta_j of the hidden inputs. The folding opens commX + rho commXr as the other segments.
*/
#include <mnova/spartan/snark.hpp>
#include <mnova/random.hpp>

namespace mnova {

template<class E, class EE = IPA<typename E::Point> >
struct ZkR1CSSNARK {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef MultilinearPoly<F> MP;
	typedef Transcript<F> TR;
	typedef RelaxedR1CSSNARK<E, EE> Base;
	struct ProverKey : Base::ProverKey {
		size_t rowBits;
		ProverKey() : rowBits(0) {}
	};
	struct VerifierKey : Base::VerifierKey {
		size_t rowBits;
		VerifierKey() : rowBits(0) {}
	};
	static const size_t OuterLen = 3; // the compressed cubic
	static const size_t InnerLen = 2; // the compressed quadratic
	static const size_t ClaimLen = 3; // Az, Bz, Cz at r_x

	struct Proof {
		std::vector<G> seg; // the commitments of the messages : nx rounds of the outer, the claims, ny rounds of the inner, v
		// the random pair and the folding
		std::vector<G> segR;
		G commEr, commT;
		F uR;
		std::vector<F> wF, blindF; // the folded messages and the folded blinding factors of the segments
		F eF, rEF;
		// the evaluation
		G D, commEd;
		F rz, y, ry;
		typename EE::Proof ee;

		void save(local::Writer& w) const
		{
			w.writeVec(seg);
			w.writeVec(segR);
			w.writeElem(commEr);
			w.writeElem(commT);
			w.writeElem(uR);
			w.writeVec(wF);
			w.writeVec(blindF);
			w.writeElem(eF);
			w.writeElem(rEF);
			w.writeElem(D);
			w.writeElem(commEd);
			w.writeElem(rz);
			w.writeElem(y);
			w.writeElem(ry);
			ee.save(w);
		}
		void load(local::Reader& r)
		{
			r.readVec(seg);
			r.readVec(segR);
			r.readElem(commEr);
			r.readElem(commT);
			r.readElem(uR);
			r.readVec(wF);
			r.readVec(blindF);
			r.readElem(eF);
			r.readElem(rEF);
			r.readElem(D);
			r.readElem(commEd);
			r.readElem(rz);
			r.readElem(y);
			r.readElem(ry);
			ee.load(r);
		}
		bool operator==(const Proof& rhs) const
		{
			return seg == rhs.seg && segR == rhs.segR && commEr == rhs.commEr && commT == rhs.commT && uR == rhs.uR && wF == rhs.wF && blindF == rhs.blindF
				&& eF == rhs.eF && rEF == rhs.rEF && D == rhs.D && commEd == rhs.commEd && rz == rhs.rz && y == rhs.y && ry == rhs.ry && ee == rhs.ee;
		}
	};

	// the number of generators for the padded shape of numVars variables and rowBits
	static size_t keySize(size_t numVars, size_t rowBits)
	{
		const size_t C = local::nextPow2(numVars) >> rowBits;
		return C < 4 ? 4 : C; // the messages have at most OuterLen elements
	}
	/*
		rowBits : the witness is committed by 2^rowBits rows (0 : one commitment). 2^rowBits must be less than the padded number of variables.
		ck must have at least keySize(S.numVars, rowBits) generators.
	*/
	static bool setup(ProverKey& pk, VerifierKey& vk, const CommitmentKey<G>& ck, const R1CSShape<F>& S, size_t rowBits = 0)
	{
		S.getPadded(vk.S);
		if (vk.S.numIO + 1 > vk.S.numVars) return false; // (u, X) must fit in the second half of z
		if (rowBits >= log2ceil(vk.S.numVars)) return false;
		if (ck.size() < keySize(vk.S.numVars, rowBits)) return false;
		vk.S.getDigest(vk.digest);
		vk.rowBits = rowBits;
		pk.vkDigest = vk.digest;
		pk.S = vk.S;
		pk.rowBits = rowBits;
		return EE::setup(pk.ee, vk.ee, ck);
	}
	/*
		out = sum_i w[i] gen[i] (serial)
		Most of the witness of a circuit is 0, 1 or -1, and a few large values in a row make the whole row an MSM of large scalars.
		So the generators of 1 are added, those of -1 are subtracted, 0 is skipped and only the others go to the MSM.
		gs, ss : the work area
	*/
	static void rowMSM(G& out, const G *gen, const F *w, size_t len, std::vector<G>& gs, std::vector<F>& ss)
	{
		F minusOne;
		F::neg(minusOne, F::one());
		size_t numOther = 0;
		for (size_t j = 0; j < len; j++) {
			if (!w[j].isZero() && !w[j].isOne() && w[j] != minusOne) numOther++;
		}
		if (numOther > len / 2) {
			// not worth splitting
			G::mulVecConstRefPar(out, gen, w, len, 0, mcl::ec::ParallelFor::seq());
			return;
		}
		gs.clear();
		ss.clear();
		G pos, neg;
		pos.clear();
		neg.clear();
		for (size_t j = 0; j < len; j++) {
			if (w[j].isZero()) continue;
			if (w[j].isOne()) {
				pos += gen[j];
			} else if (w[j] == minusOne) {
				neg += gen[j];
			} else {
				gs.push_back(gen[j]);
				ss.push_back(w[j]);
			}
		}
		pos -= neg;
		if (ss.empty()) {
			out = pos;
			return;
		}
		G::mulVecConstRefPar(out, gs.data(), ss.data(), ss.size(), 0, mcl::ec::ParallelFor::seq());
		out += pos;
	}
	/*
		the commitments of the rows of W0 (zero padded to numVars) : rows[i] = <W_i, G[0..C)> + blind[i] h
		blind must have 2^rowBits elements (uniformly random and used only once)
	*/
	static bool commitRows(std::vector<G>& rows, const CommitmentKey<G>& ck, const std::vector<F>& W0, size_t numVars, size_t rowBits, const std::vector<F>& blind)
	{
		const size_t R = size_t(1) << rowBits;
		const size_t C = local::nextPow2(numVars) >> rowBits;
		if (C == 0 || blind.size() != R || W0.size() > R * C || ck.size() < C) return false;
		rows.resize(R);
		const size_t n0 = W0.size();
		const F *w = W0.data();
		if (R > 1 && R >= getNumThreads()) {
			// a thread for a row with the serial MSM
			parallelFor(R, 1, [&](size_t begin, size_t end, size_t) {
				G t;
				std::vector<G> gs;
				std::vector<F> ss;
				for (size_t i = begin; i < end; i++) {
					const size_t pos = i * C;
					const size_t len = pos >= n0 ? 0 : std::min(C, n0 - pos);
					rowMSM(rows[i], ck.gen.data(), w + (len ? pos : 0), len, gs, ss);
					G::mul(t, ck.h, blind[i]);
					rows[i] += t;
				}
			});
		} else {
			// a few long rows : the MSM runs in parallel
			for (size_t i = 0; i < R; i++) {
				const size_t pos = i * C;
				const size_t len = pos >= n0 ? 0 : std::min(C, n0 - pos);
				ck.commit(rows[i], w + (len ? pos : 0), len, blind[i]);
			}
		}
		return true;
	}

	/*
		the hidden public inputs : the last hk->size() public inputs are given by commX = Com_hk(X_hid ; rX)
		rX is used only by the prover (uniformly random)
	*/
	struct HiddenInput {
		const CommitmentKey<G> *hk;
		G commX;
		F rX;
		HiddenInput() : hk(0) {}
	};
	/*
		the layout of the messages w : nx segments of OuterLen, one of ClaimLen (a, b, c), ny segments of InnerLen, one of 1 (v),
		and one of k (the hidden public inputs) if k > 0
	*/
	struct Layout {
		size_t nx, ny, k;
		Layout(size_t _nx, size_t _ny, size_t _k = 0) : nx(_nx), ny(_ny), k(_k) {}
		size_t numMsgSeg() const { return nx + 1 + ny + 1; } // the segments of the messages of the prover
		size_t numSeg() const { return numMsgSeg() + (k > 0 ? 1 : 0); }
		size_t size() const { return nx * OuterLen + ClaimLen + ny * InnerLen + 1 + k; }
		size_t posClaim() const { return nx * OuterLen; }
		size_t posInner() const { return posClaim() + ClaimLen; }
		size_t posV() const { return posInner() + ny * InnerLen; }
		size_t posHidden() const { return posV() + 1; }
		// the position and the length of the segment i
		void get(size_t& pos, size_t& len, size_t i) const
		{
			if (i < nx) {
				pos = i * OuterLen;
				len = OuterLen;
			} else if (i == nx) {
				pos = posClaim();
				len = ClaimLen;
			} else if (i < nx + 1 + ny) {
				pos = posInner() + (i - nx - 1) * InnerLen;
				len = InnerLen;
			} else if (i == nx + 1 + ny) {
				pos = posV();
				len = 1;
			} else {
				pos = posHidden();
				len = k;
			}
		}
	};
	/*
		the constraints of the checks of the verifier :
		alpha w[a] w[b] = u <Cv, w> + E and <Lam, w> = kappa u
	*/
	struct Checks {
		F alpha, kappa;
		std::vector<F> Cv, Lam;
		size_t posA;
		/*
			The claim after the round j of a sum-check is e' = e r + sum_k coef_k m_k for the compressed polynomial m = (c0, c2, ..) :
			p(r) = c0 + c1 r + c2 r^2 + .. with c1 = e - 2 c0 - c2 - .., so coef_0 = 1 - 2 r and coef_k = r^(k+1) - r.
			The final claim is prod_j r_j (the initial claim) + sum_j (prod_{k > j} r_k) <coef_j, m_j>.
			out[0..n len) receives the coefficients of the messages and the return value is prod_j r_j.
		*/
		static F finalClaim(F *out, const std::vector<F>& r, size_t len)
		{
			const size_t n = r.size();
			F wgt = 1;
			for (size_t j = n; j > 0; ) {
				j--;
				const F& rj = r[j];
				F *o = out + j * len;
				F t = rj + rj;
				F::sub(o[0], F(1), t);
				o[0] *= wgt;
				F pw = rj;
				for (size_t k = 1; k < len; k++) {
					pw *= rj; // r^(k+1)
					F::sub(o[k], pw, rj);
					o[k] *= wgt;
				}
				wgt *= rj;
			}
			return wgt;
		}
		/*
			tau, rx : the outer sum-check, r : the challenge of the batching of the claims, ry : the inner sum-check
			evM = (A~ + r B~ + r^2 C~)(rx, ry), evalX = (1, X)~(ry[1..]) with the hidden inputs replaced by zero
			beta : the weights of the hidden inputs in (1, X)~(ry[1..]) (lay.k elements)
		*/
		void init(const Layout& lay, const std::vector<F>& tau, const std::vector<F>& rx, const F& r, const std::vector<F>& ry, const F& evM, const F& evalX, const std::vector<F>& beta)
		{
			const size_t m = lay.size();
			F zero;
			zero.clear();
			Cv.assign(m, zero);
			Lam.assign(m, zero);
			posA = lay.posClaim();
			alpha = EqPoly<F>::evaluate(tau, rx);
			// (1) alpha a b = alpha c + (the final claim of the outer sum-check, whose initial claim is 0)
			finalClaim(Cv.data(), rx, OuterLen);
			Cv[posA + 2] = alpha;
			// (2) (the final claim of the inner sum-check with the initial claim a + r b + r^2 c) = evM ((1 - ry[0]) v + ry[0] evalX)
			const F prod = finalClaim(Lam.data() + lay.posInner(), ry, InnerLen);
			Lam[posA] = prod;
			F::mul(Lam[posA + 1], prod, r);
			F::mul(Lam[posA + 2], Lam[posA + 1], r);
			F t;
			F::sub(t, ry[0], F(1));
			F::mul(Lam[lay.posV()], evM, t);
			F::mul(t, evM, ry[0]);
			F::mul(kappa, t, evalX);
			// the hidden inputs : evM ry[0] (evalX + <beta, X_hid>)
			for (size_t j = 0; j < lay.k; j++) {
				F::mul(Lam[lay.posHidden() + j], t, beta[j]);
				F::neg(Lam[lay.posHidden() + j], Lam[lay.posHidden() + j]);
			}
		}
		// E of the relaxed (1) for (w, u)
		F errorOf(const F *w, const F& u) const
		{
			F e;
			F::mul(e, w[posA], w[posA + 1]);
			e *= alpha;
			e -= u * local::innerProduct(Cv.data(), w, Cv.size());
			return e;
		}
		bool isLinearSat(const F *w, const F& u) const
		{
			return local::innerProduct(Lam.data(), w, Lam.size()) == kappa * u;
		}
	};
	// the prover commits a message instead of absorbing it
	struct Hook : TranscriptHook<F> {
		const CommitmentKey<G>& ck;
		std::vector<G>& seg;
		std::vector<F>& w;
		std::vector<F>& blind;
		bool ok;
		Hook(const CommitmentKey<G>& _ck, std::vector<G>& _seg, std::vector<F>& _w, std::vector<F>& _blind) : ck(_ck), seg(_seg), w(_w), blind(_blind), ok(true) {}
		void absorb(Transcript<F>& T, const char *label, const F *v, size_t n) override
		{
			F r;
			r.setByCSPRNG();
			G C;
			if (!ck.commit(C, v, n, r)) ok = false;
			seg.push_back(C);
			blind.push_back(r);
			for (size_t i = 0; i < n; i++) w.push_back(v[i]);
			T.absorbPoint(label, C);
		}
	};
	// out = x gen[0] + r h
	static void commitOne(G& out, const CommitmentKey<G>& ck, const F& x, const F& r)
	{
		ck.commit(out, &x, 1, r);
	}
	/*
		(1, X)~(ryTail) for the first numPub elements of X (the others are replaced by zero), and
		beta[j] = the weight of X[numPub + j] in it for j < k (numPub + k = the number of the public inputs)
	*/
	static F evalPublic(std::vector<F>& beta, const F *X, size_t numPub, size_t k, const F *ryTail, size_t nvLog)
	{
		const size_t n = 1 + numPub + k;
		std::vector<F> uX(n);
		for (size_t i = 0; i < n; i++) uX[i].clear();
		beta.resize(k);
		for (size_t j = 0; j < k; j++) {
			uX[1 + numPub + j] = 1;
			beta[j] = SparsePoly<F>::evaluate(nvLog, uX.data(), n, ryTail);
			uX[1 + numPub + j].clear();
		}
		uX[0] = 1;
		for (size_t i = 0; i < numPub; i++) uX[1 + i] = X[i];
		return SparsePoly<F>::evaluate(nvLog, uX.data(), n, ryTail);
	}
	static bool checkHidden(size_t& k, const HiddenInput *hid, size_t numIO)
	{
		k = 0;
		if (hid == 0) return true;
		if (hid->hk == 0) return false;
		k = hid->hk->size();
		return 0 < k && k <= numIO;
	}
	/*
		prove : S0 is the (unpadded or padded) shape, commW = commitRows(W0, rW) and (W0, 1, X) satisfies S0
		abc (optional) : Az, Bz, Cz of (W0, 1, X) for S0 if it is set (the caller guarantees it). They are taken.
		hid (optional) : the last hid->hk->size() elements of X are hidden, hid->commX = Com_hk(them ; hid->rX)
		return false if the witness does not satisfy the shape
	*/
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey& pk, const R1CSShape<F>& S0, const std::vector<G>& commW, const std::vector<F>& X, const std::vector<F>& W0, const std::vector<F>& rW, R1CSProducts<F> *abc = 0, const HiddenInput *hid = 0)
	{
		const R1CSShape<F>& S = pk.S;
		if (S0.numCons > S.numCons || S0.numVars > S.numVars || S0.numIO != S.numIO) return false;
		if (S0.A.nnz() != S.A.nnz() || S0.B.nnz() != S.B.nnz() || S0.C.nnz() != S.C.nnz()) return false;
		if (W0.size() > S.numVars || X.size() != S.numIO) return false;
		const size_t numVars = S.numVars;
		const size_t numCons = S.numCons;
		const size_t nx = log2ceil(numCons);
		const size_t nvLog = log2ceil(numVars);
		const size_t ny = nvLog + 1;
		const size_t rowBits = pk.rowBits;
		if (rowBits >= nvLog) return false;
		const size_t numRows = size_t(1) << rowBits;
		const size_t numCols = numVars >> rowBits;
		if (ck.size() < keySize(numVars, rowBits)) return false;
		if (commW.size() != numRows || rW.size() != numRows) return false;
		size_t k;
		if (!checkHidden(k, hid, S.numIO)) return false;
		const size_t numPub = S.numIO - k;
		const Layout lay(nx, ny, k);
		const F one = 1;

		TR T("ZkR1CSSNARK");
		T.absorb("vk", pk.vkDigest);
		absorbInstance(T, rowBits, commW, X.data(), numPub, hid);
		// the zero-extended witness (kept for the evaluation)
		std::vector<F> padW;
		local::PoolGuard<F> gW(padW);
		Base::copyPad(padW, W0, numVars);
		std::vector<F> z;
		local::poolTake(z, 2 * numVars);
		S.makeZ(z, padW.data(), one, X.data());
		std::vector<F> tau(nx);
		T.squeeze("t", tau.data(), nx);
		std::vector<F> Az, Bz, Cz;
		if (abc && abc->isSize(S0.numCons)) {
			Az = std::move(abc->Az);
			Bz = std::move(abc->Bz);
			Cz = std::move(abc->Cz);
			abc->clear();
			Base::padZero(Az, numCons);
			Base::padZero(Bz, numCons);
			Base::padZero(Cz, numCons);
		} else {
			S.mulVec(Az, Bz, Cz, z);
		}
		proof.seg.clear();
		std::vector<F> w, blind;
		w.reserve(lay.size());
		Hook hook(ck, proof.seg, w, blind);
		// outer sum-check : sum_x eq~(tau, x) (Az(x) Bz(x) - Cz(x)) = 0
		MP pA(std::move(Az)), pB(std::move(Bz)), pC(std::move(Cz));
		std::vector<F> rx;
		F evalsOuter[3];
		F zero;
		zero.clear();
		{
			SumcheckProof<F> sc;
			T.setHook(&hook);
			const bool b = sc.proveCubicWithEq(rx, evalsOuter, zero, tau, pA, pB, pC, T, true);
			T.setHook(0);
			if (!b) return false;
		}
		hook.absorb(T, "claims_outer", evalsOuter, ClaimLen);
		F r;
		T.squeeze("r", r);
		F r2;
		F::sqr(r2, r);
		const F claimInner = evalsOuter[0] + r * evalsOuter[1] + r2 * evalsOuter[2];
		F evM;
		std::vector<F> ry;
		{
			std::vector<F> eqRx;
			local::PoolGuard<F> gEq(eqRx);
			EqPoly<F>::evals(eqRx, rx);
			std::vector<F> ABC;
			Base::accumulateABC(ABC, S, eqRx, r, r2);
			Base::padZero(z, 2 * numVars);
			MP pABC(std::move(ABC)), pZ(std::move(z));
			F evalsInner[2];
			SumcheckProof<F> sc;
			T.setHook(&hook);
			const bool b = sc.proveQuadProd(ry, evalsInner, claimInner, pABC, pZ, T, S0.numVars, size_t(S.numIO) + 1);
			T.setHook(0);
			if (!b) return false;
			evM = evalsInner[0];
		}
		F v;
		MP::evaluateWith(v, padW.data(), numVars, ry.data() + 1, nvLog);
		hook.absorb(T, "w", &v, 1);
		if (!hook.ok || w.size() + k != lay.size() || proof.seg.size() != lay.numMsgSeg()) return false;
		const F rv = blind.back();
		// the hidden public inputs are the last segment
		for (size_t j = 0; j < k; j++) w.push_back(X[numPub + j]);
		if (k > 0) blind.push_back(hid->rX);
		// the checks of the verifier
		Checks chk;
		{
			std::vector<F> beta;
			const F evalX = evalPublic(beta, X.data(), numPub, k, ry.data() + 1, nvLog);
			chk.init(lay, tau, rx, r, ry, evM, evalX, beta);
		}
		if (!chk.errorOf(w.data(), one).isZero() || !chk.isLinearSat(w.data(), one)) return false; // the witness does not satisfy the shape
		// the random pair : w_r is uniformly random in the solutions of <Lam, w_r> = kappa u_r
		const size_t m = lay.size();
		const size_t numSeg = lay.numSeg();
		std::vector<F> wr(m), blindR(numSeg);
		for (size_t i = 0; i < m; i++) wr[i].setByCSPRNG();
		for (size_t i = 0; i < numSeg; i++) blindR[i].setByCSPRNG();
		F uR, rEr, rT;
		uR.setByCSPRNG();
		rEr.setByCSPRNG();
		rT.setByCSPRNG();
		{
			const size_t pv = lay.posV();
			const F& lv = chk.Lam[pv];
			if (lv.isZero()) return false; // probability about 1/p
			wr[pv].clear();
			F t = chk.kappa * uR - local::innerProduct(chk.Lam.data(), wr.data(), m);
			F::div(wr[pv], t, lv);
		}
		const F eR = chk.errorOf(wr.data(), uR);
		proof.segR.resize(numSeg);
		for (size_t i = 0; i < numSeg; i++) {
			size_t pos, len;
			lay.get(pos, len, i);
			const CommitmentKey<G>& key = i < lay.numMsgSeg() ? ck : *hid->hk;
			if (!key.commit(proof.segR[i], wr.data() + pos, len, blindR[i])) return false;
		}
		commitOne(proof.commEr, ck, eR, rEr);
		proof.uR = uR;
		// the cross term : alpha (a b_r + a_r b) - <Cv, w_r> - u_r <Cv, w>
		F cross;
		{
			const size_t pa = chk.posA;
			cross = w[pa] * wr[pa + 1] + wr[pa] * w[pa + 1];
			cross *= chk.alpha;
			cross -= local::innerProduct(chk.Cv.data(), wr.data(), m);
			cross -= uR * local::innerProduct(chk.Cv.data(), w.data(), m);
		}
		commitOne(proof.commT, ck, cross, rT);
		for (size_t i = 0; i < numSeg; i++) T.absorbPoint("R", proof.segR[i]);
		T.absorbPoint("R", proof.commEr);
		T.absorb("R", proof.uR);
		T.absorbPoint("T", proof.commT);
		F rho;
		T.squeeze("r", rho);
		F rho2;
		F::sqr(rho2, rho);
		proof.wF.resize(m);
		for (size_t i = 0; i < m; i++) proof.wF[i] = w[i] + rho * wr[i];
		proof.blindF.resize(numSeg);
		for (size_t i = 0; i < numSeg; i++) proof.blindF[i] = blind[i] + rho * blindR[i];
		proof.eF = rho * cross + rho2 * eR;
		proof.rEF = rho * rT + rho2 * rEr;
		// the evaluation v = W~(point) = LZ~(p_lo) for the commitments, LZ = sum_i L_i W_i (the rows), L = eq~(p_hi, .)
		std::vector<F> point(ry.begin() + 1 + rowBits, ry.end()); // p_lo
		const size_t ncLog = nvLog - rowBits;
		std::vector<F> L;
		rowWeights(L, ry.data() + 1, rowBits);
		std::vector<F> d;
		local::PoolGuard<F> gd(d);
		local::poolTake(d, numCols);
		if (!local::fillRandom(d.data(), numCols)) return false;
		F rd, re, ed;
		rd.setByCSPRNG();
		re.setByCSPRNG();
		if (!ck.commit(proof.D, d.data(), numCols, rd)) return false;
		MP::evaluateWith(ed, d.data(), numCols, point.data(), ncLog);
		commitOne(proof.commEd, ck, ed, re);
		T.absorbPoint("D", proof.D);
		T.absorbPoint("D", proof.commEd);
		F c;
		T.squeeze("c", c);
		// z = c LZ + d
		{
			F *pd = d.data();
			const F *pw = padW.data();
			std::vector<F> cL(numRows);
			for (size_t i = 0; i < numRows; i++) F::mul(cL[i], c, L[i]);
			parallelFor(numCols, numRows >= local::PAR_MIN_CHUNK ? 1 : local::PAR_MIN_CHUNK / numRows, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = 0; i < numRows; i++) {
					const F *row = pw + i * numCols;
					const F& ci = cL[i];
					for (size_t j = begin; j < end; j++) {
						if (row[j].isZero()) continue;
						if (row[j].isOne()) {
							pd[j] += ci;
						} else {
							F::mul(t, ci, row[j]);
							pd[j] += t;
						}
					}
				}
			});
		}
		F rLZ;
		rLZ.clear();
		for (size_t i = 0; i < numRows; i++) rLZ += L[i] * rW[i];
		proof.rz = c * rLZ + rd;
		proof.y = c * v + ed;
		proof.ry = c * rv + re;
		G comm;
		openedCommitment(comm, ck, commW, L, proof.D, c, proof.rz);
		return EE::prove(proof.ee, ck, pk.ee, T, comm, d, point, proof.y);
	}
	// Xpub : the numPub public inputs which are not hidden
	static void absorbInstance(TR& T, size_t rowBits, const std::vector<G>& commW, const F *Xpub, size_t numPub, const HiddenInput *hid)
	{
		T.absorb("rows", F(int64_t(rowBits)));
		for (size_t i = 0; i < commW.size(); i++) T.absorbPoint("W", commW[i]);
		T.absorb("X", Xpub, numPub);
		if (hid) {
			// the key and the commitment of the hidden inputs
			cybozu::Sha256 h;
			h.update("mnova.zksnark.hk", 16);
			hid->hk->update(h);
			uint8_t md[32];
			h.digest(md, sizeof(md), 0, 0);
			T.absorbBytes("hk", md, sizeof(md));
			T.absorbPoint("hX", hid->commX);
		}
	}
	// L = eq~(p_hi, .) (2^rowBits elements)
	static void rowWeights(std::vector<F>& L, const F *pHi, size_t rowBits)
	{
		if (rowBits == 0) {
			L.assign(1, F(1));
			return;
		}
		std::vector<F> t;
		EqPoly<F>::evals(t, pHi, rowBits);
		L.assign(t.begin(), t.end());
		local::poolGive(t);
	}
	// comm = c sum_i L_i commW[i] + D - rz h : the commitment of z = c LZ + d without the blinding factor
	static void openedCommitment(G& comm, const CommitmentKey<G>& ck, const std::vector<G>& commW, const std::vector<F>& L, const G& D, const F& c, const F& rz)
	{
		G t;
		if (commW.size() == 1) {
			comm = commW[0];
		} else {
			G::mulVecConstRef(comm, commW.data(), L.data(), commW.size());
		}
		comm *= c;
		comm += D;
		G::mul(t, ck.h, rz);
		comm -= t;
	}
	/*
		X : the public inputs. If hid is set, X is those which are not hidden (numIO - hid->hk->size() elements) and hid->commX is the commitment of the others.
	*/
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const std::vector<G>& commW, const std::vector<F>& X, const HiddenInput *hid = 0)
	{
		const R1CSShape<F>& S = vk.S;
		size_t k;
		if (!checkHidden(k, hid, S.numIO)) return false;
		const size_t numPub = S.numIO - k;
		if (X.size() != numPub) return false;
		if (hid && !hid->commX.isValid()) return false;
		const size_t numVars = S.numVars;
		const size_t numCons = S.numCons;
		const size_t nx = log2ceil(numCons);
		const size_t nvLog = log2ceil(numVars);
		const size_t ny = nvLog + 1;
		const size_t rowBits = vk.rowBits;
		if (rowBits >= nvLog) return false;
		if (ck.size() < keySize(numVars, rowBits)) return false;
		if (commW.size() != (size_t(1) << rowBits)) return false;
		for (size_t i = 0; i < commW.size(); i++) {
			if (!commW[i].isValid()) return false;
		}
		const Layout lay(nx, ny, k);
		const size_t m = lay.size();
		const size_t numSeg = lay.numSeg();
		const size_t numMsgSeg = lay.numMsgSeg();
		if (proof.seg.size() != numMsgSeg || proof.segR.size() != numSeg || proof.wF.size() != m || proof.blindF.size() != numSeg) return false;
		if (!proof.commEr.isValid() || !proof.commT.isValid() || !proof.D.isValid() || !proof.commEd.isValid()) return false;
		for (size_t i = 0; i < numMsgSeg; i++) {
			if (!proof.seg[i].isValid()) return false;
		}
		for (size_t i = 0; i < numSeg; i++) {
			if (!proof.segR[i].isValid()) return false;
		}
		TR T("ZkR1CSSNARK");
		T.absorb("vk", vk.digest);
		absorbInstance(T, rowBits, commW, X.data(), numPub, hid);
		std::vector<F> tau(nx);
		T.squeeze("t", tau.data(), nx);
		std::vector<F> rx(nx), ry(ny);
		size_t si = 0;
		for (size_t j = 0; j < nx; j++) {
			T.absorbPoint("p", proof.seg[si++]);
			T.squeeze("c", rx[j]);
		}
		T.absorbPoint("claims_outer", proof.seg[si++]);
		F r;
		T.squeeze("r", r);
		for (size_t j = 0; j < ny; j++) {
			T.absorbPoint("p", proof.seg[si++]);
			T.squeeze("c", ry[j]);
		}
		const G& commV = proof.seg[si];
		T.absorbPoint("w", commV);
		F evM;
		{
			F evA, evB, evC;
			Base::evaluateMatrices(evA, evB, evC, S, rx, ry);
			F r2;
			F::sqr(r2, r);
			evM = evA + r * evB + r2 * evC;
		}
		Checks chk;
		{
			std::vector<F> beta;
			const F evalX = evalPublic(beta, X.data(), numPub, k, ry.data() + 1, nvLog);
			chk.init(lay, tau, rx, r, ry, evM, evalX, beta);
		}
		for (size_t i = 0; i < numSeg; i++) T.absorbPoint("R", proof.segR[i]);
		T.absorbPoint("R", proof.commEr);
		T.absorb("R", proof.uR);
		T.absorbPoint("T", proof.commT);
		F rho;
		T.squeeze("r", rho);
		F rho2;
		F::sqr(rho2, rho);
		// the openings of the folded segments : seg + rho segR = Com(wF segment, blindF)
		for (size_t i = 0; i < numSeg; i++) {
			size_t pos, len;
			lay.get(pos, len, i);
			G lhs, rhs;
			G::mul(lhs, proof.segR[i], rho);
			const bool isMsg = i < numMsgSeg;
			lhs += isMsg ? proof.seg[i] : hid->commX;
			const CommitmentKey<G>& key = isMsg ? ck : *hid->hk;
			if (!key.commit(rhs, proof.wF.data() + pos, len, proof.blindF[i])) return false;
			if (lhs != rhs) return false;
		}
		// rho commT + rho^2 commEr = Com(eF, rEF)
		{
			G lhs, t, rhs;
			G::mul(lhs, proof.commT, rho);
			G::mul(t, proof.commEr, rho2);
			lhs += t;
			commitOne(rhs, ck, proof.eF, proof.rEF);
			if (lhs != rhs) return false;
		}
		// the relaxed constraints for u' = 1 + rho u_r
		const F uF = F(1) + rho * proof.uR;
		if (chk.errorOf(proof.wF.data(), uF) != proof.eF) return false;
		if (!chk.isLinearSat(proof.wF.data(), uF)) return false;
		// the evaluation
		T.absorbPoint("D", proof.D);
		T.absorbPoint("D", proof.commEd);
		F c;
		T.squeeze("c", c);
		{
			// c commV + commEd = Com(y, ry)
			G lhs, rhs;
			G::mul(lhs, commV, c);
			lhs += proof.commEd;
			commitOne(rhs, ck, proof.y, proof.ry);
			if (lhs != rhs) return false;
		}
		std::vector<F> L;
		rowWeights(L, ry.data() + 1, rowBits);
		G comm;
		openedCommitment(comm, ck, commW, L, proof.D, c, proof.rz);
		std::vector<F> point(ry.begin() + 1 + rowBits, ry.end());
		return EE::verify(vk.ee, ck, T, comm, point, proof.y, proof.ee);
	}
};

} // mnova
