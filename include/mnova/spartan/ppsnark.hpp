#pragma once
/**
	@file
	@brief Spartan with preprocessing (MicroSpartan) for committed relaxed R1CS : the sparse matrices are committed in the setup and their evaluations are proved by a LogUp style memory check
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The protocol follows src/spartan/ppsnark.rs of microsoft/Nova.
*/
#include <mnova/spartan/sumcheck.hpp>
#include <mnova/spartan/ipa.hpp>

namespace mnova {

/*
	the preprocessing (Spark) representation of a padded shape : the COO entries of A, B, C concatenated and padded to N = sparkSize
	row[i], col[i] : the row and the column of the entry i (padding : row 0, col N - 1)
	valA / valB / valC : the values (disjoint ranges)
	tsRow[a] / tsCol[a] : the number of entries whose row / col is a (the padding is counted)
*/
template<class F>
struct SparkRepr {
	size_t N;
	std::vector<F> row, col, valA, valB, valC, tsRow, tsCol;
	// the integer indices (for the lookups of the prover)
	std::vector<uint32_t> rowIdx, colIdx;

	SparkRepr() : N(0) {}
	void set(const R1CSShape<F>& S)
	{
		assert(S.isPadded());
		N = S.sparkSize();
		std::vector<uint32_t> r[3], c[3];
		std::vector<F> v[3];
		R1CSShape<F>::getCOO(r[0], c[0], v[0], S.A);
		R1CSShape<F>::getCOO(r[1], c[1], v[1], S.B);
		R1CSShape<F>::getCOO(r[2], c[2], v[2], S.C);
		rowIdx.assign(N, 0);
		colIdx.assign(N, uint32_t(N - 1));
		local::resizeZero(valA, N);
		local::resizeZero(valB, N);
		local::resizeZero(valC, N);
		std::vector<F> *vals[3] = { &valA, &valB, &valC };
		size_t pos = 0;
		for (int m = 0; m < 3; m++) {
			for (size_t i = 0; i < r[m].size(); i++) {
				rowIdx[pos] = r[m][i];
				colIdx[pos] = c[m][i];
				(*vals[m])[pos] = v[m][i];
				pos++;
			}
		}
		assert(pos <= N);
		row.resize(N);
		col.resize(N);
		local::resizeZero(tsRow, N);
		local::resizeZero(tsCol, N);
		for (size_t i = 0; i < N; i++) {
			row[i] = rowIdx[i];
			col[i] = colIdx[i];
			tsRow[rowIdx[i]] += 1;
			tsCol[colIdx[i]] += 1;
		}
	}
	// the computation commitment : the 7 vectors committed with blind 0
	template<class G>
	struct Commitment {
		G row, col, valA, valB, valC, tsRow, tsCol;
		void save(local::Writer& w) const
		{
			w.writeElem(row);
			w.writeElem(col);
			w.writeElem(valA);
			w.writeElem(valB);
			w.writeElem(valC);
			w.writeElem(tsRow);
			w.writeElem(tsCol);
		}
		void load(local::Reader& r)
		{
			r.readElem(row);
			r.readElem(col);
			r.readElem(valA);
			r.readElem(valB);
			r.readElem(valC);
			r.readElem(tsRow);
			r.readElem(tsCol);
		}
		bool operator==(const Commitment& rhs) const
		{
			return row == rhs.row && col == rhs.col && valA == rhs.valA && valB == rhs.valB && valC == rhs.valC && tsRow == rhs.tsRow && tsCol == rhs.tsCol;
		}
		void update(cybozu::Sha256& h) const
		{
			const G *ps[7] = { &row, &col, &valA, &valB, &valC, &tsRow, &tsCol };
			uint8_t buf[128];
			for (int i = 0; i < 7; i++) {
				size_t n = ps[i]->serialize(buf, sizeof(buf));
				h.update(buf, n);
			}
		}
	};
	template<class G>
	bool commit(Commitment<G>& c, const CommitmentKey<G>& ck) const
	{
		if (ck.size() < N) return false;
		typename G::Fr zero;
		zero.clear();
		return ck.commit(c.row, row, zero) && ck.commit(c.col, col, zero) && ck.commit(c.valA, valA, zero) && ck.commit(c.valB, valB, zero)
			&& ck.commit(c.valC, valC, zero) && ck.commit(c.tsRow, tsRow, zero) && ck.commit(c.tsCol, tsCol, zero);
	}
	/*
		the lookup oracles for the point rOuterFull (log N variables) and z : memRow = eq~(rOuterFull, .), memCol = z padded to N,
		Lrow[i] = memRow[row[i]], Lcol[i] = memCol[col[i]]
	*/
	void evaluationOracles(std::vector<F>& memRow, std::vector<F>& memCol, std::vector<F>& Lrow, std::vector<F>& Lcol, const std::vector<F>& rOuterFull, const std::vector<F>& z) const
	{
		assert((size_t(1) << rOuterFull.size()) == N && z.size() <= N);
		EqPoly<F>::evals(memRow, rOuterFull);
		memCol = z;
		memCol.resize(N);
		for (size_t i = z.size(); i < N; i++) memCol[i].clear();
		Lrow.resize(N);
		Lcol.resize(N);
		parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				Lrow[i] = memRow[rowIdx[i]];
				Lcol[i] = memCol[colIdx[i]];
			}
		});
	}
};

} // mnova

namespace mnova {

namespace local {

// the round evaluations of sum_i eq(i) (A(i) B(i) - C(i)) (eq, C optional ; C = constOne means the constant 1) and of A B C
template<class F>
struct RoundPoints {
	typedef MultilinearPoly<F> MP;
	// p0, c3, pm1 of sum eq (A B - C) ; eq = 0 means no eq factor ; C = 0 means no C ; minusOne : subtract the constant 1 instead of C
	static void cubic(F& p0, F& c3, F& pm1, const MP *eq, const MP& A, const MP& B, const MP *C, bool minusOne)
	{
		const size_t half = A.size() / 2;
		Sum3<F> acc = parallelSum<Sum3<F> >(Sum3<F>(), half, PAR_MIN_CHUNK, [&](size_t begin, size_t end, Sum3<F>& s) {
			F dA, dB, dC, dE, t, u;
			for (size_t i = begin; i < end; i++) {
				F::sub(dA, A.Z[half + i], A.Z[i]);
				F::sub(dB, B.Z[half + i], B.Z[i]);
				// at 0
				F::mul(t, A.Z[i], B.Z[i]);
				if (C) t -= C->Z[i];
				if (minusOne) t -= 1;
				// at -1
				F::sub(u, A.Z[i], dA);
				F am = u;
				F::sub(u, B.Z[i], dB);
				F::mul(u, u, am);
				if (C) {
					F::sub(dC, C->Z[half + i], C->Z[i]);
					u -= C->Z[i];
					u += dC;
				}
				if (minusOne) u -= 1;
				F lead;
				F::mul(lead, dA, dB);
				if (eq) {
					F::sub(dE, eq->Z[half + i], eq->Z[i]);
					t *= eq->Z[i];
					F em;
					F::sub(em, eq->Z[i], dE);
					u *= em;
					lead *= dE;
				}
				s.v[0] += t;
				s.v[1] += u;
				s.v[2] += lead;
			}
		});
		p0 = acc.v[0];
		pm1 = acc.v[1];
		c3 = acc.v[2];
	}
	// sum A B C (cubic without eq)
	static void triple(F& p0, F& c3, F& pm1, const MP& A, const MP& B, const MP& C)
	{
		const size_t half = A.size() / 2;
		Sum3<F> acc = parallelSum<Sum3<F> >(Sum3<F>(), half, PAR_MIN_CHUNK, [&](size_t begin, size_t end, Sum3<F>& s) {
			F dA, dB, dC, t;
			for (size_t i = begin; i < end; i++) {
				F::sub(dA, A.Z[half + i], A.Z[i]);
				F::sub(dB, B.Z[half + i], B.Z[i]);
				F::sub(dC, C.Z[half + i], C.Z[i]);
				F::mul(t, A.Z[i], B.Z[i]);
				t *= C.Z[i];
				s.v[0] += t;
				F::sub(t, A.Z[i], dA);
				F u;
				F::sub(u, B.Z[i], dB);
				t *= u;
				F::sub(u, C.Z[i], dC);
				t *= u;
				s.v[1] += t;
				F::mul(t, dA, dB);
				t *= dC;
				s.v[2] += t;
			}
		});
		p0 = acc.v[0];
		pm1 = acc.v[1];
		c3 = acc.v[2];
	}
	// sum A B (quadratic)
	static void quad(F& p0, F& pm1, const MP& A, const MP& B)
	{
		const size_t half = A.size() / 2;
		Sum3<F> acc = parallelSum<Sum3<F> >(Sum3<F>(), half, PAR_MIN_CHUNK, [&](size_t begin, size_t end, Sum3<F>& s) {
			F dA, dB, t, u;
			for (size_t i = begin; i < end; i++) {
				F::mul(t, A.Z[i], B.Z[i]);
				s.v[0] += t;
				F::sub(dA, A.Z[half + i], A.Z[i]);
				F::sub(dB, B.Z[half + i], B.Z[i]);
				F::sub(t, A.Z[i], dA);
				F::sub(u, B.Z[i], dB);
				t *= u;
				s.v[1] += t;
			}
		});
		p0 = acc.v[0];
		pm1 = acc.v[1];
	}
	// sum (A - B) (linear) : p(-1) = 2 p(0) - p(1)
	static void linearDiff(F& p0, F& pm1, const MP& A, const MP& B)
	{
		const size_t half = A.size() / 2;
		Sum3<F> acc = parallelSum<Sum3<F> >(Sum3<F>(), half, PAR_MIN_CHUNK, [&](size_t begin, size_t end, Sum3<F>& s) {
			for (size_t i = begin; i < end; i++) {
				F a, b;
				F::sub(a, A.Z[i], B.Z[i]);
				F::sub(b, A.Z[half + i], B.Z[half + i]);
				s.v[0] += a;
				s.v[1] += a;
				s.v[1] += a;
				s.v[1] -= b;
			}
		});
		p0 = acc.v[0];
		pm1 = acc.v[1];
	}
};

} // mnova::local

/*
	the memory checking instance (6 claims, LogUp) :
	0 : sum (tInvRow - wInvRow) = 0, 1 : sum (tInvCol - wInvCol) = 0
	2 : sum eq(rho) (tInvRow (T_row + r) - tsRow) = 0, 3 : sum eq(rho) (wInvRow (W_row + r) - 1) = 0, 4 / 5 : the same for col
*/
template<class F>
struct MemoryInstance : SumcheckInstance<F> {
	typedef MultilinearPoly<F> MP;
	MP eq, tInvRow, tRow, wInvRow, wRow, tsRow, tInvCol, tCol, wInvCol, wCol, tsCol;
	size_t numClaims() const override { return 6; }
	void evalPoints(F *p0, F *c3, F *pm1) const override
	{
		local::RoundPoints<F>::linearDiff(p0[0], pm1[0], tInvRow, wInvRow);
		c3[0].clear();
		local::RoundPoints<F>::linearDiff(p0[1], pm1[1], tInvCol, wInvCol);
		c3[1].clear();
		local::RoundPoints<F>::cubic(p0[2], c3[2], pm1[2], &eq, tInvRow, tRow, &tsRow, false);
		local::RoundPoints<F>::cubic(p0[3], c3[3], pm1[3], &eq, wInvRow, wRow, 0, true);
		local::RoundPoints<F>::cubic(p0[4], c3[4], pm1[4], &eq, tInvCol, tCol, &tsCol, false);
		local::RoundPoints<F>::cubic(p0[5], c3[5], pm1[5], &eq, wInvCol, wCol, 0, true);
	}
	void bind(const F& r) override
	{
		MP *ps[11] = { &eq, &tInvRow, &tRow, &wInvRow, &wRow, &tsRow, &tInvCol, &tCol, &wInvCol, &wCol, &tsCol };
		for (int i = 0; i < 11; i++) ps[i]->bindTop(r);
	}
};

/*
	the inner instance (2 claims) : 6 : sum Lrow Lcol val = factor (Az + c Bz + c^2 Cz)(rOuter), 7 : sum eq(rOuterFull) E = factor E(rOuter)
*/
template<class F>
struct InnerInstance : SumcheckInstance<F> {
	typedef MultilinearPoly<F> MP;
	MP Lrow, Lcol, val, eq, E;
	size_t numClaims() const override { return 2; }
	void evalPoints(F *p0, F *c3, F *pm1) const override
	{
		local::RoundPoints<F>::triple(p0[0], c3[0], pm1[0], Lrow, Lcol, val);
		local::RoundPoints<F>::quad(p0[1], pm1[1], eq, E);
		c3[1].clear();
	}
	void bind(const F& r) override
	{
		Lrow.bindTop(r);
		Lcol.bindTop(r);
		val.bindTop(r);
		eq.bindTop(r);
		E.bindTop(r);
	}
};

// the witness bound instance (1 claim) : 8 : sum maskedEq W = 0 (W is zero outside [0, numVars))
template<class F>
struct WitnessBoundInstance : SumcheckInstance<F> {
	typedef MultilinearPoly<F> MP;
	MP maskedEq, W;
	size_t numClaims() const override { return 1; }
	void evalPoints(F *p0, F *c3, F *pm1) const override
	{
		local::RoundPoints<F>::quad(p0[0], pm1[0], maskedEq, W);
		c3[0].clear();
	}
	void bind(const F& r) override
	{
		maskedEq.bindTop(r);
		W.bindTop(r);
	}
};

/*
	Spartan with preprocessing for committed relaxed R1CS
	The prover commits L_row, L_col and the four memory oracles (blind 0) ; the verifier does O(log N) field work, a 15-point MSM and one evaluation argument.
*/
template<class E, class EE = IPA<typename E::Point> >
struct PreprocessedR1CSSNARK {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef MultilinearPoly<F> MP;
	typedef Transcript<F> TR;
	typedef SparkRepr<F> Repr;
	typedef typename Repr::template Commitment<G> ReprComm;
	static constexpr size_t NUM_EVALS = 15;

	struct ProverKey {
		Repr repr;
		ReprComm comm;
		F vkDigest;
		typename EE::ProverKey ee;
	};
	struct VerifierKey {
		uint32_t numCons, numVars, numIO;
		uint64_t N;
		ReprComm comm;
		F digest;
		typename EE::VerifierKey ee;
		void computeDigest()
		{
			cybozu::Sha256 h;
			h.update("mnova.ppsnark.vk", 16);
			h.update(&numCons, sizeof(numCons));
			h.update(&numVars, sizeof(numVars));
			h.update(&numIO, sizeof(numIO));
			h.update(&N, sizeof(N));
			comm.update(h);
			uint8_t md[32];
			h.digest(md, sizeof(md), 0, 0);
			local::setDigest(digest, md);
		}
	};
	struct Proof {
		G commLrow, commLcol, commTinvRow, commWinvRow, commTinvCol, commWinvCol;
		SumcheckProof<F> scOuter;
		F evalAz, evalBz, evalCz, evalEouter;
		SumcheckProof<F> scInner;
		F evals[NUM_EVALS]; // W, E, Lrow, Lcol, valA, valB, valC, tInvRow, row, wInvRow, tsRow, tInvCol, col, wInvCol, tsCol at rInner
		typename EE::Proof ee;

		void save(local::Writer& w) const
		{
			const G *cs[6] = { &commLrow, &commLcol, &commTinvRow, &commWinvRow, &commTinvCol, &commWinvCol };
			for (int i = 0; i < 6; i++) w.writeElem(*cs[i]);
			scOuter.save(w);
			w.writeElem(evalAz);
			w.writeElem(evalBz);
			w.writeElem(evalCz);
			w.writeElem(evalEouter);
			scInner.save(w);
			for (size_t i = 0; i < NUM_EVALS; i++) w.writeElem(evals[i]);
			ee.save(w);
		}
		void load(local::Reader& r)
		{
			G *cs[6] = { &commLrow, &commLcol, &commTinvRow, &commWinvRow, &commTinvCol, &commWinvCol };
			for (int i = 0; i < 6; i++) r.readElem(*cs[i]);
			scOuter.load(r);
			r.readElem(evalAz);
			r.readElem(evalBz);
			r.readElem(evalCz);
			r.readElem(evalEouter);
			scInner.load(r);
			for (size_t i = 0; i < NUM_EVALS; i++) r.readElem(evals[i]);
			ee.load(r);
		}
		bool operator==(const Proof& rhs) const
		{
			for (size_t i = 0; i < NUM_EVALS; i++) if (evals[i] != rhs.evals[i]) return false;
			return commLrow == rhs.commLrow && commLcol == rhs.commLcol && commTinvRow == rhs.commTinvRow && commWinvRow == rhs.commWinvRow
				&& commTinvCol == rhs.commTinvCol && commWinvCol == rhs.commWinvCol && scOuter.polys == rhs.scOuter.polys
				&& evalAz == rhs.evalAz && evalBz == rhs.evalBz && evalCz == rhs.evalCz && evalEouter == rhs.evalEouter
				&& scInner.polys == rhs.scInner.polys && ee == rhs.ee;
		}
	};

	// ck must have at least sparkSize generators
	static bool setup(ProverKey& pk, VerifierKey& vk, const CommitmentKey<G>& ck, const R1CSShape<F>& S0)
	{
		R1CSShape<F> S;
		S0.getPadded(S);
		if (S.numIO + 1 > S.numVars) return false;
		pk.repr.set(S);
		if (ck.size() < pk.repr.N) return false;
		if (!pk.repr.commit(pk.comm, ck)) return false;
		vk.numCons = S.numCons;
		vk.numVars = S.numVars;
		vk.numIO = S.numIO;
		vk.N = pk.repr.N;
		vk.comm = pk.comm;
		vk.computeDigest();
		pk.vkDigest = vk.digest;
		return EE::setup(pk.ee, vk.ee, ck);
	}
	/*
		make the keys from those of the SNARK with another evaluation argument (pkFrom, vkFrom are moved and become unusable)
		Only the part of the evaluation argument is set up (the matrices are not committed again). If it returns false, nothing is changed.
	*/
	template<class PK, class VK>
	static bool convertKeys(ProverKey& pk, VerifierKey& vk, PK& pkFrom, VK& vkFrom, const CommitmentKey<G>& ck)
	{
		typename EE::ProverKey pkEE;
		typename EE::VerifierKey vkEE;
		if (!EE::setup(pkEE, vkEE, ck)) return false;
		pk.repr = std::move(pkFrom.repr);
		pk.comm = std::move(pkFrom.comm);
		pk.vkDigest = pkFrom.vkDigest;
		pk.ee = pkEE;
		vk.numCons = vkFrom.numCons;
		vk.numVars = vkFrom.numVars;
		vk.numIO = vkFrom.numIO;
		vk.N = vkFrom.N;
		vk.comm = std::move(vkFrom.comm);
		vk.digest = vkFrom.digest;
		vk.ee = vkEE;
		return true;
	}
	static const char *label() { return "RelaxedR1CSSNARK-pp"; }

	// abc (Az, Bz, Cz of the pair, see RelaxedR1CSSNARK::prove) is accepted for the common interface and not used
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey& pk, const R1CSShape<F>& S0, const RelaxedR1CSInstance<E>& U, const RelaxedR1CSWitness<E>& W0, R1CSProducts<F> * = 0)
	{
		if (!W0.rW.isZero() || !W0.rE.isZero()) return false;
		R1CSShape<F> S;
		S0.getPadded(S);
		RelaxedR1CSWitness<E> W = W0;
		if (W.W.size() > S.numVars || W.E_.size() > S.numCons || U.X.size() != S.numIO) return false;
		W.pad(S);
		const Repr& R = pk.repr;
		const size_t N = R.N;
		if (ck.size() < N || S.sparkSize() != N) return false;
		const size_t nx = log2ceil(S.numCons);
		const size_t nv = log2ceil(S.numVars);
		const size_t logN = log2ceil(N);
		F zero;
		zero.clear();

		TR T(label());
		T.absorb("vk", pk.vkDigest);
		T.absorb("U", U);
		std::vector<F> z;
		local::PoolGuard<F> gz(z);
		S.makeZ(z, W.W.data(), U.u, U.X.data());
		std::vector<F> tau(nx);
		T.squeeze("t", tau.data(), nx);
		// outer sum-check
		std::vector<F> Az, Bz, Cz;
		local::PoolGuard<F> gA(Az), gB(Bz), gC(Cz);
		S.mulVec(Az, Bz, Cz, z);
		std::vector<F> uCzE;
		local::PoolGuard<F> gU(uCzE);
		local::poolTake(uCzE, S.numCons);
		parallelFor(S.numCons, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				F::mul(uCzE[i], U.u, Cz[i]);
				uCzE[i] += W.E_[i];
			}
		});
		std::vector<F> rOuter;
		{
			MP pA(Az), pB(Bz), pC(uCzE);
			F ev[3];
			if (!proof.scOuter.proveCubicWithEq(rOuter, ev, zero, tau, pA, pB, pC, T, true)) return false;
			proof.evalAz = ev[0];
			proof.evalBz = ev[1];
		}
		MP::evaluateWith(proof.evalCz, Cz.data(), S.numCons, rOuter.data(), nx);
		MP::evaluateWith(proof.evalEouter, W.E_.data(), S.numCons, rOuter.data(), nx);
		{
			F v[4] = { proof.evalAz, proof.evalBz, proof.evalCz, proof.evalEouter };
			T.absorb("e", v, 4);
		}
		// rOuterFull = rPad || rOuter
		std::vector<F> rOuterFull(logN);
		T.squeeze("p", rOuterFull.data(), logN - nx);
		for (size_t i = 0; i < nx; i++) rOuterFull[logN - nx + i] = rOuter[i];
		F factor = 1;
		for (size_t i = 0; i < logN - nx; i++) factor *= F(1) - rOuterFull[i];
		// oracles
		std::vector<F> memRow, memCol, Lrow, Lcol;
		R.evaluationOracles(memRow, memCol, Lrow, Lcol, rOuterFull, z);
		if (!ck.commit(proof.commLrow, Lrow, zero) || !ck.commit(proof.commLcol, Lcol, zero)) return false;
		T.absorbPoint("e", proof.commLrow);
		T.absorbPoint("e", proof.commLcol);
		F c, gamma, r;
		T.squeeze("c", c);
		T.squeeze("g", gamma);
		T.squeeze("r", r);
		F c2;
		F::sqr(c2, c);
		// memory oracles
		std::vector<F> tRow(N), wRow(N), tCol(N), wCol(N), tInvRow(N), wInvRow(N), tInvCol(N), wInvCol(N);
		parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				F idx = int(i);
				tRow[i] = memRow[i] * gamma + idx + r;
				wRow[i] = Lrow[i] * gamma + R.row[i] + r;
				tCol[i] = memCol[i] * gamma + idx + r;
				wCol[i] = Lcol[i] * gamma + R.col[i] + r;
			}
		});
		tInvRow = tRow;
		wInvRow = wRow;
		tInvCol = tCol;
		wInvCol = wCol;
		if (!batchInverse(tInvRow) || !batchInverse(wInvRow) || !batchInverse(tInvCol) || !batchInverse(wInvCol)) return false;
		parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				tInvRow[i] *= R.tsRow[i];
				tInvCol[i] *= R.tsCol[i];
			}
		});
		if (!ck.commit(proof.commTinvRow, tInvRow, zero) || !ck.commit(proof.commWinvRow, wInvRow, zero)
			|| !ck.commit(proof.commTinvCol, tInvCol, zero) || !ck.commit(proof.commWinvCol, wInvCol, zero)) return false;
		T.absorbPoint("l", proof.commTinvRow);
		T.absorbPoint("l", proof.commWinvRow);
		T.absorbPoint("l", proof.commTinvCol);
		T.absorbPoint("l", proof.commWinvCol);
		std::vector<F> rho(logN);
		T.squeeze("r", rho.data(), logN);
		// the instances
		MemoryInstance<F> mem;
		EqPoly<F>::evals(mem.eq.Z, rho);
		mem.tInvRow.Z = tInvRow;
		mem.tRow.Z = tRow;
		mem.wInvRow.Z = wInvRow;
		mem.wRow.Z = wRow;
		mem.tsRow.Z = R.tsRow;
		mem.tInvCol.Z = tInvCol;
		mem.tCol.Z = tCol;
		mem.wInvCol.Z = wInvCol;
		mem.wCol.Z = wCol;
		mem.tsCol.Z = R.tsCol;
		InnerInstance<F> inner;
		inner.Lrow.Z = Lrow;
		inner.Lcol.Z = Lcol;
		inner.val.Z.resize(N);
		parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) inner.val.Z[i] = R.valA[i] + c * R.valB[i] + c2 * R.valC[i];
		});
		inner.eq.Z = memRow; // eq(rOuterFull)
		inner.E.Z = W.E_;
		inner.E.Z.resize(N);
		for (size_t i = S.numCons; i < N; i++) inner.E.Z[i].clear();
		WitnessBoundInstance<F> wit;
		MaskedEqPoly<F>::evals(wit.maskedEq.Z, rOuterFull, nv);
		wit.W.Z = W.W;
		wit.W.Z.resize(N);
		for (size_t i = S.numVars; i < N; i++) wit.W.Z[i].clear();
		std::vector<F> claims(9);
		for (int i = 0; i < 9; i++) claims[i].clear();
		claims[6] = factor * (proof.evalAz + c * proof.evalBz + c2 * proof.evalCz);
		claims[7] = factor * proof.evalEouter;
		F s;
		T.squeeze("r", s);
		std::vector<F> coeffs(9);
		coeffs[0] = 1;
		for (int i = 1; i < 9; i++) coeffs[i] = coeffs[i - 1] * s;
		std::vector<SumcheckInstance<F>*> insts;
		insts.push_back(&mem);
		insts.push_back(&inner);
		insts.push_back(&wit);
		std::vector<F> rInner;
		if (!proof.scInner.proveBatched(rInner, logN, claims, coeffs, insts, T)) return false;
		// the 15 evaluations at rInner
		F *ev = proof.evals;
		ev[0] = wit.W.Z[0];
		ev[1] = inner.E.Z[0];
		ev[2] = inner.Lrow.Z[0];
		ev[3] = inner.Lcol.Z[0];
		MP::evaluateWith(ev[4], R.valA.data(), N, rInner.data(), logN);
		MP::evaluateWith(ev[5], R.valB.data(), N, rInner.data(), logN);
		MP::evaluateWith(ev[6], R.valC.data(), N, rInner.data(), logN);
		ev[7] = mem.tInvRow.Z[0];
		MP::evaluateWith(ev[8], R.row.data(), N, rInner.data(), logN);
		ev[9] = mem.wInvRow.Z[0];
		ev[10] = mem.tsRow.Z[0];
		ev[11] = mem.tInvCol.Z[0];
		MP::evaluateWith(ev[12], R.col.data(), N, rInner.data(), logN);
		ev[13] = mem.wInvCol.Z[0];
		ev[14] = mem.tsCol.Z[0];
		T.absorb("e", ev, NUM_EVALS);
		F cb;
		T.squeeze("c", cb);
		// batch the 15 openings
		const G *comms[NUM_EVALS] = { &U.commW, &U.commE, &proof.commLrow, &proof.commLcol, &pk.comm.valA, &pk.comm.valB, &pk.comm.valC,
			&proof.commTinvRow, &pk.comm.row, &proof.commWinvRow, &pk.comm.tsRow, &proof.commTinvCol, &pk.comm.col, &proof.commWinvCol, &pk.comm.tsCol };
		std::vector<F> Wpad = W.W, Epad = W.E_;
		Wpad.resize(N);
		for (size_t i = S.numVars; i < N; i++) Wpad[i].clear();
		Epad.resize(N);
		for (size_t i = S.numCons; i < N; i++) Epad[i].clear();
		const std::vector<F> *polys[NUM_EVALS] = { &Wpad, &Epad, &Lrow, &Lcol, &R.valA, &R.valB, &R.valC, &tInvRow, &R.row, &wInvRow, &R.tsRow, &tInvCol, &R.col, &wInvCol, &R.tsCol };
		G comm;
		F eval;
		std::vector<F> poly;
		batchOpenings(comm, eval, &poly, comms, ev, polys, cb);
		return EE::prove(proof.ee, ck, pk.ee, T, comm, poly, rInner, eval);
	}

	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const RelaxedR1CSInstance<E>& U)
	{
		if (U.X.size() != vk.numIO) return false;
		const size_t N = size_t(vk.N);
		const size_t nx = log2ceil(vk.numCons);
		const size_t nv = log2ceil(vk.numVars);
		const size_t logN = log2ceil(N);
		if (logN < nx || logN < nv + 1 || logN >= 40) return false;
		TR T(label());
		T.absorb("vk", vk.digest);
		T.absorb("U", U);
		std::vector<F> tau(nx);
		T.squeeze("t", tau.data(), nx);
		F zero;
		zero.clear();
		F e;
		std::vector<F> rOuter;
		if (!proof.scOuter.verify(e, rOuter, zero, nx, 3, T)) return false;
		{
			F expect = proof.evalAz * proof.evalBz - U.u * proof.evalCz - proof.evalEouter;
			expect *= EqPoly<F>::evaluate(tau, rOuter);
			if (e != expect) return false;
		}
		{
			F v[4] = { proof.evalAz, proof.evalBz, proof.evalCz, proof.evalEouter };
			T.absorb("e", v, 4);
		}
		std::vector<F> rOuterFull(logN);
		T.squeeze("p", rOuterFull.data(), logN - nx);
		for (size_t i = 0; i < nx; i++) rOuterFull[logN - nx + i] = rOuter[i];
		F factor = 1;
		for (size_t i = 0; i < logN - nx; i++) factor *= F(1) - rOuterFull[i];
		T.absorbPoint("e", proof.commLrow);
		T.absorbPoint("e", proof.commLcol);
		F c, gamma, r;
		T.squeeze("c", c);
		T.squeeze("g", gamma);
		T.squeeze("r", r);
		F c2;
		F::sqr(c2, c);
		T.absorbPoint("l", proof.commTinvRow);
		T.absorbPoint("l", proof.commWinvRow);
		T.absorbPoint("l", proof.commTinvCol);
		T.absorbPoint("l", proof.commWinvCol);
		std::vector<F> rho(logN);
		T.squeeze("r", rho.data(), logN);
		F s;
		T.squeeze("r", s);
		std::vector<F> coeffs(9);
		coeffs[0] = 1;
		for (int i = 1; i < 9; i++) coeffs[i] = coeffs[i - 1] * s;
		F claim = coeffs[6] * factor * (proof.evalAz + c * proof.evalBz + c2 * proof.evalCz) + coeffs[7] * factor * proof.evalEouter;
		std::vector<F> rInner;
		if (!proof.scInner.verify(e, rInner, claim, logN, 3, T)) return false;
		// the expected final value
		const F *ev = proof.evals;
		const F& evalW = ev[0];
		const F& evalE = ev[1];
		const F& evalLrow = ev[2];
		const F& evalLcol = ev[3];
		const F& evalValA = ev[4];
		const F& evalValB = ev[5];
		const F& evalValC = ev[6];
		const F& evalTinvRow = ev[7];
		const F& evalRow = ev[8];
		const F& evalWinvRow = ev[9];
		const F& evalTsRow = ev[10];
		const F& evalTinvCol = ev[11];
		const F& evalCol = ev[12];
		const F& evalWinvCol = ev[13];
		const F& evalTsCol = ev[14];
		const F eqRho = EqPoly<F>::evaluate(rho, rInner);
		const F eqOuter = EqPoly<F>::evaluate(rOuterFull, rInner);
		const F id = IdentityPoly<F>::evaluate(logN, rInner.data());
		const F evalTrow = id + gamma * eqOuter + r;
		const F evalWrow = evalRow + gamma * evalLrow + r;
		// the column table z~(rInner) = evalW + factor2 r0 (u, X)~(rest)
		F zEval;
		{
			const size_t l = logN - (nv + 1);
			F factor2 = 1;
			for (size_t i = 0; i < l; i++) factor2 *= F(1) - rInner[i];
			std::vector<F> uX(1 + U.X.size());
			uX[0] = U.u;
			for (size_t i = 0; i < U.X.size(); i++) uX[1 + i] = U.X[i];
			F evalX = SparsePoly<F>::evaluate(nv, uX.data(), uX.size(), rInner.data() + l + 1);
			zEval = evalW + factor2 * rInner[l] * evalX;
		}
		const F evalTcol = id + gamma * zEval + r;
		const F evalWcol = evalCol + gamma * evalLcol + r;
		const F maskedEq = MaskedEqPoly<F>::evaluate(rOuterFull, nv, rInner);
		F expect = coeffs[0] * (evalTinvRow - evalWinvRow)
			+ coeffs[1] * (evalTinvCol - evalWinvCol)
			+ coeffs[2] * eqRho * (evalTinvRow * evalTrow - evalTsRow)
			+ coeffs[3] * eqRho * (evalWinvRow * evalWrow - F(1))
			+ coeffs[4] * eqRho * (evalTinvCol * evalTcol - evalTsCol)
			+ coeffs[5] * eqRho * (evalWinvCol * evalWcol - F(1))
			+ coeffs[6] * evalLrow * evalLcol * (evalValA + c * evalValB + c2 * evalValC)
			+ coeffs[7] * eqOuter * evalE
			+ coeffs[8] * maskedEq * evalW;
		if (e != expect) return false;
		T.absorb("e", ev, NUM_EVALS);
		F cb;
		T.squeeze("c", cb);
		const G *comms[NUM_EVALS] = { &U.commW, &U.commE, &proof.commLrow, &proof.commLcol, &vk.comm.valA, &vk.comm.valB, &vk.comm.valC,
			&proof.commTinvRow, &vk.comm.row, &proof.commWinvRow, &vk.comm.tsRow, &proof.commTinvCol, &vk.comm.col, &proof.commWinvCol, &vk.comm.tsCol };
		G comm;
		F eval;
		batchOpenings(comm, eval, 0, comms, ev, 0, cb);
		return EE::verify(vk.ee, ck, T, comm, rInner, eval, proof.ee);
	}
private:
	// comm = sum cb^i comm_i, eval = sum cb^i ev_i, poly = sum cb^i poly_i (if poly != 0)
	static void batchOpenings(G& comm, F& eval, std::vector<F> *poly, const G *const *comms, const F *ev, const std::vector<F> *const *polys, const F& cb)
	{
		std::vector<F> pw(NUM_EVALS);
		pw[0] = 1;
		for (size_t i = 1; i < NUM_EVALS; i++) pw[i] = pw[i - 1] * cb;
		std::vector<G> pts(NUM_EVALS);
		for (size_t i = 0; i < NUM_EVALS; i++) pts[i] = *comms[i];
		G::mulVecConstRef(comm, pts.data(), pw.data(), NUM_EVALS);
		eval.clear();
		for (size_t i = 0; i < NUM_EVALS; i++) eval += pw[i] * ev[i];
		if (poly) {
			const size_t N = polys[0]->size();
			local::resizeZero(*poly, N);
			F *out = poly->data();
			parallelFor(N, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t i = 0; i < NUM_EVALS; i++) {
					assert(polys[i]->size() == N);
					const F *pi = polys[i]->data();
					F t;
					for (size_t j = begin; j < end; j++) {
						F::mul(t, pw[i], pi[j]);
						out[j] += t;
					}
				}
			});
		}
	}
};

} // mnova
