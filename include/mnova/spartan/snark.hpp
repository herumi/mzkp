#pragma once
/**
	@file
	@brief Spartan (without preprocessing) for committed relaxed R1CS with the IPA evaluation argument
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The protocol follows src/spartan/snark.rs of microsoft/Nova :
	- outer sum-check : sum_x eq~(tau, x) (Az(x) Bz(x) - (u Cz(x) + E(x))) = 0 over the padded shape, z = (W, u, X)
	- inner sum-check : sum_y (A~(r_x, y) + r B~(r_x, y) + r^2 C~(r_x, y)) z~(y) = claimAz + r claimBz + r^2 claimCz, z zero padded to 2 numVars
	- the evaluations W~(r_y[1..]) and E~(r_x) are batched into one IPA
	The verifier evaluates A~, B~, C~ at (r_x, r_y) directly in O(nnz) (no preprocessing).
	The witness must be derandomized (rW = rE = 0) : the commitments are plain MSMs.
*/
#include <mnova/spartan/sumcheck.hpp>
#include <mnova/spartan/ipa.hpp>

namespace mnova {

/*
	EE : the evaluation argument (IPA<G> or HyperKZG<E>) with
	ProverKey, VerifierKey, Proof, setup(pk, vk, ck), prove(proof, ck, pk, T, comm, poly, point, eval), verify(vk, ck, T, comm, point, eval, proof)
*/
template<class E, class EE> struct ZkR1CSSNARK;

template<class E, class EE = IPA<typename E::Point> >
struct RelaxedR1CSSNARK {
	friend struct ZkR1CSSNARK<E, EE>; // spartan/zksnark.hpp uses accumulateABC and evaluateMatrices
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef MultilinearPoly<F> MP;
	typedef Transcript<F> TR;

	struct ProverKey {
		F vkDigest;
		typename EE::ProverKey ee;
		R1CSShape<F> S; // padded (so that prove does not copy the matrices every time)
	};
	struct VerifierKey {
		R1CSShape<F> S; // padded
		F digest;
		typename EE::VerifierKey ee;
	};
	struct Proof {
		SumcheckProof<F> scOuter;
		F claimAz, claimBz, claimCz, evalE;
		SumcheckProof<F> scInner;
		F evalW;
		SumcheckProof<F> scBatch;
		std::vector<F> evalsBatch;
		typename EE::Proof ee;

		void save(local::Writer& w) const
		{
			scOuter.save(w);
			w.writeElem(claimAz);
			w.writeElem(claimBz);
			w.writeElem(claimCz);
			w.writeElem(evalE);
			scInner.save(w);
			w.writeElem(evalW);
			scBatch.save(w);
			w.writeVec(evalsBatch);
			ee.save(w);
		}
		void load(local::Reader& r)
		{
			scOuter.load(r);
			r.readElem(claimAz);
			r.readElem(claimBz);
			r.readElem(claimCz);
			r.readElem(evalE);
			scInner.load(r);
			r.readElem(evalW);
			scBatch.load(r);
			r.readVec(evalsBatch);
			ee.load(r);
		}
		bool operator==(const Proof& rhs) const
		{
			return scOuter.polys == rhs.scOuter.polys && claimAz == rhs.claimAz && claimBz == rhs.claimBz && claimCz == rhs.claimCz && evalE == rhs.evalE
				&& scInner.polys == rhs.scInner.polys && evalW == rhs.evalW && scBatch.polys == rhs.scBatch.polys && evalsBatch == rhs.evalsBatch && ee == rhs.ee;
		}
	};

	// vk.S is the padded shape. ck must have at least vk.S.numCons generators.
	static bool setup(ProverKey& pk, VerifierKey& vk, const CommitmentKey<G>& ck, const R1CSShape<F>& S)
	{
		S.getPadded(vk.S);
		if (vk.S.numIO + 1 > vk.S.numVars) return false; // (u, X) must fit in the second half of z
		if (ck.size() < vk.S.numCons) return false;
		vk.S.getDigest(vk.digest);
		pk.vkDigest = vk.digest;
		pk.S = vk.S;
		return EE::setup(pk.ee, vk.ee, ck);
	}
	/*
		make the keys from those of the SNARK with another evaluation argument (pkFrom, vkFrom are moved and become unusable)
		Only the part of the evaluation argument is set up. If it returns false, nothing is changed.
	*/
	template<class PK, class VK>
	static bool convertKeys(ProverKey& pk, VerifierKey& vk, PK& pkFrom, VK& vkFrom, const CommitmentKey<G>& ck)
	{
		typename EE::ProverKey pkEE;
		typename EE::VerifierKey vkEE;
		if (!EE::setup(pkEE, vkEE, ck)) return false;
		pk.vkDigest = pkFrom.vkDigest;
		pk.S = std::move(pkFrom.S);
		pk.ee = pkEE;
		vk.S = std::move(vkFrom.S);
		vk.digest = vkFrom.digest;
		vk.ee = vkEE;
		return true;
	}
	// v.resize(n) with the new elements cleared (n >= v.size())
	static void padZero(std::vector<F>& v, size_t n)
	{
		const size_t n0 = v.size();
		assert(n0 <= n);
		v.resize(n);
		for (size_t i = n0; i < n; i++) v[i].clear();
	}
	// out = (in, 0, ..., 0) of the length n
	static void copyPad(std::vector<F>& out, const std::vector<F>& in, size_t n)
	{
		assert(in.size() <= n);
		local::poolTake(out, n);
		const size_t n0 = in.size();
		const F *src = in.data();
		F *dst = out.data();
		parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				if (i < n0) {
					dst[i] = src[i];
				} else {
					dst[i].clear();
				}
			}
		});
	}
	// L0(a) = prod (1 - a_j)
	static F L0(const F *a, size_t n)
	{
		F t = 1, s;
		for (size_t j = 0; j < n; j++) {
			F::sub(s, F(1), a[j]);
			t *= s;
		}
		return t;
	}
	/*
		prove : S is the (unpadded or padded) shape, (U, W) a satisfying relaxed pair with W.rW = W.rE = 0
		abc (optional) : Az, Bz, Cz of (U, W) for S0 if it is set (the caller guarantees it). They are taken (abc becomes empty).
	*/
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey& pk, const R1CSShape<F>& S0, const RelaxedR1CSInstance<E>& U, const RelaxedR1CSWitness<E>& W0, R1CSProducts<F> *abc = 0)
	{
		if (!W0.rW.isZero() || !W0.rE.isZero()) return false;
		// the padded shape of S0 made by setup
		const R1CSShape<F>& S = pk.S;
		if (S0.numCons > S.numCons || S0.numVars > S.numVars || S0.numIO != S.numIO) return false;
		if (S0.A.nnz() != S.A.nnz() || S0.B.nnz() != S.B.nnz() || S0.C.nnz() != S.C.nnz()) return false;
		if (W0.W.size() > S.numVars || W0.E_.size() > S.numCons || U.X.size() != S.numIO) return false;
		if (ck.size() < S.numCons) return false;
		const size_t numVars = S.numVars;
		const size_t numCons = S.numCons;
		// the zero-extended W and E : the only copies of the witness (they are consumed by the last sum-check)
		std::vector<MP> P(2);
		copyPad(P[0].Z, W0.W, numVars);
		copyPad(P[1].Z, W0.E_, numCons);
		const F *const padW = P[0].Z.data();
		const F *const padE = P[1].Z.data();
		const size_t nx = log2ceil(numCons);
		const size_t nvLog = log2ceil(numVars);
		const size_t ny = nvLog + 1;
		(void)ny; // used by the assert below

		TR T("RelaxedR1CSSNARK");
		T.absorb("vk", pk.vkDigest);
		T.absorb("U", U);
		// z = (W, u, X)
		std::vector<F> z;
		local::poolTake(z, 2 * numVars); // the capacity for the inner sum-check (makeZ shrinks the size)
		S.makeZ(z, padW, U.u, U.X.data());
		std::vector<F> tau(nx);
		T.squeeze("t", tau.data(), nx);
		// Az, Bz, Cz, uCzE
		std::vector<F> Az, Bz, Cz;
		local::PoolGuard<F> gCz(Cz); // Az and Bz are moved into the polynomials
		if (abc && abc->isSize(S0.numCons)) {
			// the rows added by the padding are empty and the moved columns hold the same values of z
			Az = std::move(abc->Az);
			Bz = std::move(abc->Bz);
			Cz = std::move(abc->Cz);
			abc->clear();
			padZero(Az, numCons);
			padZero(Bz, numCons);
			padZero(Cz, numCons);
		} else {
			S.mulVec(Az, Bz, Cz, z);
		}
		std::vector<F> uCzE;
		local::poolTake(uCzE, numCons);
		{
			const F& u = U.u;
			F *dst = uCzE.data();
			const F *pE = padE;
			parallelFor(numCons, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					F::mul(dst[i], u, Cz[i]);
					dst[i] += pE[i];
				}
			});
		}
		// outer sum-check (Az, Bz and uCzE are consumed)
		MP pA(std::move(Az)), pB(std::move(Bz)), pC(std::move(uCzE));
		std::vector<F> rx;
		F evalsOuter[3];
		F zero;
		zero.clear();
		if (!proof.scOuter.proveCubicWithEq(rx, evalsOuter, zero, tau, pA, pB, pC, T, true)) return false;
		proof.claimAz = evalsOuter[0];
		proof.claimBz = evalsOuter[1];
		std::vector<F> eqRx;
		local::PoolGuard<F> gEq(eqRx);
		EqPoly<F>::evals(eqRx, rx);
		proof.claimCz = local::innerProduct(Cz.data(), eqRx.data(), numCons);
		proof.evalE = local::innerProduct(padE, eqRx.data(), numCons);
		{
			F v[4] = { proof.claimAz, proof.claimBz, proof.claimCz, proof.evalE };
			T.absorb("claims_outer", v, 4);
		}
		F r;
		T.squeeze("r", r);
		F r2;
		F::sqr(r2, r);
		F claimInner = proof.claimAz + r * proof.claimBz + r2 * proof.claimCz;
		// ABC[col] = sum_row eq(rx)[row] (A + r B + r^2 C)[row][col], length 2 numVars
		std::vector<F> ABC;
		accumulateABC(ABC, S, eqRx, r, r2);
		padZero(z, 2 * numVars);
		MP pABC(std::move(ABC)), pZ(std::move(z));
		std::vector<F> ry;
		F evalsInner[2];
		if (!proof.scInner.proveQuadProd(ry, evalsInner, claimInner, pABC, pZ, T, S0.numVars, size_t(S.numIO) + 1)) return false;
		assert(ry.size() == ny);
		// W~(ry[1..])
		MP::evaluateWith(proof.evalW, padW, numVars, ry.data() + 1, nvLog);
		T.absorb("w", proof.evalW);
		// batch the two evaluations : (W, ry[1..], evalW) and (E, rx, evalE)
		F rho;
		T.squeeze("r", rho);
		std::vector<F> coeffs(2);
		coeffs[0] = 1;
		coeffs[1] = rho;
		std::vector<std::vector<F> > points(2);
		points[0].assign(ry.begin() + 1, ry.end());
		points[1] = rx;
		std::vector<F> claims(2);
		claims[0] = proof.evalW;
		claims[1] = proof.evalE;
		std::vector<F> rb;
		if (!proof.scBatch.proveBatchEval(rb, proof.evalsBatch, claims, P, points, coeffs, T)) return false;
		T.absorb("l", proof.evalsBatch);
		F c;
		T.squeeze("c", c);
		// the joint instance
		const size_t n = rb.size();
		G comm;
		G::mul(comm, U.commE, c);
		comm += U.commW;
		std::vector<F> poly;
		local::PoolGuard<F> gPoly(poly);
		local::resizeZero(poly, size_t(1) << n);
		{
			// P is consumed, so W and E are read from the unpadded W0
			F *dst = poly.data();
			const F *pW = W0.W.data();
			const F *pE = W0.E_.data();
			const size_t nW = W0.W.size();
			const size_t nE = W0.E_.size();
			parallelFor(nW > nE ? nW : nE, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = begin; i < end; i++) {
					if (i < nW) dst[i] = pW[i];
					if (i < nE) {
						F::mul(t, c, pE[i]);
						dst[i] += t;
					}
				}
			});
		}
		F eval = L0(rb.data(), n - nvLog) * proof.evalsBatch[0] + c * L0(rb.data(), n - nx) * proof.evalsBatch[1];
		return EE::prove(proof.ee, ck, pk.ee, T, comm, poly, rb, eval);
	}
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const RelaxedR1CSInstance<E>& U)
	{
		const R1CSShape<F>& S = vk.S;
		if (U.X.size() != S.numIO) return false;
		const size_t numVars = S.numVars;
		const size_t numCons = S.numCons;
		const size_t nx = log2ceil(numCons);
		const size_t nvLog = log2ceil(numVars);
		const size_t ny = nvLog + 1;
		TR T("RelaxedR1CSSNARK");
		T.absorb("vk", vk.digest);
		T.absorb("U", U);
		std::vector<F> tau(nx);
		T.squeeze("t", tau.data(), nx);
		// outer
		F e;
		std::vector<F> rx;
		F zero;
		zero.clear();
		if (!proof.scOuter.verify(e, rx, zero, nx, 3, T)) return false;
		{
			F expect = proof.claimAz * proof.claimBz - U.u * proof.claimCz - proof.evalE;
			expect *= EqPoly<F>::evaluate(tau, rx);
			if (e != expect) return false;
		}
		{
			F v[4] = { proof.claimAz, proof.claimBz, proof.claimCz, proof.evalE };
			T.absorb("claims_outer", v, 4);
		}
		F r;
		T.squeeze("r", r);
		F r2;
		F::sqr(r2, r);
		F claimInner = proof.claimAz + r * proof.claimBz + r2 * proof.claimCz;
		// inner
		std::vector<F> ry;
		if (!proof.scInner.verify(e, ry, claimInner, ny, 2, T)) return false;
		{
			// z~(ry) = (1 - ry[0]) W~(ry[1..]) + ry[0] (u, X)~(ry[1..])
			std::vector<F> uX(1 + U.X.size());
			uX[0] = U.u;
			for (size_t i = 0; i < U.X.size(); i++) uX[1 + i] = U.X[i];
			F evalX = SparsePoly<F>::evaluate(nvLog, uX.data(), uX.size(), ry.data() + 1);
			F evalZ = (F(1) - ry[0]) * proof.evalW + ry[0] * evalX;
			F evA, evB, evC;
			evaluateMatrices(evA, evB, evC, S, rx, ry);
			F expect = (evA + r * evB + r2 * evC) * evalZ;
			if (e != expect) return false;
		}
		T.absorb("w", proof.evalW);
		// batch
		F rho;
		T.squeeze("r", rho);
		std::vector<F> coeffs(2);
		coeffs[0] = 1;
		coeffs[1] = rho;
		std::vector<F> claims(2);
		claims[0] = proof.evalW;
		claims[1] = proof.evalE;
		std::vector<size_t> nr(2);
		nr[0] = nvLog;
		nr[1] = nx;
		std::vector<F> rb;
		if (!proof.scBatch.verifyBatch(e, rb, claims, nr, coeffs, 2, T)) return false;
		if (proof.evalsBatch.size() != 2) return false;
		const size_t n = rb.size();
		{
			std::vector<F> ryTail(ry.begin() + 1, ry.end());
			std::vector<F> rbW(rb.begin() + (n - nvLog), rb.end());
			std::vector<F> rbE(rb.begin() + (n - nx), rb.end());
			F expect = coeffs[0] * EqPoly<F>::evaluate(ryTail, rbW) * proof.evalsBatch[0] + coeffs[1] * EqPoly<F>::evaluate(rx, rbE) * proof.evalsBatch[1];
			if (e != expect) return false;
		}
		T.absorb("l", proof.evalsBatch);
		F c;
		T.squeeze("c", c);
		G comm;
		G::mul(comm, U.commE, c);
		comm += U.commW;
		F eval = L0(rb.data(), n - nvLog) * proof.evalsBatch[0] + c * L0(rb.data(), n - nx) * proof.evalsBatch[1];
		return EE::verify(vk.ee, ck, T, comm, rb, eval, proof.ee);
	}
private:
	// out[col] += coef sum_{row in [begin, end)} eqRx[row] M[row][col]
	// the nonzeros 1 and -1 are added without the multiplication (local::addMulSmall)
	static void accumulate(F *out, const SparseMatrix<F>& M, const std::vector<F>& eqRx, const F& coef, size_t begin, size_t end)
	{
		const F minusOne = -1;
		const bool coefIsOne = coef.isOne();
		for (size_t row = begin; row < end; row++) {
			F s;
			if (coefIsOne) {
				s = eqRx[row];
			} else {
				F::mul(s, eqRx[row], coef);
			}
			if (s.isZero()) continue;
			for (uint32_t k = M.rowPtr[row]; k < M.rowPtr[row + 1]; k++) {
				local::addMulSmall(out[M.colIdx[k]], M.val[k], s, minusOne);
			}
		}
	}
	/*
		ABC[col] = sum_row eqRx[row] (A + r B + r^2 C)[row][col] (the length is 2 numVars)
		The rows scatter to the columns, so each chunk of the rows has its own array and the arrays are summed.
		The number of the chunks is at most ABC_MAX_CHUNKS to bound the memory (2 numVars elements per chunk).
	*/
	// out[col] += val s[row] for the nonzeros of M of the columns [colBegin, colEnd) (the other columns are skipped)
	static void accumulateCols(F *out, const SparseMatrix<F>& M, const F *s, size_t colBegin, size_t colEnd)
	{
		const F minusOne = -1;
		const size_t numRows = M.numRows;
		const uint32_t width = uint32_t(colEnd - colBegin);
		const uint32_t *rowPtr = M.rowPtr.data();
		const uint32_t *colIdx = M.colIdx.data();
		for (size_t row = 0; row < numRows; row++) {
			for (uint32_t k = rowPtr[row]; k < rowPtr[row + 1]; k++) {
				const uint32_t c = colIdx[k];
				if (uint32_t(c - uint32_t(colBegin)) >= width) continue;
				local::addMulSmall(out[c], M.val[k], s[row], minusOne);
			}
		}
	}
	/*
		ABC[col] = sum_row eqRx[row] (A + r B + r2 C)[row][col]
		parallel : a thread owns a range of the columns and reads all the nonzeros to add those of its columns,
		so that no thread needs a private table of the size of ABC and nothing is merged
		(reading the column indices is much cheaper than clearing, filling and merging the private tables).
		The ranges are balanced by the number of the nonzeros.
	*/
	static void accumulateABC(std::vector<F>& ABC, const R1CSShape<F>& S, const std::vector<F>& eqRx, const F& r, const F& r2)
	{
		const size_t PAR_MIN_NNZ = 32768;
		const size_t len = 2 * size_t(S.numVars);
		const size_t numRows = S.numCons;
		const F one = 1;
		const SparseMatrix<F> *Ms[3] = { &S.A, &S.B, &S.C };
		const size_t nt = local::numChunks(S.A.nnz() + S.B.nnz() + S.C.nnz(), PAR_MIN_NNZ);
		local::resizeZero(ABC, len);
		if (nt <= 1) {
			accumulate(ABC.data(), S.A, eqRx, one, 0, numRows);
			accumulate(ABC.data(), S.B, eqRx, r, 0, numRows);
			accumulate(ABC.data(), S.C, eqRx, r2, 0, numRows);
			return;
		}
		// sB = r eqRx, sC = r2 eqRx
		std::vector<F> sB, sC;
		local::PoolGuard<F> gB(sB), gC(sC);
		local::poolTake(sB, numRows);
		local::poolTake(sC, numRows);
		{
			const F *e = eqRx.data();
			F *pb = sB.data();
			F *pc = sC.data();
			parallelFor(numRows, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					F::mul(pb[i], e[i], r);
					F::mul(pc[i], e[i], r2);
				}
			});
		}
		// the ranges of the columns of the same number of the nonzeros : the histogram of the columns by the blocks of 2^COL_SHIFT
		const size_t COL_SHIFT = 8;
		const size_t numBlocks = (len >> COL_SHIFT) + 1;
		std::vector<uint32_t> hist(numBlocks);
		{
			std::vector<std::vector<uint32_t> > part(nt);
			for (int m = 0; m < 3; m++) {
				const uint32_t *colIdx = Ms[m]->colIdx.data();
				parallelFor(Ms[m]->nnz(), PAR_MIN_NNZ, [&](size_t begin, size_t end, size_t tid) {
					std::vector<uint32_t> h(numBlocks);
					for (size_t k = begin; k < end; k++) h[colIdx[k] >> COL_SHIFT]++;
					if (part[tid].empty()) {
						part[tid].swap(h);
					} else {
						for (size_t i = 0; i < numBlocks; i++) part[tid][i] += h[i];
					}
				});
			}
			for (size_t t = 0; t < nt; t++) {
				if (part[t].empty()) continue;
				for (size_t i = 0; i < numBlocks; i++) hist[i] += part[t][i];
			}
		}
		std::vector<size_t> bnd(nt + 1);
		{
			uint64_t total = 0;
			for (size_t i = 0; i < numBlocks; i++) total += hist[i];
			uint64_t sum = 0;
			size_t c = 1;
			bnd[0] = 0;
			for (size_t i = 0; i < numBlocks && c < nt; i++) {
				sum += hist[i];
				while (c < nt && sum * nt >= total * c) {
					bnd[c++] = (std::min)((i + 1) << COL_SHIFT, len);
				}
			}
			while (c <= nt) bnd[c++] = len;
		}
		F *out = ABC.data();
		const F *se[3] = { eqRx.data(), sB.data(), sC.data() };
		parallelFor(nt, 1, [&](size_t cBegin, size_t cEnd, size_t) {
			for (size_t c = cBegin; c < cEnd; c++) {
				if (bnd[c] == bnd[c + 1]) continue;
				for (int m = 0; m < 3; m++) accumulateCols(out, *Ms[m], se[m], bnd[c], bnd[c + 1]);
			}
		});
	}
	/*
		M~(rx, ry) = sum_row eq(rx)[row] sum_(col, val) eq(ry)[col] val for M = A, B, C
		This is the O(nnz) part of the verifier, so the rows are split into chunks of about PAR_MIN_NNZ nonzeros or more.
	*/
	static void evaluateMatrices(F& evA, F& evB, F& evC, const R1CSShape<F>& S, const std::vector<F>& rx, const std::vector<F>& ry)
	{
		std::vector<F> Tx, Ty;
		local::PoolGuard<F> gx(Tx), gy(Ty);
		EqPoly<F>::evals(Tx, rx);
		EqPoly<F>::evals(Ty, ry);
		assert(Tx.size() == S.numCons && Ty.size() == 2 * S.numVars);
		const size_t PAR_MIN_NNZ = 32768;
		const size_t numRows = S.numCons;
		const size_t nnz = S.A.nnz() + S.B.nnz() + S.C.nnz();
		const size_t maxChunks = nnz / PAR_MIN_NNZ;
		const size_t minRows = maxChunks <= 1 ? numRows : (numRows + maxChunks - 1) / maxChunks;
		const SparseMatrix<F> *M[3] = { &S.A, &S.B, &S.C };
		typedef local::Sum3<F> Sum3;
		const F minusOne = -1;
		const Sum3 acc = parallelSum<Sum3>(Sum3(), numRows, minRows, [&](size_t begin, size_t end, Sum3& sum) {
			F t, s;
			for (int j = 0; j < 3; j++) {
				const SparseMatrix<F>& m = *M[j];
				F& out = sum.v[j];
				for (size_t row = begin; row < end; row++) {
					s.clear();
					for (uint32_t k = m.rowPtr[row]; k < m.rowPtr[row + 1]; k++) {
						local::addMulSmall(s, m.val[k], Ty[m.colIdx[k]], minusOne);
					}
					F::mul(t, s, Tx[row]);
					out += t;
				}
			}
		});
		evA = acc.v[0];
		evB = acc.v[1];
		evC = acc.v[2];
	}
};

} // mnova
