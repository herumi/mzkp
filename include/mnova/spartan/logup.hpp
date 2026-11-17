#pragma once
/**
	@file
	@brief lookup argument : LogUp with the fractional sum-check by GKR
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	LogUp (Haboeck, ePrint 2022/1530) : all the rows w_i (i < n) are in the table { t_j } (j < N) iff there are multiplicities m_j such that
	  sum_i 1 / (alpha - w_i) = sum_j m_j / (alpha - t_j)
	as rational functions of alpha (if the characteristic is greater than n), so the equality at a random alpha is checked.
	The two sums of fractions are proved by the GKR protocol of Papini and Haboeck (ePrint 2023/1284) :
	the prover does not commit the inverses 1 / (alpha - w_i) ; the only new commitment is that of the multiplicities.

	- FracSumProof : the fractional sum-check. sum_i p_i / q_i = P / Q is reduced to the claims p~(r) and q~(r) of the multilinear extensions.
	- LogUpProof : the interactive part of the lookup. It reduces the lookup to the claims of the evaluations of the columns of the witness at rw
	  and that of the multiplicities at rt. The commitments are outside (the caller absorbs them to the transcript before prove / verify).
	- LookupArgumentT : LogUpProof with the commitments and the evaluation arguments (IPA / HyperKZG). It is not zero-knowledge.

	The order of the variables is that of spartan/poly.hpp (the first variable is the most significant bit of the index).
*/
#include <mnova/spartan/sumcheck.hpp>
#include <mnova/spartan/ipa.hpp>
#include <atomic>

namespace mnova {

namespace local {

/*
	the multilinear extension of the indicator of [0, n) in k variables at r (n <= 2^k), O(k)
*/
template<class F>
inline F prefixIndicatorEval(const F *r, size_t k, size_t n)
{
	assert(n <= (size_t(1) << k));
	if (n == (size_t(1) << k)) return F(1);
	// n < 2^k : walk from the top bit. acc = the weight of the blocks on the left which are entirely in [0, n)
	F acc, w;
	acc.clear();
	w = 1; // eq of the prefix of the bits of n
	for (size_t j = 0; j < k; j++) {
		const bool bit = (n >> (k - 1 - j)) & 1;
		if (bit) {
			// the half of the bit 0 is entirely inside
			F t;
			F::mul(t, w, r[j]);
			acc += w;
			acc -= t;
			w = t;
		} else {
			F t;
			F::mul(t, w, r[j]);
			w -= t;
		}
	}
	return acc;
}

} // mnova::local

/*
	fractional sum-check : sum_{i < 2^n} p_i / q_i = P / Q
	The layer k (k = 0, ..., n) has 2^k fractions and the fraction x of the layer k is the sum of the fractions x and x + 2^k of the layer k + 1 :
	  p_k(x) = p_{k+1}(0, x) q_{k+1}(1, x) + p_{k+1}(1, x) q_{k+1}(0, x), q_k(x) = q_{k+1}(0, x) q_{k+1}(1, x)
	(the new variable is the top one, so the two halves of a table are the two children).
	The claims p_k(r_k) and q_k(r_k) are batched by lambda and reduced by a sum-check of k variables to the four values
	p_{k+1}(b, rho), q_{k+1}(b, rho), which are reduced to the claims at r_{k+1} = (mu, rho) of the line through the two points.
	The verifier must check Q != 0 (a zero denominator makes the root (0, 0)-like and the sum meaningless).
*/
template<class F>
struct FracSumProof {
	F P, Q; // the root
	std::vector<SumcheckProof<F> > sc; // sc[k - 1] : the sum-check of the layer k (k rounds), k = 1, ..., n - 1
	std::vector<F> evals; // 4 n values : p(0, rho), p(1, rho), q(0, rho), q(1, rho) of the layer k + 1 for k = 0, ..., n - 1

	void save(local::Writer& w) const
	{
		w.writeElem(P);
		w.writeElem(Q);
		w.writeU64(sc.size());
		for (size_t i = 0; i < sc.size(); i++) sc[i].save(w);
		w.writeVec(evals);
	}
	void load(local::Reader& r)
	{
		r.readElem(P);
		r.readElem(Q);
		size_t n = r.readLen(1);
		if (!r.ok || n > 64) {
			r.fail();
			return;
		}
		sc.resize(n);
		for (size_t i = 0; i < n; i++) sc[i].load(r);
		r.readVec(evals);
	}
	/*
		prover : p and q (the size is 2^n) are consumed.
		r (n elements), evalP = p~(r), evalQ = q~(r)
		return false if the sizes are wrong
	*/
	bool prove(std::vector<F>& r, F& evalP, F& evalQ, std::vector<F>& p, std::vector<F>& q, Transcript<F>& T)
	{
		const size_t N = p.size();
		if (N == 0 || local::nextPow2(N) != N || q.size() != N) return false;
		const size_t n = log2ceil(N);
		// lp[k], lq[k] : the layer k
		std::vector<std::vector<F> > lp(n + 1), lq(n + 1);
		lp[n].swap(p);
		lq[n].swap(q);
		for (size_t k = n; k > 0; k--) {
			const size_t h = size_t(1) << (k - 1);
			local::poolTake(lp[k - 1], h);
			local::poolTake(lq[k - 1], h);
			const F *sp = lp[k].data();
			const F *sq = lq[k].data();
			F *dp = lp[k - 1].data();
			F *dq = lq[k - 1].data();
			parallelFor(h, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t, u;
				for (size_t x = begin; x < end; x++) {
					F::mul(t, sp[x], sq[h + x]);
					F::mul(u, sp[h + x], sq[x]);
					F::add(dp[x], t, u);
					F::mul(dq[x], sq[x], sq[h + x]);
				}
			});
		}
		P = lp[0][0];
		Q = lq[0][0];
		local::poolGive(lp[0]);
		local::poolGive(lq[0]);
		sc.clear();
		sc.resize(n > 0 ? n - 1 : 0);
		evals.resize(4 * n);
		{
			F v[2] = { P, Q };
			T.absorb("root", v, 2);
		}
		r.clear();
		F cp = P, cq = Q;
		for (size_t k = 0; k < n; k++) {
			F *e = &evals[4 * k];
			std::vector<F> rho;
			if (k == 0) {
				e[0] = lp[1][0];
				e[1] = lp[1][1];
				e[2] = lq[1][0];
				e[3] = lq[1][1];
			} else {
				F lambda;
				T.squeeze("l", lambda);
				F claim;
				F::mul(claim, lambda, cq);
				claim += cp;
				if (!sc[k - 1].proveFracLayer(rho, e, claim, r, lambda, lp[k + 1].data(), lq[k + 1].data(), T)) return false;
			}
			local::poolGive(lp[k + 1]);
			local::poolGive(lq[k + 1]);
			T.absorb("e", e, 4);
			F mu;
			T.squeeze("m", mu);
			// the claims at (mu, rho)
			F::sub(cp, e[1], e[0]);
			cp *= mu;
			cp += e[0];
			F::sub(cq, e[3], e[2]);
			cq *= mu;
			cq += e[2];
			r.resize(k + 1);
			r[0] = mu;
			for (size_t i = 0; i < k; i++) r[1 + i] = rho[i];
		}
		evalP = cp;
		evalQ = cq;
		return true;
	}
	/*
		verifier : the root (P, Q) of 2^n fractions is reduced to evalP = p~(r) and evalQ = q~(r), which the caller must check.
		Q != 0 is not checked here.
	*/
	bool verify(std::vector<F>& r, F& evalP, F& evalQ, size_t n, Transcript<F>& T) const
	{
		if (n > 64 || evals.size() != 4 * n || sc.size() != (n > 0 ? n - 1 : 0)) return false;
		{
			F v[2] = { P, Q };
			T.absorb("root", v, 2);
		}
		r.clear();
		F cp = P, cq = Q;
		for (size_t k = 0; k < n; k++) {
			const F *e = &evals[4 * k];
			std::vector<F> rho;
			if (k == 0) {
				// the root is the sum of the two fractions of the layer 1
				if (cp != e[0] * e[3] + e[1] * e[2]) return false;
				if (cq != e[2] * e[3]) return false;
			} else {
				F lambda;
				T.squeeze("l", lambda);
				F claim;
				F::mul(claim, lambda, cq);
				claim += cp;
				F fin;
				if (!sc[k - 1].verify(fin, rho, claim, k, 3, T)) return false;
				// fin = eq~(r, rho) (p0 q1 + p1 q0 + lambda q0 q1)
				F g = e[0] * e[3] + e[1] * e[2] + lambda * e[2] * e[3];
				if (fin != EqPoly<F>::evaluate(r, rho) * g) return false;
			}
			T.absorb("e", e, 4);
			F mu;
			T.squeeze("m", mu);
			F::sub(cp, e[1], e[0]);
			cp *= mu;
			cp += e[0];
			F::sub(cq, e[3], e[2]);
			cq *= mu;
			cq += e[2];
			r.resize(k + 1);
			r[0] = mu;
			for (size_t i = 0; i < k; i++) r[1 + i] = rho[i];
		}
		evalP = cp;
		evalQ = cq;
		return true;
	}
};

/*
	LogUp : the rows (w[0][i], ..., w[C-1][i]) for i < n are in the table { (t[0][j], ..., t[C-1][j]) } for j < N.
	The columns are combined by beta : the leaves of the witness side are 1 / (alpha - sum_c beta^c w[c][i]) and
	those of the table side are m[j] / (alpha - sum_c beta^c t[c][j]). The trees are padded to powers of two by 0 / 1.
	The result is the claims on the multilinear extensions of the columns padded by zeros :
	  evalW[c] = w[c]~(rw) (kw = log2ceil(n) variables), evalM = m~(rt) (kt = log2ceil(N) variables),
	which the caller checks by the commitments. The verifier evaluates the columns of the table at rt by itself (O(N)).
	The caller must absorb the commitments of w and m (and the table if it is not fixed) to the transcript before prove / verify,
	because alpha and beta must be chosen after them.
*/
template<class F>
struct LogUpProof {
	typedef std::vector<std::vector<F> > Cols;
	FracSumProof<F> fw, ft;
	std::vector<F> evalW;
	F evalM;

	void save(local::Writer& w) const
	{
		fw.save(w);
		ft.save(w);
		w.writeVec(evalW);
		w.writeElem(evalM);
	}
	void load(local::Reader& r)
	{
		fw.load(r);
		ft.load(r);
		r.readVec(evalW);
		r.readElem(evalM);
	}
	// true if the columns are not empty and have the same nonzero size
	static bool isValidCols(const Cols& c)
	{
		if (c.empty() || c[0].empty()) return false;
		for (size_t i = 1; i < c.size(); i++) {
			if (c[i].size() != c[0].size()) return false;
		}
		return true;
	}
private:
	static uint64_t hashRow(const Cols& c, size_t i)
	{
		uint64_t h = 0x9e3779b97f4a7c15ull;
		const size_t N = F::getUnitSize();
		for (size_t k = 0; k < c.size(); k++) {
			const mcl::Unit *u = c[k][i].getUnit();
			for (size_t j = 0; j < N; j++) {
				h ^= uint64_t(u[j]);
				h *= 0xff51afd7ed558ccdull;
				h ^= h >> 32;
			}
		}
		return h;
	}
	static bool equalRow(const Cols& a, size_t i, const Cols& b, size_t j)
	{
		for (size_t k = 0; k < a.size(); k++) {
			if (a[k][i] != b[k][j]) return false;
		}
		return true;
	}
	// q[i] = alpha - sum_c beta^c col[c][i] for i < n, 1 for the padding
	static void makeDenominators(std::vector<F>& q, const Cols& col, size_t size, const F& alpha, const F& beta)
	{
		const size_t n = col[0].size();
		local::poolTake(q, size);
		F *pq = q.data();
		parallelFor(size, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			F t;
			for (size_t i = begin; i < end; i++) {
				if (i >= n) {
					pq[i] = 1;
					continue;
				}
				// Horner from the last column
				t = col[col.size() - 1][i];
				for (size_t c = col.size() - 1; c > 0; c--) {
					t *= beta;
					t += col[c - 1][i];
				}
				F::sub(pq[i], alpha, t);
			}
		});
	}
	// sum_c beta^c v[c]
	static F combine(const std::vector<F>& v, const F& beta)
	{
		F t = v[v.size() - 1];
		for (size_t c = v.size() - 1; c > 0; c--) {
			t *= beta;
			t += v[c - 1];
		}
		return t;
	}
public:
	/*
		m[j] = the number of the rows of w equal to the row j of the table (the first one if the table has the same rows)
		return false if a row of w is not in the table
	*/
	static bool computeMultiplicities(std::vector<F>& m, const Cols& w, const Cols& t)
	{
		if (!isValidCols(w) || !isValidCols(t) || w.size() != t.size()) return false;
		const size_t n = w[0].size();
		const size_t N = t[0].size();
		// open addressing : slot = index + 1
		const size_t cap = local::nextPow2(2 * N);
		const size_t mask = cap - 1;
		std::vector<uint32_t> slot(cap, 0);
		if (N >= (uint64_t(1) << 32) - 1) return false;
		for (size_t j = 0; j < N; j++) {
			size_t pos = size_t(hashRow(t, j)) & mask;
			bool dup = false;
			while (slot[pos]) {
				if (equalRow(t, slot[pos] - 1, t, j)) {
					dup = true;
					break;
				}
				pos = (pos + 1) & mask;
			}
			if (!dup) slot[pos] = uint32_t(j + 1);
		}
		std::vector<std::atomic<uint32_t> > cnt(N);
		for (size_t j = 0; j < N; j++) cnt[j].store(0, std::memory_order_relaxed);
		std::atomic<bool> ok(true);
		parallelFor(n, local::SC_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				size_t pos = size_t(hashRow(w, i)) & mask;
				for (;;) {
					const uint32_t s = slot[pos];
					if (s == 0) {
						ok.store(false, std::memory_order_relaxed);
						return;
					}
					if (equalRow(w, i, t, s - 1)) {
						cnt[s - 1].fetch_add(1, std::memory_order_relaxed);
						break;
					}
					pos = (pos + 1) & mask;
				}
			}
		});
		if (!ok.load()) return false;
		m.resize(N);
		for (size_t j = 0; j < N; j++) m[j] = F(int64_t(cnt[j].load(std::memory_order_relaxed)));
		return true;
	}
	/*
		prover : m is the multiplicities (computeMultiplicities). A wrong m makes a proof which the verifier rejects.
		rw, rt : the points of the claims evalW, evalM
		return false if the sizes are wrong or a denominator is zero (negligible)
	*/
	bool prove(std::vector<F>& rw, std::vector<F>& rt, const Cols& w, const Cols& t, const std::vector<F>& m, Transcript<F>& T)
	{
		if (!isValidCols(w) || !isValidCols(t) || w.size() != t.size() || m.size() != t[0].size()) return false;
		const size_t n = w[0].size();
		const size_t N = t[0].size();
		const size_t kw = log2ceil(n);
		const size_t kt = log2ceil(N);
		F alpha, beta;
		T.squeeze("a", alpha);
		T.squeeze("b", beta);
		F zero;
		zero.clear();
		{
			std::vector<F> p, q;
			local::poolTake(p, size_t(1) << kw);
			for (size_t i = 0; i < p.size(); i++) {
				if (i < n) {
					p[i] = 1;
				} else {
					p[i].clear();
				}
			}
			makeDenominators(q, w, p.size(), alpha, beta);
			F eP, eQ;
			if (!fw.prove(rw, eP, eQ, p, q, T)) return false;
		}
		{
			std::vector<F> p, q;
			local::poolTake(p, size_t(1) << kt);
			for (size_t j = 0; j < p.size(); j++) {
				if (j < N) {
					p[j] = m[j];
				} else {
					p[j].clear();
				}
			}
			makeDenominators(q, t, p.size(), alpha, beta);
			F eP, eQ;
			if (!ft.prove(rt, eP, eQ, p, q, T)) return false;
		}
		if (fw.Q.isZero() || ft.Q.isZero()) return false;
		evalW.resize(w.size());
		for (size_t c = 0; c < w.size(); c++) {
			evalW[c] = evalPadded(w[c], rw);
		}
		evalM = evalPadded(m, rt);
		T.absorb("ev", evalW);
		T.absorb("ev", evalM);
		return true;
	}
	// v~(r) for v padded by zeros to 2^r.size()
	static F evalPadded(const std::vector<F>& v, const std::vector<F>& r)
	{
		std::vector<F> e;
		local::PoolGuard<F> ge(e);
		EqPoly<F>::evals(e, r);
		assert(v.size() <= e.size());
		const F *pv = v.data();
		const F *pe = e.data();
		struct Acc {
			F v;
			Acc() { v.clear(); }
			Acc& operator+=(const Acc& rhs) { v += rhs.v; return *this; }
		};
		Acc acc = parallelSum<Acc>(Acc(), v.size(), local::SC_MIN_CHUNK, [&](size_t begin, size_t end, Acc& s) {
			F t;
			for (size_t i = begin; i < end; i++) {
				F::mul(t, pv[i], pe[i]);
				s.v += t;
			}
		});
		return acc.v;
	}
	/*
		verifier : n is the number of the rows of the witness, t is the table
		The claims evalW[c] = w[c]~(rw) and evalM = m~(rt) are left to the caller.
	*/
	bool verify(std::vector<F>& rw, std::vector<F>& rt, size_t n, const Cols& t, Transcript<F>& T) const
	{
		if (n == 0 || !isValidCols(t) || evalW.size() != t.size()) return false;
		const size_t N = t[0].size();
		const size_t kw = log2ceil(n);
		const size_t kt = log2ceil(N);
		F alpha, beta;
		T.squeeze("a", alpha);
		T.squeeze("b", beta);
		F eP, eQ;
		F one = 1;
		// the witness side : p = [i < n], q = alpha [i < n] - sum_c beta^c w[c] + [i >= n]
		if (!fw.verify(rw, eP, eQ, kw, T)) return false;
		{
			const F A = local::prefixIndicatorEval(rw.data(), kw, n);
			if (eP != A) return false;
			if (eQ != alpha * A - combine(evalW, beta) + one - A) return false;
		}
		// the table side : p = m, q = alpha [j < N] - sum_c beta^c t[c] + [j >= N]
		if (!ft.verify(rt, eP, eQ, kt, T)) return false;
		{
			const F B = local::prefixIndicatorEval(rt.data(), kt, N);
			std::vector<F> evalT(t.size());
			for (size_t c = 0; c < t.size(); c++) evalT[c] = evalPadded(t[c], rt);
			if (eP != evalM) return false;
			if (eQ != alpha * B - combine(evalT, beta) + one - B) return false;
		}
		// the two sums are equal
		if (fw.Q.isZero() || ft.Q.isZero()) return false;
		if (fw.P * ft.Q != ft.P * fw.Q) return false;
		T.absorb("ev", evalW);
		T.absorb("ev", evalM);
		return true;
	}
};

/*
	lookup argument for committed columns :
	commW[c] = Com(w[c] padded by zeros, blind 0) are given, and all the rows of w are in the public table t.
	The proof is the commitment of the multiplicities, LogUpProof and the evaluation arguments of the columns at rw and of the multiplicities at rt.
	EE : the evaluation argument (IPA<G> or HyperKZG<E> with a KZG key). The size of the key must be >= max(2^kw, 2^kt).
	n >= 2 and N >= 2. Not zero-knowledge.
*/
template<class E, class EE = IPA<typename E::Point> >
struct LookupArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef typename LogUpProof<F>::Cols Cols;
	typedef typename EE::ProverKey ProverKey;
	typedef typename EE::VerifierKey VerifierKey;

	struct Proof {
		G commM;
		LogUpProof<F> logup;
		std::vector<typename EE::Proof> eeW;
		typename EE::Proof eeM;
		void save(local::Writer& w) const
		{
			w.writeElem(commM);
			logup.save(w);
			w.writeU64(eeW.size());
			for (size_t i = 0; i < eeW.size(); i++) eeW[i].save(w);
			eeM.save(w);
		}
		void load(local::Reader& r)
		{
			r.readElem(commM);
			logup.load(r);
			size_t n = r.readLen(1);
			if (!r.ok || n > 1024) {
				r.fail();
				return;
			}
			eeW.resize(n);
			for (size_t i = 0; i < n; i++) eeW[i].load(r);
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
private:
	// the statement : the sizes, the table and the commitments of the columns
	static void absorbStatement(Transcript<F>& T, size_t n, const Cols& t, const std::vector<G>& commW)
	{
		F v[3] = { F(int64_t(n)), F(int64_t(t[0].size())), F(int64_t(t.size())) };
		T.absorb("size", v, 3);
		for (size_t c = 0; c < t.size(); c++) T.absorb("t", t[c]);
		for (size_t c = 0; c < commW.size(); c++) T.absorbPoint("W", commW[c]);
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
public:
	// commit a column (padded by zeros) : the commitment which prove / verify take
	static bool commit(G& comm, const CommitmentKey<G>& ck, const std::vector<F>& v)
	{
		F zero;
		zero.clear();
		return ck.commit(comm, v, zero);
	}
	// return false if a row of w is not in t or the sizes are wrong
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey& pk, const std::vector<G>& commW, const Cols& w, const Cols& t)
	{
		typedef LogUpProof<F> L;
		if (!L::isValidCols(w) || !L::isValidCols(t) || w.size() != t.size() || commW.size() != w.size()) return false;
		const size_t n = w[0].size();
		const size_t N = t[0].size();
		if (n < 2 || N < 2) return false;
		const size_t sw = local::nextPow2(n);
		const size_t st = local::nextPow2(N);
		if (ck.size() < sw || ck.size() < st) return false;
		std::vector<F> m;
		if (!L::computeMultiplicities(m, w, t)) return false;
		if (!commit(proof.commM, ck, m)) return false;
		Transcript<F> T("LookupArgument");
		absorbStatement(T, n, t, commW);
		T.absorbPoint("M", proof.commM);
		std::vector<F> rw, rt;
		if (!proof.logup.prove(rw, rt, w, t, m, T)) return false;
		proof.eeW.resize(w.size());
		std::vector<F> poly;
		local::PoolGuard<F> gPoly(poly);
		for (size_t c = 0; c < w.size(); c++) {
			padCopy(poly, w[c], sw);
			if (!EE::prove(proof.eeW[c], ck, pk, T, commW[c], poly, rw, proof.logup.evalW[c])) return false;
		}
		padCopy(poly, m, st);
		return EE::prove(proof.eeM, ck, pk, T, proof.commM, poly, rt, proof.logup.evalM);
	}
	// n : the number of the rows of the witness
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const std::vector<G>& commW, size_t n, const Cols& t)
	{
		typedef LogUpProof<F> L;
		if (!L::isValidCols(t) || commW.size() != t.size() || proof.eeW.size() != t.size()) return false;
		const size_t N = t[0].size();
		if (n < 2 || N < 2) return false;
		for (size_t c = 0; c < commW.size(); c++) {
			if (!commW[c].isValid()) return false;
		}
		if (!proof.commM.isValid()) return false;
		Transcript<F> T("LookupArgument");
		absorbStatement(T, n, t, commW);
		T.absorbPoint("M", proof.commM);
		std::vector<F> rw, rt;
		if (!proof.logup.verify(rw, rt, n, t, T)) return false;
		for (size_t c = 0; c < commW.size(); c++) {
			if (!EE::verify(vk, ck, T, commW[c], rw, proof.logup.evalW[c], proof.eeW[c])) return false;
		}
		return EE::verify(vk, ck, T, proof.commM, rt, proof.logup.evalM, proof.eeM);
	}
};

} // mnova
