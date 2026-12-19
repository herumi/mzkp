#pragma once
/**
	@file
	@brief inner product argument (Bulletproofs style) as the evaluation argument of a Pedersen committed multilinear polynomial
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	Proves <a, b> = eval for comm = <a, G> (no blinding factor) where a is the polynomial (evaluations on the cube) and b = eq~(point, .).
	The extra generator Q = r h uses the blinding generator h of the commitment key (the committed polynomials are derandomized).
	The prover folds the generators every 3 rounds : L and R of the rounds between the foldings are MSMs over the current generators with the accumulated weights.
	MZKP_IPA_FOLD=K or K1,K2,... (experimental) changes the numbers of rounds (0 : never fold). The proof does not depend on it.
	The statement (comm, eval, point) is absorbed into the transcript before the first challenge, so the caller need not bind them in advance.
	The commitment key is not absorbed : the verifier must fix it.
*/
#include <string.h>
#include <mzkp/transcript.hpp>
#include <mzkp/spartan/poly.hpp>

namespace mzkp {

template<class G>
struct IPA {
	typedef typename G::Fr F;
	struct ProverKey {
	};
	struct VerifierKey {
	};
	static bool setup(ProverKey&, VerifierKey&, const CommitmentKey<G>&) { return true; }
	struct Proof {
		std::vector<G> L, R;
		F aHat;
		void save(local::Writer& w) const
		{
			w.writeVec(L);
			w.writeVec(R);
			w.writeElem(aHat);
		}
		void load(local::Reader& r)
		{
			r.readVec(L);
			r.readVec(R);
			r.readElem(aHat);
		}
		bool operator==(const Proof& rhs) const { return L == rhs.L && R == rhs.R && aHat == rhs.aHat; }
	};
	static void innerProduct(F& out, const F *a, const F *b, size_t n)
	{
		out = local::innerProduct(a, b, n);
	}
	/*
		the MSM for the sizes mcl does not run in parallel (n < 2048 = MCL_MSM_PAR_MIN_CHUNK) :
		split the points into at most getActiveNumThreads() chunks of at least 16 points and add the partial MSMs
	*/
	static void msmSmall(G& out, const G *pts, const F *sc, size_t n)
	{
		const size_t nt = getActiveNumThreads();
		size_t numChunk = n / 16;
		if (numChunk > nt) numChunk = nt;
		if (n >= 2048 || numChunk <= 1) {
			local::msm(out, pts, sc, n);
			return;
		}
		std::vector<G> part(numChunk);
		parallelFor(numChunk, 1, [&](size_t begin, size_t end, size_t) {
			for (size_t c = begin; c < end; c++) {
				const size_t lo = n * c / numChunk;
				const size_t hi = n * (c + 1) / numChunk;
				local::msm(part[c], pts + lo, sc + lo, hi - lo);
			}
		});
		out = part[0];
		for (size_t c = 1; c < numChunk; c++) out += part[c];
	}
	/*
		prove : comm = Com(poly) (blind 0), point (log2 n elements), eval = poly~(point)
		return false if the sizes do not match
	*/
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey&, Transcript<F>& T, const G& comm, const std::vector<F>& poly, const std::vector<F>& point, const F& eval)
	{
		const size_t n = poly.size();
		if (n == 0 || local::nextPow2(n) != n || (size_t(1) << point.size()) != n || ck.size() < n) return false;
		T.domSep("IPA");
		T.absorbPoint("U", comm);
		T.absorb("U", eval);
		T.absorb("U", point);
		F rq;
		T.squeeze("r", rq);
		G Q;
		G::mul(Q, ck.h, rq);
		std::vector<F> a, b;
		local::PoolGuard<F> ga(a), gb(b);
		local::poolCopy(a, poly);
		EqPoly<F>::evals(b, point);
		/*
			The current generators are base[0..nb), nb = cnt m where m is the current size of a and b.
			The folded generator i (i < m) is sum_{t < cnt} wt[t] base[i + t m] :
			the weight depends only on the block t because the folding halves the index each round.
		*/
		std::vector<F> wt(1, F(1)), wt2;
		const size_t rounds = point.size();
		proof.L.resize(rounds);
		proof.R.resize(rounds);
		std::vector<G> pts;
		std::vector<F> sc;
		local::PoolGuard<G> gp(pts);
		local::PoolGuard<F> gs(sc);
		local::poolTake(pts, n / 2);
		local::poolTake(sc, n / 2);
		// fold the generators after K rounds (default 3. MZKP_IPA_FOLD=K or K1,K2,... : the last one repeats, 0 : never)
		static const std::vector<size_t> Ks = []{
			std::vector<size_t> v;
			const char *e = getenv("MZKP_IPA_FOLD");
			while (e && *e) {
				v.push_back(size_t(atoi(e)));
				e = strchr(e, ',');
				if (e) e++;
			}
			if (v.empty()) v.push_back(3);
			return v;
		}();
		size_t kPos = 0, sinceFold = 0;
		const G *base = ck.gen.data(); // the current generators (nb points)
		size_t nb = n;
		std::vector<G> gbuf[2];
		local::PoolGuard<G> gg0(gbuf[0]), gg1(gbuf[1]);
		int gsel = 0;
		size_t m = n;
		for (size_t j = 0; j < rounds; j++) {
			const size_t half = m / 2;
			const size_t cnt = nb / m;
			F cL, cR;
			innerProduct(cL, a.data(), b.data() + half, half); // <aL, bR>
			innerProduct(cR, a.data() + half, b.data(), half); // <aR, bL>
			// L = <aL, G_R> + cL Q, R = <aR, G_L> + cR Q
			G L, R;
			if (cnt == 1 && wt[0].isOne()) {
				msmSmall(L, base + half, a.data(), half);
				msmSmall(R, base, a.data() + half, half);
			} else {
				const size_t num = cnt * half;
				G *pp = pts.data();
				F *ps = sc.data();
				const F *pa = a.data();
				const F *pw = wt.data();
				for (int lr = 0; lr < 2; lr++) {
					const size_t offP = lr == 0 ? half : 0; // the half of the generators
					const size_t offA = lr == 0 ? 0 : half; // the half of a
					parallelFor(num, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
						for (size_t q = begin; q < end; q++) {
							const size_t t = q / half;
							const size_t i = q % half;
							pp[q] = base[t * m + offP + i];
							F::mul(ps[q], pa[offA + i], pw[t]);
						}
					});
					msmSmall(lr == 0 ? L : R, pp, ps, num);
				}
			}
			{
				G tmp;
				G::mul(tmp, Q, cL);
				L += tmp;
				G::mul(tmp, Q, cR);
				R += tmp;
			}
			T.absorbPoint("L", L);
			T.absorbPoint("R", R);
			F r, rInv;
			T.squeeze("r", r);
			F::inv(rInv, r);
			proof.L[j] = L;
			proof.R[j] = R;
			// fold : a = r aL + rInv aR, b = rInv bL + r bR, G = rInv G_L + r G_R
			{
				F *pa = a.data();
				F *pb = b.data();
				parallelFor(half, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
					for (size_t i = begin; i < end; i++) {
						F x, y;
						F::mul(x, pa[i], r);
						F::mul(y, pa[half + i], rInv);
						pa[i] = x + y;
						F::mul(x, pb[i], rInv);
						F::mul(y, pb[half + i], r);
						pb[i] = x + y;
					}
				});
			}
			a.resize(half);
			b.resize(half);
			// the block t splits into 2t (the lower half, rInv) and 2t + 1 (the upper half, r)
			wt2.resize(cnt * 2);
			for (size_t t = 0; t < cnt; t++) {
				F::mul(wt2[t * 2], wt[t], rInv);
				F::mul(wt2[t * 2 + 1], wt[t], r);
			}
			wt.swap(wt2);
			m = half;
			sinceFold++;
			const size_t K = Ks[kPos];
			if (K > 0 && sinceFold >= K && m > 1) {
				// new generator i = sum_t wt[t] base[i + t m]
				std::vector<G>& ng = gbuf[gsel];
				local::poolTake(ng, m);
				const size_t c2 = nb / m;
				G *png = ng.data();
				const F *pw = wt.data();
				if (c2 == 2) {
					// ng[i] = base[i] + (wt[1] / wt[0]) base[m + i] with the weight wt[0]
					F ratio;
					F::div(ratio, pw[1], pw[0]);
					parallelFor(m, 16, [&](size_t begin, size_t end, size_t) {
						for (size_t i = begin; i < end; i++) {
							G tmp;
							G::mul(tmp, base[m + i], ratio);
							G::add(png[i], base[i], tmp);
						}
						G::normalizeVec(png + begin, png + begin, end - begin);
					});
					wt.resize(1);
				} else {
					// the scalars are common to all i : G::foldVec uses the batch affine addition over i
					// (it needs c2 <= 16 and at least 32 outputs. Otherwise foldVec is an MSM of c2 points per output, so split [0, m) finely)
					parallelFor(m, c2 <= 16 ? 32 : 1, [&](size_t begin, size_t end, size_t) {
						G::foldVec(png + begin, base + begin, pw, c2, end - begin, m);
					});
					wt.assign(1, F(1));
				}
				base = png;
				nb = m;
				gsel ^= 1;
				sinceFold = 0;
				if (kPos + 1 < Ks.size()) kPos++;
			}
		}
		proof.aHat = a[0];
		return true;
	}
	static bool verify(const VerifierKey&, const CommitmentKey<G>& ck, Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval, const Proof& proof)
	{
		const size_t rounds = point.size();
		if (rounds >= 32 || proof.L.size() != rounds || proof.R.size() != rounds) return false;
		const size_t n = size_t(1) << rounds;
		if (ck.size() < n) return false;
		T.domSep("IPA");
		T.absorbPoint("U", comm);
		T.absorb("U", eval);
		T.absorb("U", point);
		F rq;
		T.squeeze("r", rq);
		G Q;
		G::mul(Q, ck.h, rq);
		// P = comm + eval Q
		G P;
		G::mul(P, Q, eval);
		P += comm;
		std::vector<F> r(rounds), rInv(rounds);
		for (size_t j = 0; j < rounds; j++) {
			T.absorbPoint("L", proof.L[j]);
			T.absorbPoint("R", proof.R[j]);
			T.squeeze("r", r[j]);
			F::inv(rInv[j], r[j]);
		}
		// s[k] = prod_j (bit_j(k) ? r_j : rInv_j), bits MSB first
		std::vector<F> s;
		local::PoolGuard<F> gs(s);
		local::poolTake(s, n);
		s[0] = 1;
		for (size_t j = 0; j < rounds; j++) s[0] *= rInv[j];
		for (size_t k = 1; k < n; k++) {
			// the highest set bit of k is bit (rounds - 1 - j) of the round j
			size_t hb = 0;
			while ((size_t(2) << hb) <= k) hb++;
			const size_t j = rounds - 1 - hb;
			F r2;
			F::sqr(r2, r[j]);
			F::mul(s[k], s[k - (size_t(1) << hb)], r2);
		}
		// gHat = <G, s>, bHat = <b, s>
		G gHat;
		local::msm(gHat, ck.gen.data(), s.data(), n);
		std::vector<F> b;
		local::PoolGuard<F> gb(b);
		EqPoly<F>::evals(b, point);
		F bHat;
		innerProduct(bHat, b.data(), s.data(), n);
		// PHat = sum r_j^2 L_j + sum r_j^-2 R_j + P
		std::vector<G> pts;
		std::vector<F> sc;
		for (size_t j = 0; j < rounds; j++) {
			F t;
			F::sqr(t, r[j]);
			pts.push_back(proof.L[j]);
			sc.push_back(t);
			F::sqr(t, rInv[j]);
			pts.push_back(proof.R[j]);
			sc.push_back(t);
		}
		G PHat;
		G::mulVecConstRef(PHat, pts.data(), sc.data(), pts.size());
		PHat += P;
		// check PHat = aHat gHat + aHat bHat Q
		G lhs, t;
		G::mul(lhs, gHat, proof.aHat);
		G::mul(t, Q, proof.aHat * bHat);
		lhs += t;
		return lhs == PHat;
	}
};

} // mzkp
