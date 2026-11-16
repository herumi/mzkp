#pragma once
/**
	@file
	@brief inner product argument (Bulletproofs style) as the evaluation argument of a Pedersen committed multilinear polynomial
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	Proves <a, b> = eval for comm = <a, G> (no blinding factor) where a is the polynomial (evaluations on the cube) and b = eq~(point, .).
	The extra generator Q = r h uses the blinding generator h of the commitment key (the committed polynomials are derandomized).
	The prover does not fold the generators explicitly : L and R of each round are MSMs over the original generators with the accumulated weights.
*/
#include <mnova/transcript.hpp>
#include <mnova/spartan/poly.hpp>

namespace mnova {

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
		F rq;
		T.squeeze("r", rq);
		G Q;
		G::mul(Q, ck.h, rq);
		std::vector<F> a, b;
		local::PoolGuard<F> ga(a), gb(b);
		local::poolCopy(a, poly);
		EqPoly<F>::evals(b, point);
		// weight[k] : the coefficient of the original generator G_k in the current folded generator at index idx[k]
		std::vector<F> weight;
		std::vector<uint32_t> idx;
		local::PoolGuard<F> gw(weight);
		local::PoolGuard<uint32_t> gi(idx);
		local::poolTake(weight, n);
		local::poolTake(idx, n);
		for (size_t k = 0; k < n; k++) {
			weight[k] = 1;
			idx[k] = uint32_t(k);
		}
		const size_t rounds = point.size();
		proof.L.resize(rounds);
		proof.R.resize(rounds);
		std::vector<G> pts;
		std::vector<F> sc;
		local::PoolGuard<G> gp(pts);
		local::PoolGuard<F> gs(sc);
		local::poolTake(pts, n);
		local::poolTake(sc, n);
		size_t m = n;
		for (size_t j = 0; j < rounds; j++) {
			const size_t half = m / 2;
			F cL, cR;
			innerProduct(cL, a.data(), b.data() + half, half); // <aL, bR>
			innerProduct(cR, a.data() + half, b.data(), half); // <aR, bL>
			// L = <aL, G_R> + cL Q, R = <aR, G_L> + cR Q over the original generators
			G L, R;
			// the generators with idx >= half (for L) are the k with bit j of k set (the folding halves the index each round)
			pts.clear();
			sc.clear();
			for (size_t k = 0; k < n; k++) {
				if (idx[k] >= half) {
					pts.push_back(ck.gen[k]);
					sc.push_back(a[idx[k] - half] * weight[k]);
				}
			}
			local::msm(L, pts.data(), sc.data(), pts.size());
			pts.clear();
			sc.clear();
			for (size_t k = 0; k < n; k++) {
				if (idx[k] < half) {
					pts.push_back(ck.gen[k]);
					sc.push_back(a[half + idx[k]] * weight[k]);
				}
			}
			local::msm(R, pts.data(), sc.data(), pts.size());
			G t;
			G::mul(t, Q, cL);
			L += t;
			G::mul(t, Q, cR);
			R += t;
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
			{
				F *pw = weight.data();
				uint32_t *pi = idx.data();
				parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
					for (size_t k = begin; k < end; k++) {
						if (pi[k] < half) {
							pw[k] *= rInv;
						} else {
							pw[k] *= r;
							pi[k] -= uint32_t(half);
						}
					}
				});
			}
			m = half;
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

} // mnova
