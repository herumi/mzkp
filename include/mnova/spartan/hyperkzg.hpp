#pragma once
/**
	@file
	@brief HyperKZG : the evaluation argument of a multilinear polynomial committed by KZG (BN254 side)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The protocol follows src/provider/hyperkzg.rs of microsoft/Nova :
	- fold the polynomial ell - 1 times by the point (P_{i+1}[j] = P_i[2j] + x[ell-1-i] (P_i[2j+1] - P_i[2j])) and commit the folded ones,
	- open all P_i at r, -r, r^2 (the verifier checks P_{i+1}(r^2) from P_i(r), P_i(-r)),
	- batch the openings by q (over i) and d (over the three points) into one pairing check e(L, H) = e(R, tau H).
	The commitment key must be a KZG key (CommitmentKey::isKZG). The committed polynomial has no blinding factor.
*/
#include <mnova/transcript.hpp>
#include <mnova/spartan/poly.hpp>
#include <mnova/kzg.hpp>

namespace mnova {

template<class E>
struct HyperKZG {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef typename E::G2 G2;
	struct ProverKey {
	};
	struct VerifierKey {
		G2 H;
		G2 tauH;
	};
	struct Proof {
		std::vector<G> com; // Com(P_1), ..., Com(P_{ell-1})
		G w[3]; // the witnesses of the batched openings at r, -r, r^2
		std::vector<F> v; // v[3 i + k] = P_i(u_k)
		void save(local::Writer& wr) const
		{
			wr.writeVec(com);
			for (int k = 0; k < 3; k++) wr.writeElem(w[k]);
			wr.writeVec(v);
		}
		void load(local::Reader& r)
		{
			r.readVec(com);
			for (int k = 0; k < 3; k++) r.readElem(w[k]);
			r.readVec(v);
		}
		bool operator==(const Proof& rhs) const
		{
			return com == rhs.com && w[0] == rhs.w[0] && w[1] == rhs.w[1] && w[2] == rhs.w[2] && v == rhs.v;
		}
	};
	static bool setup(ProverKey&, VerifierKey& vk, const CommitmentKey<G>& ck)
	{
		if (!ck.isKZG()) return false;
		return KZGSRS::parseG2Bytes(vk.H, vk.tauH, ck.kzgG2);
	}
	// Horner (the chunks are evaluated in parallel and combined by the powers of u)
	static F evalUni(const std::vector<F>& p, const F& u)
	{
		const size_t n = p.size();
		const size_t nt = local::numChunks(n, local::PAR_MIN_CHUNK);
		std::vector<F> part(nt);
		std::vector<size_t> len(nt);
		const F *pp = p.data();
		parallelFor(n, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t tid) {
			F s;
			s.clear();
			for (size_t i = end; i > begin; ) {
				i--;
				s *= u;
				s += pp[i];
			}
			part[tid] = s;
			len[tid] = end - begin;
		});
		F s;
		s.clear();
		for (size_t t = nt; t > 0; ) {
			t--;
			// s = s u^len[t] + part[t]
			F pw;
			F::pow(pw, u, len[t]);
			s *= pw;
			s += part[t];
		}
		return s;
	}
	// h = (f - f(u)) / (X - u) by synthetic division (the remainder is dropped)
	static void divideByLinear(std::vector<F>& h, const std::vector<F>& f, const F& u)
	{
		const size_t n = f.size();
		h.resize(n - 1);
		h[n - 2] = f[n - 1];
		for (size_t i = n - 1; i > 1; i--) {
			F::mul(h[i - 2], h[i - 1], u);
			h[i - 2] += f[i - 1];
		}
	}
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey&, Transcript<F>& T, const G& /*comm*/, const std::vector<F>& poly, const std::vector<F>& point, const F& /*eval*/)
	{
		const size_t ell = point.size();
		const size_t n = poly.size();
		if (ell == 0 || n != (size_t(1) << ell) || ck.size() < n || !ck.isKZG()) return false;
		F zero;
		zero.clear();
		// fold
		std::vector<std::vector<F> > P(ell);
		P[0] = poly;
		for (size_t i = 0; i + 1 < ell; i++) {
			const std::vector<F>& src = P[i];
			std::vector<F>& dst = P[i + 1];
			dst.resize(src.size() / 2);
			const F& x = point[ell - 1 - i];
			const F *ps = src.data();
			F *pd = dst.data();
			parallelFor(dst.size(), local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t j = begin; j < end; j++) {
					F::sub(t, ps[2 * j + 1], ps[2 * j]);
					t *= x;
					F::add(pd[j], ps[2 * j], t);
				}
			});
		}
		proof.com.resize(ell - 1);
		{
			/*
				the large P[i] are committed one by one (the MSM runs on the pool) and
				the small ones (their MSMs are not parallel) are committed at the same time by the pool
			*/
			const size_t SMALL = 4096;
			size_t firstSmall = ell;
			for (size_t i = 1; i < ell; i++) {
				if (P[i].size() < SMALL) {
					firstSmall = i;
					break;
				}
				if (!ck.commit(proof.com[i - 1], P[i], zero)) return false;
			}
			if (firstSmall < ell) {
				const size_t m = ell - firstSmall;
				std::vector<int> ok(m, 0);
				parallelFor(m, 1, [&](size_t begin, size_t end, size_t) {
					for (size_t j = begin; j < end; j++) {
						const size_t i = firstSmall + j;
						ok[j] = ck.commit(proof.com[i - 1], P[i], zero) ? 1 : 0;
					}
				});
				for (size_t j = 0; j < m; j++) if (!ok[j]) return false;
			}
		}
		for (size_t i = 0; i < proof.com.size(); i++) T.absorbPoint("c", proof.com[i]);
		F r;
		T.squeeze("c", r);
		F u[3];
		u[0] = r;
		F::neg(u[1], r);
		F::sqr(u[2], r);
		// evaluations
		proof.v.resize(3 * ell);
		for (size_t i = 0; i < ell; i++) {
			for (int k = 0; k < 3; k++) proof.v[3 * i + k] = evalUni(P[i], u[k]);
		}
		T.absorb("v", proof.v);
		F q;
		T.squeeze("r", q);
		// B = sum q^i P_i
		std::vector<F> B(n);
		for (size_t j = 0; j < n; j++) B[j] = P[0][j];
		F qi = q;
		for (size_t i = 1; i < ell; i++) {
			const F *pi = P[i].data();
			F *pb = B.data();
			parallelFor(P[i].size(), local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t j = begin; j < end; j++) {
					F::mul(t, pi[j], qi);
					pb[j] += t;
				}
			});
			qi *= q;
		}
		// witnesses
		{
			// the three divisions (sequential recurrences) are done at the same time
			std::vector<F> h[3];
			parallelFor(3, 1, [&](size_t begin, size_t end, size_t) {
				for (size_t k = begin; k < end; k++) divideByLinear(h[k], B, u[k]);
			});
			for (int k = 0; k < 3; k++) {
				if (!ck.commit(proof.w[k], h[k], zero)) return false;
			}
		}
		for (int k = 0; k < 3; k++) T.absorbPoint("W", proof.w[k]);
		F d;
		T.squeeze("d", d); // to keep the transcript in sync with the verifier
		return true;
	}
	static bool verify(const VerifierKey& vk, const CommitmentKey<G>& /*ck*/, Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval, const Proof& proof)
	{
		const size_t ell = point.size();
		if (ell == 0 || ell >= 32 || proof.com.size() != ell - 1 || proof.v.size() != 3 * ell) return false;
		for (size_t i = 0; i < proof.com.size(); i++) T.absorbPoint("c", proof.com[i]);
		F r;
		T.squeeze("c", r);
		F u[3];
		u[0] = r;
		F::neg(u[1], r);
		F::sqr(u[2], r);
		// consistency : 2 r Y = r (1 - x)(ypos + yneg) + x (ypos - yneg)
		for (size_t i = 0; i < ell; i++) {
			const F& ypos = proof.v[3 * i];
			const F& yneg = proof.v[3 * i + 1];
			const F& Y = (i + 1 < ell) ? proof.v[3 * (i + 1) + 2] : eval;
			const F& x = point[ell - 1 - i];
			F lhs = r * Y;
			lhs += lhs;
			F rhs = r * (F(1) - x) * (ypos + yneg) + x * (ypos - yneg);
			if (lhs != rhs) return false;
		}
		T.absorb("v", proof.v);
		F q;
		T.squeeze("r", q);
		for (int k = 0; k < 3; k++) T.absorbPoint("W", proof.w[k]);
		F d, d2;
		T.squeeze("d", d);
		F::sqr(d2, d);
		// B_u[k] = sum q^i v[3 i + k]
		F Bu[3];
		for (int k = 0; k < 3; k++) {
			Bu[k].clear();
			F qi = 1;
			for (size_t i = 0; i < ell; i++) {
				Bu[k] += qi * proof.v[3 * i + k];
				qi *= q;
			}
		}
		// L = (1 + d + d^2) sum q^i com_i + u0 w0 + u1 d w1 + u2 d^2 w2 - (Bu0 + d Bu1 + d^2 Bu2) G
		std::vector<G> pts;
		std::vector<F> sc;
		const F s = F(1) + d + d2;
		F qi = 1;
		pts.push_back(comm);
		sc.push_back(s);
		for (size_t i = 1; i < ell; i++) {
			qi *= q;
			pts.push_back(proof.com[i - 1]);
			sc.push_back(s * qi);
		}
		pts.push_back(proof.w[0]);
		sc.push_back(u[0]);
		pts.push_back(proof.w[1]);
		sc.push_back(u[1] * d);
		pts.push_back(proof.w[2]);
		sc.push_back(u[2] * d2);
		pts.push_back(E::getBasePoint());
		F neg;
		F::neg(neg, Bu[0] + d * Bu[1] + d2 * Bu[2]);
		sc.push_back(neg);
		G L;
		G::mulVecConstRef(L, pts.data(), sc.data(), pts.size());
		// R = w0 + d w1 + d^2 w2
		G R, t;
		R = proof.w[0];
		G::mul(t, proof.w[1], d);
		R += t;
		G::mul(t, proof.w[2], d2);
		R += t;
		// e(L, H) e(-R, tau H) = 1
		G Ps[2] = { L, -R };
		G2 Qs[2] = { vk.H, vk.tauH };
		mcl::Fp12 f;
		mcl::millerLoopVec(f, Ps, Qs, 2);
		mcl::finalExp(f, f);
		return f.isOne();
	}
};

} // mnova
