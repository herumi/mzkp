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
	- batch the openings by q (over i) into B = sum q^i P_i.
	The openings of B at the three points S = { r, -r, r^2 } are proved by two commitments instead of the three quotients of Nova
	(the multi-point opening of Shplonk, Boneh-Drake-Fisch-Gabizon, ePrint 2020/081) :
	- Z(X) = (X - r)(X + r)(X - r^2), R(X) = the polynomial of degree < 3 such that R(u) = B(u) for u in S,
	- the prover sends Com(h) for h = (B - R) / Z, and gets z,
	- L(X) = B(X) - R(z) - Z(z) h(X) vanishes at z, and the prover sends Com(w) for w = L / (X - z),
	- the verifier makes Com(L) = sum q^i Com(P_i) - R(z) G - Z(z) Com(h) and checks e(Com(L) + z Com(w), H) = e(Com(w), tau H).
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
		G w[2]; // w[0] = Com((B - R) / Z), w[1] = Com(L / (X - z))
		std::vector<F> v; // v[3 i + k] = P_i(u_k)
		void save(local::Writer& wr) const
		{
			wr.writeVec(com);
			for (int k = 0; k < 2; k++) wr.writeElem(w[k]);
			wr.writeVec(v);
		}
		void load(local::Reader& r)
		{
			r.readVec(com);
			for (int k = 0; k < 2; k++) r.readElem(w[k]);
			r.readVec(v);
		}
		bool operator==(const Proof& rhs) const
		{
			return com == rhs.com && w[0] == rhs.w[0] && w[1] == rhs.w[1] && v == rhs.v;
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
	/*
		the synthetic division of f[0..n) by X - u in place : f[0] = f(u) (the remainder) and f[1..n) = the quotient
		(g[i] = f[i] + u g[i + 1] from the top)
		The chunks are processed in parallel : the value carried into a chunk from the above is
		the value at u of the part above it, which is computed from the Horner values of the chunks.
	*/
	static void divideByLinear(F *f, size_t n, const F& u)
	{
		const size_t nt = local::numChunks(n, local::PAR_MIN_CHUNK);
		if (nt <= 1) {
			F g;
			g.clear();
			for (size_t i = n; i > 0; ) {
				i--;
				g *= u;
				g += f[i];
				f[i] = g;
			}
			return;
		}
		// the chunk c is [c n / nt, (c + 1) n / nt)
		auto chunkBegin = [&](size_t c) { return size_t(uint64_t(c) * n / nt); };
		std::vector<F> carry(nt);
		parallelFor(nt, 1, [&](size_t begin, size_t end, size_t) {
			for (size_t c = begin; c < end; c++) {
				const size_t b = chunkBegin(c);
				F g;
				g.clear();
				for (size_t i = chunkBegin(c + 1); i > b; ) {
					i--;
					g *= u;
					g += f[i];
				}
				carry[c] = g; // sum_{i in the chunk} f[i] u^(i - b)
			}
		});
		// carry[c] = sum_{i >= chunkBegin(c + 1)} f[i] u^(i - chunkBegin(c + 1))
		{
			F above;
			above.clear();
			for (size_t c = nt; c > 0; ) {
				c--;
				F pw;
				F::pow(pw, u, chunkBegin(c + 1) - chunkBegin(c));
				pw *= above;
				pw += carry[c];
				carry[c] = above;
				above = pw;
			}
		}
		parallelFor(nt, 1, [&](size_t begin, size_t end, size_t) {
			for (size_t c = begin; c < end; c++) {
				const size_t b = chunkBegin(c);
				F g = carry[c];
				for (size_t i = chunkBegin(c + 1); i > b; ) {
					i--;
					g *= u;
					g += f[i];
					f[i] = g;
				}
			}
		});
	}
	// false if r, -r, r^2 are not distinct (r = 0, 1, -1)
	static bool setPoints(F u[3], const F& r)
	{
		u[0] = r;
		F::neg(u[1], r);
		F::sqr(u[2], r);
		return u[0] != u[1] && u[0] != u[2] && u[1] != u[2];
	}
	// R(z) for R(X) = c[0] + c[1] (X - u[0]) + c[2] (X - u[0])(X - u[1]) and Z(z) = (z - u[0])(z - u[1])(z - u[2])
	static void evalRZ(F& Rz, F& Zz, const F c[3], const F u[3], const F& z)
	{
		F t0, t1, t2;
		F::sub(t0, z, u[0]);
		F::sub(t1, z, u[1]);
		F::sub(t2, z, u[2]);
		Rz = c[2] * t1;
		Rz += c[1];
		Rz *= t0;
		Rz += c[0];
		Zz = t0 * t1 * t2;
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
		if (!setPoints(u, r)) return false;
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
		/*
			D = B is divided by X - u[0], X - u[1], X - u[2] one after another in place :
			D[k] = c[k] (the coefficients of R in the Newton form) and D[3..n) = h = (B - R) / Z
		*/
		F c[3];
		{
			std::vector<F> D(B);
			for (size_t k = 0; k < 3; k++) {
				if (k < n) {
					divideByLinear(D.data() + k, n - k, u[k]);
					c[k] = D[k];
				} else {
					c[k].clear();
				}
			}
			const size_t hn = n > 3 ? n - 3 : 0;
			if (!ck.commit(proof.w[0], D.data() + (hn ? 3 : 0), hn, zero)) return false;
			T.absorbPoint("W", proof.w[0]);
			F z;
			T.squeeze("z", z);
			F Rz, Zz;
			evalRZ(Rz, Zz, c, u, z);
			// B = L = B - R(z) - Z(z) h
			{
				const F *ph = D.data() + 3;
				F *pb = B.data();
				parallelFor(hn, local::PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
					F t;
					for (size_t j = begin; j < end; j++) {
						F::mul(t, ph[j], Zz);
						pb[j] -= t;
					}
				});
				B[0] -= Rz;
			}
			// B[1..n) = L / (X - z) (B[0] = L(z) = 0)
			divideByLinear(B.data(), n, z);
			if (!B[0].isZero()) return false;
			if (!ck.commit(proof.w[1], B.data() + 1, n - 1, zero)) return false;
		}
		T.absorbPoint("W", proof.w[1]);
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
		if (!setPoints(u, r)) return false;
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
		T.absorbPoint("W", proof.w[0]);
		F z;
		T.squeeze("z", z);
		T.absorbPoint("W", proof.w[1]);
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
		// R in the Newton form by the divided differences of (u[k], Bu[k])
		F c[3], Rz, Zz;
		{
			F inv[3];
			F::sub(inv[0], u[1], u[0]);
			F::sub(inv[1], u[2], u[0]);
			F::sub(inv[2], u[2], u[1]);
			// one inversion (not zero because u[k] are distinct)
			{
				const F d01 = inv[0] * inv[1];
				F t = d01 * inv[2];
				F::inv(t, t);
				const F i2 = t * d01;
				t *= inv[2];
				const F i0 = t * inv[1];
				inv[1] = t * inv[0];
				inv[0] = i0;
				inv[2] = i2;
			}
			c[0] = Bu[0];
			c[1] = (Bu[1] - Bu[0]) * inv[0];
			c[2] = ((Bu[2] - Bu[0]) * inv[1] - c[1]) * inv[2];
		}
		evalRZ(Rz, Zz, c, u, z);
		// L = sum q^i com_i - Z(z) w0 - R(z) G + z w1
		std::vector<G> pts;
		std::vector<F> sc;
		F qi = 1;
		pts.push_back(comm);
		sc.push_back(qi);
		for (size_t i = 1; i < ell; i++) {
			qi *= q;
			pts.push_back(proof.com[i - 1]);
			sc.push_back(qi);
		}
		F neg;
		pts.push_back(proof.w[0]);
		F::neg(neg, Zz);
		sc.push_back(neg);
		pts.push_back(proof.w[1]);
		sc.push_back(z);
		pts.push_back(E::getBasePoint());
		F::neg(neg, Rz);
		sc.push_back(neg);
		G L;
		G::mulVecConstRef(L, pts.data(), sc.data(), pts.size());
		// e(L, H) e(-w1, tau H) = 1
		G Ps[2] = { L, -proof.w[1] };
		G2 Qs[2] = { vk.H, vk.tauH };
		mcl::Fp12 f;
		mcl::millerLoopVec(f, Ps, Qs, 2);
		mcl::finalExp(f, f);
		return f.isOne();
	}
};

} // mnova
