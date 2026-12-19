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
	The openings of B at the three points S = { r, -r, r^2 } are proved by the multi-point opening of
	Shplonk (Boneh-Drake-Fisch-Gabizon, ePrint 2020/081) instead of the three quotients of Nova.
	Z(X) = (X - r)(X + r)(X - r^2), R(X) = the polynomial of degree < 3 such that R(u) = B(u) for u in S, h = (B - R) / Z.

	HyperKZGc2 (two commitments, the scheme of section 4 of Shplonk) :
	- the prover sends Com(h), and gets z,
	- L(X) = B(X) - R(z) - Z(z) h(X) vanishes at z, and the prover sends Com(w) for w = L / (X - z),
	- the verifier makes Com(L) = sum q^i Com(P_i) - R(z) G - Z(z) Com(h) and checks e(Com(L) + z Com(w), H) = e(Com(w), tau H).

	HyperKZGc1 (one commitment, the default : HyperKZG is its alias, the scheme of section 3 of Shplonk = the batch opening of KZG10 section 3.4) :
	- the prover sends only W = Com(h),
	- the verifier checks e(Com(B) - Com(R), H) = e(W, Z(tau) H).
	  Z(X) = X^3 - r^2 (X^2 + X) + r^4, so it is e(Com(B) - Com(R) - r^4 W, H) e(r^2 W, tau H + tau^2 H) e(-W, tau^3 H) = 1 :
	  three Miller loops with fixed G2 points and no scalar multiplication of G2.
	  Com(R) needs G, tau G, tau^2 G and the verifier key needs tau^2 H, tau^3 H.
	The prover of HyperKZGc1 does not compute L, the second division and the second MSM of the size of the polynomial.

	The commitment key must be a KZG key (CommitmentKey::isKZG). The committed polynomial has no blinding factor.
	The statement (comm, eval, point) is absorbed into the transcript before the first challenge, so the caller need not bind them in advance.
	(prove must be given the same comm and eval as verify.) The commitment key is not absorbed: the verifier must fix it.
*/
#include <mzkp/transcript.hpp>
#include <mzkp/spartan/poly.hpp>
#include <mzkp/kzg.hpp>

namespace mzkp {

namespace local {

// the common part of HyperKZGc2 and HyperKZGc1
template<class E>
struct HyperKZGBase {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef typename E::G2 G2;
	struct ProverKey {
	};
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
	// the statement is absorbed before the first challenge
	static void absorbStatement(Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval)
	{
		T.absorbPoint("U", comm);
		T.absorb("U", eval);
		T.absorb("U", point);
	}
	/*
		the prover up to the batching :
		fold poly, commit the folded ones (com), evaluate them at u[] = { r, -r, r^2 } (v) and B = sum q^i P_i
	*/
	static bool proveBatch(std::vector<G>& com, std::vector<F>& v, std::vector<F>& B, F u[3], const CommitmentKey<G>& ck, Transcript<F>& T, const G& comm, const std::vector<F>& poly, const std::vector<F>& point, const F& eval)
	{
		const size_t ell = point.size();
		const size_t n = poly.size();
		if (ell == 0 || n != (size_t(1) << ell) || ck.size() < n || !ck.isKZG()) return false;
		absorbStatement(T, comm, point, eval);
		F zero;
		zero.clear();
		// fold
		std::vector<std::vector<F> > P(ell);
		local::poolCopy(P[0], poly);
		for (size_t i = 0; i + 1 < ell; i++) {
			const std::vector<F>& src = P[i];
			std::vector<F>& dst = P[i + 1];
			local::poolTake(dst, src.size() / 2);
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
		com.resize(ell - 1);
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
				if (!ck.commit(com[i - 1], P[i], zero)) return false;
			}
			if (firstSmall < ell) {
				const size_t m = ell - firstSmall;
				std::vector<int> ok(m, 0);
				parallelFor(m, 1, [&](size_t begin, size_t end, size_t) {
					for (size_t j = begin; j < end; j++) {
						const size_t i = firstSmall + j;
						ok[j] = ck.commit(com[i - 1], P[i], zero) ? 1 : 0;
					}
				});
				for (size_t j = 0; j < m; j++) if (!ok[j]) return false;
			}
		}
		for (size_t i = 0; i < com.size(); i++) T.absorbPoint("c", com[i]);
		F r;
		T.squeeze("c", r);
		if (!setPoints(u, r)) return false;
		// evaluations
		v.resize(3 * ell);
		for (size_t i = 0; i < ell; i++) {
			for (int k = 0; k < 3; k++) v[3 * i + k] = evalUni(P[i], u[k]);
		}
		T.absorb("v", v);
		F q;
		T.squeeze("r", q);
		// B = sum q^i P_i
		local::poolCopy(B, P[0]);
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
		for (size_t i = 0; i < ell; i++) local::poolGive(P[i]);
		return true;
	}
	/*
		D[0..n) is divided by X - u[0], X - u[1], X - u[2] one after another in place :
		c[k] = the coefficients of the remainder R in the Newton form and D[3..n) = h = (D - R) / Z
	*/
	static void divideByZ(F c[3], F *D, size_t n, const F u[3])
	{
		for (size_t k = 0; k < 3; k++) {
			if (k < n) {
				divideByLinear(D + k, n - k, u[k]);
				c[k] = D[k];
			} else {
				c[k].clear();
			}
		}
	}
	/*
		the verifier up to the batching :
		check the folding by v, and set u[], c[] (R in the Newton form made from B(u[k]) = sum q^i v[3 i + k]) and
		(pts, sc) such that Com(B) = sum sc[i] pts[i]
	*/
	static bool verifyBatch(F u[3], F c[3], std::vector<G>& pts, std::vector<F>& sc, Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval, const std::vector<G>& com, const std::vector<F>& v)
	{
		const size_t ell = point.size();
		if (ell == 0 || ell >= 32 || com.size() != ell - 1 || v.size() != 3 * ell) return false;
		absorbStatement(T, comm, point, eval);
		for (size_t i = 0; i < com.size(); i++) T.absorbPoint("c", com[i]);
		F r;
		T.squeeze("c", r);
		if (!setPoints(u, r)) return false;
		// consistency : 2 r Y = r (1 - x)(ypos + yneg) + x (ypos - yneg)
		for (size_t i = 0; i < ell; i++) {
			const F& ypos = v[3 * i];
			const F& yneg = v[3 * i + 1];
			const F& Y = (i + 1 < ell) ? v[3 * (i + 1) + 2] : eval;
			const F& x = point[ell - 1 - i];
			F lhs = r * Y;
			lhs += lhs;
			F rhs = r * (F(1) - x) * (ypos + yneg) + x * (ypos - yneg);
			if (lhs != rhs) return false;
		}
		T.absorb("v", v);
		F q;
		T.squeeze("r", q);
		// B_u[k] = sum q^i v[3 i + k]
		F Bu[3];
		for (int k = 0; k < 3; k++) {
			Bu[k].clear();
			F qi = 1;
			for (size_t i = 0; i < ell; i++) {
				Bu[k] += qi * v[3 * i + k];
				qi *= q;
			}
		}
		// R in the Newton form by the divided differences of (u[k], Bu[k])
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
		pts.clear();
		sc.clear();
		F qi = 1;
		pts.push_back(comm);
		sc.push_back(qi);
		for (size_t i = 1; i < ell; i++) {
			qi *= q;
			pts.push_back(com[i - 1]);
			sc.push_back(qi);
		}
		return true;
	}
};

} // mzkp::local

// the opening by two commitments (two pairings). c2 / c1 : the number of the commitments of the opening
template<class E>
struct HyperKZGc2 : local::HyperKZGBase<E> {
	typedef local::HyperKZGBase<E> Base;
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef typename E::G2 G2;
	typedef typename Base::ProverKey ProverKey;
	using Base::divideByLinear;
	using Base::evalRZ;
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
		G2 Q[2];
		if (!KZGSRS::parseG2Bytes(Q, 2, ck.kzgG2)) return false;
		vk.H = Q[0];
		vk.tauH = Q[1];
		return true;
	}
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey&, Transcript<F>& T, const G& comm, const std::vector<F>& poly, const std::vector<F>& point, const F& eval)
	{
		std::vector<F> B;
		local::PoolGuard<F> gB(B);
		F u[3];
		if (!Base::proveBatch(proof.com, proof.v, B, u, ck, T, comm, poly, point, eval)) return false;
		const size_t n = B.size();
		F zero;
		zero.clear();
		F c[3];
		{
			std::vector<F> D;
			local::PoolGuard<F> gD(D);
			local::poolCopy(D, B);
			Base::divideByZ(c, D.data(), n, u);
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
	static bool verify(const VerifierKey& vk, const CommitmentKey<G>& ck, Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval, const Proof& proof)
	{
		if (ck.gen.empty()) return false;
		F u[3], c[3];
		std::vector<G> pts;
		std::vector<F> sc;
		if (!Base::verifyBatch(u, c, pts, sc, T, comm, point, eval, proof.com, proof.v)) return false;
		T.absorbPoint("W", proof.w[0]);
		F z;
		T.squeeze("z", z);
		T.absorbPoint("W", proof.w[1]);
		F Rz, Zz;
		evalRZ(Rz, Zz, c, u, z);
		// L = sum q^i com_i - Z(z) w0 - R(z) G + z w1
		F neg;
		pts.push_back(proof.w[0]);
		F::neg(neg, Zz);
		sc.push_back(neg);
		pts.push_back(proof.w[1]);
		sc.push_back(z);
		// G is the generator of the key (tau^0 G), which need not be the base point of the curve
		pts.push_back(ck.gen[0]);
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


// the opening by one commitment (three pairings with fixed G2 points)
template<class E>
struct HyperKZGc1 : local::HyperKZGBase<E> {
	typedef local::HyperKZGBase<E> Base;
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef typename E::G2 G2;
	typedef typename Base::ProverKey ProverKey;
	struct VerifierKey {
		G2 H;
		G2 S; // tau H + tau^2 H
		G2 tau3H;
		G tauG[3]; // tau^k G (zero if the commitment key is shorter)
	};
	struct Proof {
		std::vector<G> com; // Com(P_1), ..., Com(P_{ell-1})
		G w; // Com((B - R) / Z)
		std::vector<F> v; // v[3 i + k] = P_i(u_k)
		void save(local::Writer& wr) const
		{
			wr.writeVec(com);
			wr.writeElem(w);
			wr.writeVec(v);
		}
		void load(local::Reader& r)
		{
			r.readVec(com);
			r.readElem(w);
			r.readVec(v);
		}
		bool operator==(const Proof& rhs) const
		{
			return com == rhs.com && w == rhs.w && v == rhs.v;
		}
	};
	// the key must have H, tau H, tau^2 H, tau^3 H
	static bool setup(ProverKey&, VerifierKey& vk, const CommitmentKey<G>& ck)
	{
		if (!ck.isKZG() || ck.size() == 0) return false;
		G2 Q[4];
		if (!KZGSRS::parseG2Bytes(Q, 4, ck.kzgG2)) return false;
		vk.H = Q[0];
		G2::add(vk.S, Q[1], Q[2]);
		vk.S.normalize();
		vk.tau3H = Q[3];
		for (size_t k = 0; k < 3; k++) {
			if (k < ck.size()) {
				vk.tauG[k] = ck.gen[k];
			} else {
				vk.tauG[k].clear();
			}
		}
		return true;
	}
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey&, Transcript<F>& T, const G& comm, const std::vector<F>& poly, const std::vector<F>& point, const F& eval)
	{
		std::vector<F> B;
		local::PoolGuard<F> gB(B);
		F u[3];
		if (!Base::proveBatch(proof.com, proof.v, B, u, ck, T, comm, poly, point, eval)) return false;
		const size_t n = B.size();
		F zero;
		zero.clear();
		F c[3];
		Base::divideByZ(c, B.data(), n, u);
		const size_t hn = n > 3 ? n - 3 : 0;
		if (!ck.commit(proof.w, B.data() + (hn ? 3 : 0), hn, zero)) return false;
		T.absorbPoint("W", proof.w);
		return true;
	}
	static bool verify(const VerifierKey& vk, const CommitmentKey<G>& /*ck*/, Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval, const Proof& proof)
	{
		F u[3], c[3];
		std::vector<G> pts;
		std::vector<F> sc;
		if (!Base::verifyBatch(u, c, pts, sc, T, comm, point, eval, proof.com, proof.v)) return false;
		T.absorbPoint("W", proof.w);
		/*
			u[0] = r, u[1] = -r, u[2] = r^2, so
			R(X) = c[0] + c[1] (X - r) + c[2] (X^2 - r^2) = (c[0] - c[1] r - c[2] r^2) + c[1] X + c[2] X^2
			Z(X) = (X^2 - r^2)(X - r^2) = X^3 - r^2 (X^2 + X) + r^4
		*/
		const F& r = u[0];
		const F& r2 = u[2];
		F m[3];
		m[0] = c[0] - c[1] * r - c[2] * r2;
		m[1] = c[1];
		m[2] = c[2];
		// P0 = Com(B) - Com(R) - r^4 W
		for (int k = 0; k < 3; k++) {
			if (vk.tauG[k].isZero()) {
				// the polynomial is shorter than k + 1, so the coefficient must be zero
				if (!m[k].isZero()) return false;
				continue;
			}
			F neg;
			F::neg(neg, m[k]);
			pts.push_back(vk.tauG[k]);
			sc.push_back(neg);
		}
		{
			F r4;
			F::sqr(r4, r2);
			F::neg(r4, r4);
			pts.push_back(proof.w);
			sc.push_back(r4);
		}
		G Ps[3];
		G::mulVecConstRef(Ps[0], pts.data(), sc.data(), pts.size());
		G::mul(Ps[1], proof.w, r2);
		G::neg(Ps[2], proof.w);
		// e(P0, H) e(r^2 W, tau H + tau^2 H) e(-W, tau^3 H) = 1
		G2 Qs[3] = { vk.H, vk.S, vk.tau3H };
		mcl::Fp12 f;
		mcl::millerLoopVec(f, Ps, Qs, 3);
		mcl::finalExp(f, f);
		return f.isOne();
	}
};

// the default
template<class E>
using HyperKZG = HyperKZGc1<E>;

} // mzkp
