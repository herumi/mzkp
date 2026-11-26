#pragma once
/**
	@file
	@brief linear-size evaluation argument : the proof is the polynomial itself
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	Proves <a, b> = eval for comm = <a, G> (no blinding factor) where a is the polynomial (evaluations on the cube) and b = eq~(point, .),
	by sending a. The verifier computes the MSM <a, G> and the inner product <a, b>.
	It has the same interface as IPA (spartan/ipa.hpp) : the prover has nothing to compute and the proof has n scalars instead of 2 log2 n points.

	NOTICE : the polynomial is revealed, so this is only for a caller which opens a masked polynomial.
	ZkR1CSSNARK (spartan/zksnark.hpp) opens z = c LZ + d for a uniformly random d committed before the challenge c
	(the response of the sigma protocol, as the linear inner product argument of Hyrax / Spartan), which reveals nothing.
	Do not use it with RelaxedR1CSSNARK or the other callers which open the witness itself.
	With ZkR1CSSNARK the size of the proof is 2^(numVarsLog - rowBits) scalars, so choose rowBits about the half of numVarsLog.
*/
#include <mnova/transcript.hpp>
#include <mnova/spartan/poly.hpp>

namespace mnova {

template<class G>
struct LinearEE {
	typedef typename G::Fr F;
	struct ProverKey {
	};
	struct VerifierKey {
	};
	static bool setup(ProverKey&, VerifierKey&, const CommitmentKey<G>&) { return true; }
	struct Proof {
		std::vector<F> a;
		void save(local::Writer& w) const
		{
			w.writeVec(a);
		}
		void load(local::Reader& r)
		{
			r.readVec(a);
		}
		bool operator==(const Proof& rhs) const { return a == rhs.a; }
	};
	/*
		prove : comm = Com(poly) (blind 0), point (log2 n elements), eval = poly~(point)
		return false if the sizes do not match
	*/
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey&, Transcript<F>& T, const G& comm, const std::vector<F>& poly, const std::vector<F>& point, const F& eval)
	{
		const size_t n = poly.size();
		if (n == 0 || point.size() >= 32 || (size_t(1) << point.size()) != n || ck.size() < n) return false;
		T.domSep("LinearEE");
		T.absorbPoint("U", comm);
		T.absorb("U", eval);
		proof.a = poly;
		return true;
	}
	static bool verify(const VerifierKey&, const CommitmentKey<G>& ck, Transcript<F>& T, const G& comm, const std::vector<F>& point, const F& eval, const Proof& proof)
	{
		if (point.size() >= 32) return false;
		const size_t n = size_t(1) << point.size();
		if (proof.a.size() != n || ck.size() < n) return false;
		T.domSep("LinearEE");
		T.absorbPoint("U", comm);
		T.absorb("U", eval);
		// <a, b> = eval
		std::vector<F> b;
		local::PoolGuard<F> gb(b);
		EqPoly<F>::evals(b, point);
		if (local::innerProduct(proof.a.data(), b.data(), n) != eval) return false;
		// <a, G> = comm
		G P;
		local::msm(P, ck.gen.data(), proof.a.data(), n);
		return P == comm;
	}
};

} // mnova
