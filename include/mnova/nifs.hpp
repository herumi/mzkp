#pragma once
/**
	@file
	@brief non-interactive folding scheme (NIFS) of Nova for committed relaxed R1CS
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mnova/r1cs.hpp>
#include <mnova/poseidon.hpp>

namespace mnova {

// the number of bits of the folding challenge r
static const size_t CHALLENGE_BITS = 128;
// a value of the scalar field is represented by limbs of LIMB_BITS bits in the base field (for the random oracle and the circuit)
static const size_t LIMB_BITS = 64;
static const size_t N_LIMBS = 4;

namespace local {

// 32 bytes little endian of x (zero padded)
template<class F>
inline void toLE32(uint8_t buf[32], const F& x)
{
	memset(buf, 0, 32);
	size_t n = x.getLittleEndian(buf, 32);
	assert(n > 0); (void)n;
}

/*
	y = x as an element of the other field
	The value must be less than the modulus of G (e.g. a 250-bit digest or a small u).
	return false if x is not less than the modulus of G.
*/
template<class G, class F>
inline bool convertField(G& y, const F& x)
{
	uint8_t buf[32];
	toLE32(buf, x);
	bool b;
	y.setArray(&b, buf, 32);
	return b;
}

// the limbs of x (little endian, LIMB_BITS bits each) as N_LIMBS elements of G
template<class G, class F>
inline void toLimbs(G *limbs, const F& x)
{
	uint8_t buf[32];
	toLE32(buf, x);
	for (size_t i = 0; i < N_LIMBS; i++) {
		// setArray instead of the assignment (FpT(int64_t) treats values >= 2^63 as negative)
		bool b;
		limbs[i].setArray(&b, buf + i * (LIMB_BITS / 8), LIMB_BITS / 8);
		assert(b); (void)b;
	}
}

// the lowest CHALLENGE_BITS bits of h as an element of G
template<class G, class F>
inline void toChallenge(G& r, const F& h)
{
	uint8_t buf[32];
	toLE32(buf, h);
	bool b;
	r.setArray(&b, buf, CHALLENGE_BITS / 8);
	assert(b); (void)b;
}

} // mnova::local

/*
	random oracle for the engine E : Poseidon over E::Base
	The elements of E::Scalar (u, X, digest) are absorbed as described in the circuit of the other curve :
	a point as (x, y, isZero), a small scalar (u, digest < 2^250) as one element, a full scalar (X) as N_LIMBS limbs.
*/
template<class E>
struct RO {
	typedef typename E::Scalar F;
	typedef typename E::Base B;
	typedef typename E::Point G;
	typedef typename PoseidonOf<B>::type Hash;
	std::vector<B> v;

	void clear() { v.clear(); }
	void absorbBase(const B& x) { v.push_back(x); }
	// x must be less than the modulus of B
	void absorbSmall(const F& x)
	{
		B y;
		bool b = local::convertField(y, x);
		assert(b); (void)b;
		v.push_back(y);
	}
	void absorbLimbs(const F& x)
	{
		B limbs[N_LIMBS];
		local::toLimbs(limbs, x);
		for (size_t i = 0; i < N_LIMBS; i++) v.push_back(limbs[i]);
	}
	void absorbPoint(const G& P)
	{
		G Q(P);
		Q.normalize();
		if (Q.isZero()) {
			B zero;
			zero.clear();
			v.push_back(zero);
			v.push_back(zero);
			v.push_back(B(1));
		} else {
			v.push_back(Q.x);
			v.push_back(Q.y);
			B zero;
			zero.clear();
			v.push_back(zero);
		}
	}
	void absorb(const R1CSInstance<E>& U)
	{
		absorbPoint(U.commW);
		for (size_t i = 0; i < U.X.size(); i++) absorbLimbs(U.X[i]);
	}
	void absorb(const RelaxedR1CSInstance<E>& U)
	{
		absorbPoint(U.commW);
		absorbPoint(U.commE);
		absorbSmall(U.u);
		for (size_t i = 0; i < U.X.size(); i++) absorbLimbs(U.X[i]);
	}
	// hash of all absorbed elements
	void squeeze(B& h) const
	{
		Hash::hash(h, v.data(), v.size());
	}
	// the challenge : the lowest CHALLENGE_BITS bits of the hash as an element of F
	void squeezeChallenge(F& r) const
	{
		B h;
		squeeze(h);
		local::toChallenge(r, h);
	}
};

/*
	NIFS : fold a relaxed pair (U1, w1) and a strict pair (U2, w2) of the shape S into a relaxed pair (U, w)
	The challenge r = RO(ppDigest, U1, U2, commT) is computed by the Poseidon over E::Base so that the verifier can be written in the circuit of the other curve.
*/
template<class E>
struct NIFS {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;

	static void computeChallenge(F& r, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const R1CSInstance<E>& U2, const G& commT)
	{
		RO<E> ro;
		ro.absorbSmall(ppDigest);
		ro.absorb(U1);
		ro.absorb(U2);
		ro.absorbPoint(commT);
		ro.squeezeChallenge(r);
	}
	/*
		prover : (U1, w1) relaxed, (U2, w2) strict -> (U, w) relaxed and the proof commT
		rT : the blinding factor of commT (random for zk, 0 otherwise)
		return false if the sizes do not match S
	*/
	static bool prove(G& commT, RelaxedR1CSInstance<E>& U, RelaxedR1CSWitness<E>& w,
		const CommitmentKey<G>& ck, const F& ppDigest, const R1CSShape<F>& S,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const R1CSInstance<E>& U2, const R1CSWitness<E>& w2, const F& rT)
	{
		if (w1.W.size() != S.numVars || w2.W.size() != S.numVars || U1.X.size() != S.numIO || U2.X.size() != S.numIO || w1.E_.size() != S.numCons) return false;
		std::vector<F> T;
		if (!R::commitT(T, commT, S, ck, U1, w1, U2, w2, rT)) return false;
		F r;
		computeChallenge(r, ppDigest, U1, U2, commT);
		U = U1;
		U.fold(U2, commT, r);
		w = w1;
		w.fold(w2, T, rT, r);
		return true;
	}
	// verifier : U = fold(U1, U2) with the proof commT
	static void verify(RelaxedR1CSInstance<E>& U, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const R1CSInstance<E>& U2, const G& commT)
	{
		F r;
		computeChallenge(r, ppDigest, U1, U2, commT);
		U = U1;
		U.fold(U2, commT, r);
	}
};

/*
	NIFS for two relaxed pairs (used by the compressed SNARK to fold a random relaxed pair into the running pair)
	The challenge r = RO(ppDigest, U1, U2, commT) absorbs both relaxed instances.
*/
template<class E>
struct NIFSRelaxed {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;

	static void computeChallenge(F& r, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSInstance<E>& U2, const G& commT)
	{
		RO<E> ro;
		ro.absorbSmall(ppDigest);
		ro.absorb(U1);
		ro.absorb(U2);
		ro.absorbPoint(commT);
		ro.squeezeChallenge(r);
	}
	static bool prove(G& commT, RelaxedR1CSInstance<E>& U, RelaxedR1CSWitness<E>& w,
		const CommitmentKey<G>& ck, const F& ppDigest, const R1CSShape<F>& S,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const RelaxedR1CSInstance<E>& U2, const RelaxedR1CSWitness<E>& w2, const F& rT)
	{
		if (w1.W.size() != S.numVars || w2.W.size() != S.numVars || U1.X.size() != S.numIO || U2.X.size() != S.numIO || w1.E_.size() != S.numCons || w2.E_.size() != S.numCons) return false;
		std::vector<F> T;
		if (!R::commitTrelaxed(T, commT, S, ck, U1, w1, U2, w2, rT)) return false;
		F r;
		computeChallenge(r, ppDigest, U1, U2, commT);
		U = U1;
		U.foldRelaxed(U2, commT, r);
		w = w1;
		w.foldRelaxed(w2, T, rT, r);
		return true;
	}
	static void verify(RelaxedR1CSInstance<E>& U, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSInstance<E>& U2, const G& commT)
	{
		F r;
		computeChallenge(r, ppDigest, U1, U2, commT);
		U = U1;
		U.foldRelaxed(U2, commT, r);
	}
};

} // mnova
