#pragma once
/**
	@file
	@brief non-interactive folding scheme (NIFS) of Nova for committed relaxed R1CS
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/config.hpp>
#include <mzkp/r1cs.hpp>
#include <mzkp/poseidon.hpp>
#include <mzkp/transcript.hpp>

namespace mzkp {

namespace local {

/*
	FIELD_BYTE bytes little endian of x (zero padded)
	BLS12-381 (no cycle): the byte size of F, that is, FIELD_BYTE for the scalar field and BASE_BYTE for the base field (buf must have MAX_FIELD_BYTE bytes for it)
*/
template<class F>
inline void toLE(uint8_t *buf, const F& x)
{
	const size_t byteSize = F::getByteSize();
	assert(byteSize == FIELD_BYTE || byteSize == BASE_BYTE);
	size_t n = x.getLittleEndian(buf, byteSize);
	assert(n > 0);
	mcl::bint::clearN(buf + n, byteSize - n);
}

// FIELD_BYTE bytes little endian of a non-negative integer x (x < 2^(8 FIELD_BYTE))
inline void vintToLE(uint8_t buf[FIELD_BYTE], const mcl::Vint& x)
{
	assert(!x.isNegative());
	bool b = mcl::fp::convertArrayAsLE(buf, FIELD_BYTE, x.getUnit(), x.getUnitSize());
	assert(b); (void)b;
}

/*
	y = x as an element of the other field
	The value must be less than the modulus of G (e.g. a HASH_BIT-bit digest or a small u).
	return false if x is not less than the modulus of G.
*/
template<class G, class F>
inline bool convertField(G& y, const F& x)
{
	uint8_t buf[MAX_FIELD_BYTE];
	toLE(buf, x);
	// the fields have the same byte size except for BLS12-381: drop the zeros of the top
	size_t n = F::getByteSize();
	const size_t max = G::getByteSize();
	while (n > max && buf[n - 1] == 0) n--;
	if (n > max) return false;
	bool b;
	y.setArray(&b, buf, n);
	return b;
}

// the limbs of x (little endian, LIMB_BIT bits each) as N_LIMBS elements of G
template<class G, class F>
inline void toLimbs(G *limbs, const F& x)
{
	assert(F::getByteSize() == FIELD_BYTE);
	uint8_t buf[MAX_FIELD_BYTE];
	toLE(buf, x);
	for (size_t i = 0; i < N_LIMBS; i++) {
		// setArray instead of the assignment (FpT(int64_t) treats values >= 2^63 as negative)
		bool b;
		limbs[i].setArray(&b, buf + i * (LIMB_BIT / 8), LIMB_BIT / 8);
		assert(b); (void)b;
	}
}

// the N_CHUNKS chunks of CHUNK_BIT bits (the lowest first) of x as elements of G
template<class G, class F>
inline void toChunks(G *chunks, const F& x)
{
	assert(F::getByteSize() == FIELD_BYTE);
	uint8_t buf[MAX_FIELD_BYTE];
	toLE(buf, x);
	for (size_t i = 0; i < N_CHUNKS; i++) {
		bool b;
		chunks[i].setArray(&b, buf + i * (CHUNK_BIT / 8), CHUNK_BIT / 8);
		assert(b); (void)b;
	}
}

/*
	the affine coordinates of P as 2 N_CHUNKS elements of B (the base field of P is not B): the chunks of x, then those of y
	The point at infinity is all zeros ((0, 0) is not on the curve y^2 = x^3 + b with b != 0).
*/
template<class B, class G>
inline void pointToChunks(B *out, const G& P)
{
	// BLS12-381 (no cycle): not supported (a coordinate is BASE_BYTE bytes, which does not fit in N_CHUNKS chunks)
	static_assert(sizeof(B) > 0 && FIELD_BYTE == BASE_BYTE, "pointToChunks (ROScalar) requires the fields of the same size");
	G Q(P);
	Q.normalize();
	if (Q.isZero()) {
		for (size_t i = 0; i < 2 * N_CHUNKS; i++) out[i].clear();
		return;
	}
	toChunks(out, Q.x);
	toChunks(out + N_CHUNKS, Q.y);
}

// the lowest CHALLENGE_BIT bits of h as an element of G
template<class G, class F>
inline void toChallenge(G& r, const F& h)
{
	uint8_t buf[MAX_FIELD_BYTE];
	toLE(buf, h);
	bool b;
	r.setArray(&b, buf, CHALLENGE_BIT / 8);
	assert(b); (void)b;
}

/*
	the folding scalar r of the challenge c (< 2^CHALLENGE_BIT) with the GLV endomorphism phi = [lambda] of E::Point:
	r = (2 k1 + 1) + lambda (2 k2 + 1) where c = k1 + 2^64 k2 (k1, k2: 64 bits)
	The map c -> r is injective (a + b lambda = 0 mod the order needs |a| or |b| >= 2^126 for BN254 / Grumpkin and >= 2^190 for BN382 / Grumpkin382, and |2 k + 1| < 2^65),
	so r ranges over 2^CHALLENGE_BIT values as the plain challenge does.
	The EC circuit computes [r] Q = [2 k1 + 1] Q + [2 k2 + 1] phi(Q) with 64 shared doublings (PointGadget::scalarMulGLV),
	about half of the plain double-and-add of 128 bits. The circuit of E::Scalar computes r from the bits of c linearly (free).
*/
template<class E>
inline void challengeToGLVScalar(typename E::Scalar& r, const typename E::Scalar& c)
{
	typedef typename E::Scalar F;
	assert(CHALLENGE_BIT == 128);
	uint8_t buf[FIELD_BYTE];
	toLE(buf, c);
	for (size_t i = CHALLENGE_BIT / 8; i < FIELD_BYTE; i++) assert(buf[i] == 0);
	F k1, k2;
	bool b;
	k1.setArray(&b, buf, 8);
	assert(b);
	k2.setArray(&b, buf + 8, 8);
	assert(b); (void)b;
	k1 += k1;
	k1 += 1;
	k2 += k2;
	k2 += 1;
	F::mul(r, k2, E::glvLambda());
	r += k1;
}

} // mzkp::local

/*
	random oracle for the engine E: Poseidon over E::Base
	The elements of E::Scalar (u, X, digest) are absorbed as described in the circuit of the other curve:
	a point as (x, y, isZero), a small scalar (u, digest < 2^HASH_BIT) as one element, a full scalar (X) as N_CHUNKS chunks (the lowest first).
*/
template<class E>
struct RO {
	typedef typename E::Scalar F;
	typedef typename E::Base B;
	typedef typename E::Point G;
	typedef typename PoseidonOf<B>::type Hash;
	std::vector<B> v;
	bool ok; // false if a value given to absorbSmall is not less than the modulus of B

	RO() : ok(true) {}
	void clear()
	{
		v.clear();
		ok = true;
	}
	// false if the absorbed values do not determine the input (the hash must not be used then)
	bool isOk() const { return ok; }
	void absorbBase(const B& x) { v.push_back(x); }
	/*
		x must be less than the modulus of B.
		Otherwise x and another value of F would be the same element of B, so zero is absorbed and isOk() returns false.
	*/
	void absorbSmall(const F& x)
	{
		B y;
		if (!local::convertField(y, x)) {
			y.clear();
			ok = false;
		}
		v.push_back(y);
	}
	void absorbDigest(const F& x) { absorbSmall(x); }
	void absorbChunks(const F& x)
	{
		B chunks[N_CHUNKS];
		local::toChunks(chunks, x);
		for (size_t i = 0; i < N_CHUNKS; i++) v.push_back(chunks[i]);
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
		for (size_t i = 0; i < U.X.size(); i++) absorbChunks(U.X[i]);
	}
	void absorb(const RelaxedR1CSInstance<E>& U)
	{
		absorbPoint(U.commW);
		absorbPoint(U.commE);
		absorbSmall(U.u);
		for (size_t i = 0; i < U.X.size(); i++) absorbChunks(U.X[i]);
	}
	// hash of all absorbed elements
	void squeeze(B& h) const
	{
		Hash::hash(h, v.data(), v.size());
	}
	// the challenge: the lowest CHALLENGE_BIT bits of the hash as an element of F
	void squeezeChallenge(F& r) const
	{
		B h;
		squeeze(h);
		local::toChallenge(r, h);
	}
	// the folding scalar of the challenge: the challenge itself (the verifier circuit of E::Base computes [r] Q by the plain double-and-add)
	static void toScalar(F& r, const F& c) { r = c; }
};

/*
	random oracle for the engine E over E::Scalar (the circuit of E::Scalar folds the instances of E itself as in CycleFold)
	The scalars (u, X, digest) are native. A point (coordinates in E::Base) is absorbed as 2 N_CHUNKS chunks the chunks of x, then those of y; the point at infinity as zeros.
*/
template<class E>
struct ROScalar {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef typename PoseidonOf<F>::type Hash;
	std::vector<F> v;

	void clear() { v.clear(); }
	bool isOk() const { return true; }
	void absorb(const F& x) { v.push_back(x); }
	void absorbDigest(const F& x) { v.push_back(x); }
	void absorbPoint(const G& P)
	{
		F c[2 * N_CHUNKS];
		local::pointToChunks(c, P);
		for (size_t i = 0; i < 2 * N_CHUNKS; i++) v.push_back(c[i]);
	}
	void absorb(const R1CSInstance<E>& U)
	{
		absorbPoint(U.commW);
		for (size_t i = 0; i < U.X.size(); i++) v.push_back(U.X[i]);
	}
	void absorb(const RelaxedR1CSInstance<E>& U)
	{
		absorbPoint(U.commW);
		absorbPoint(U.commE);
		v.push_back(U.u);
		for (size_t i = 0; i < U.X.size(); i++) v.push_back(U.X[i]);
	}
	void squeeze(F& h) const
	{
		Hash::hash(h, v.data(), v.size());
	}
	void squeezeChallenge(F& r) const
	{
		F h;
		squeeze(h);
		local::toChallenge(r, h);
	}
	// the folding scalar of the challenge: the GLV form (the point operations are delegated to the EC circuit, which uses the endomorphism)
	static void toScalar(F& r, const F& c) { local::challengeToGLVScalar<E>(r, c); }
};

/*
	random oracle for the engine E by SHA-256 (Transcript) for a folding which no circuit verifies (DirectSNARK)
	Poseidon is needed only when the challenge is recomputed in a circuit. It absorbs X one element at a time
	(about 9 usec for each), which costs 57 ms for 3082 public inputs on the prover and on the verifier; SHA-256 takes 0.1 ms.
	The challenge is the lowest CHALLENGE_BIT bits of the squeezed value and the folding scalar is the challenge itself.
*/
template<class E>
struct ROTranscript {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	Transcript<F> T;

	ROTranscript() : T("NIFS") {}
	bool isOk() const { return true; }
	void absorbDigest(const F& x) { T.absorb("pp", x); }
	void absorbPoint(const G& P) { T.absorbPoint("P", P); }
	void absorb(const R1CSInstance<E>& U)
	{
		T.absorbPoint("u", U.commW);
		T.absorb("u", U.X);
	}
	void absorb(const RelaxedR1CSInstance<E>& U) { T.absorb("U", U); }
	void squeezeChallenge(F& r)
	{
		F h;
		T.squeeze("c", h);
		local::toChallenge(r, h);
	}
	static void toScalar(F& r, const F& c) { r = c; }
};

/*
	NIFS: fold a relaxed pair (U1, w1) and a strict pair (U2, w2) of the shape S into a relaxed pair (U, w)
	The challenge c = RO_(ppDigest, U1, U2, commT) (CHALLENGE_BIT bits) and the folding scalar r = RO_::toScalar(c).
	RO_ = RO<E> (Poseidon over E::Base; the verifier is written in the circuit of the other curve, r = c),
	ROScalar<E> (Poseidon over E::Scalar; the verifier is written in the circuit of E::Scalar and the point operations are delegated as in CycleFold,
	r = (2 k1 + 1) + lambda (2 k2 + 1) for c = k1 + 2^64 k2: local::challengeToGLVScalar)
	or ROTranscript<E> (SHA-256; only for a folding which no circuit verifies, r = c).
*/
template<class E, class RO_ = RO<E> >
struct NIFS {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	typedef RO_ RO;

	/*
		the challenge c (< 2^CHALLENGE_BIT); the folding scalar is RO_::toScalar(c)
		return false if RO_ can not absorb the instances (RO<E>: u of U1 is not less than the modulus of E::Base)
	*/
	static bool computeChallenge(F& c, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const R1CSInstance<E>& U2, const G& commT)
	{
		RO_ ro;
		ro.absorbDigest(ppDigest);
		ro.absorb(U1);
		ro.absorb(U2);
		ro.absorbPoint(commT);
		ro.squeezeChallenge(c);
		return ro.isOk();
	}
	static bool computeScalar(F& r, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const R1CSInstance<E>& U2, const G& commT)
	{
		F c;
		if (!computeChallenge(c, ppDigest, U1, U2, commT)) return false;
		RO_::toScalar(r, c);
		return true;
	}
	/*
		prover: (U1, w1) relaxed, (U2, w2) strict -> (U, w) relaxed and the proof commT
		rT: the blinding factor of commT (random for zk, 0 otherwise)
		return false if the sizes do not match S
		abc1, abc2 (optional): Az, Bz, Cz of the two pairs (see R1CS::commitTrelaxed).
		If abc1 is given, it holds those of the folded pair (U, w) on return (abc1 += r abc2).
	*/
	static bool prove(G& commT, RelaxedR1CSInstance<E>& U, RelaxedR1CSWitness<E>& w,
		const CommitmentKey<G>& ck, const F& ppDigest, const R1CSShape<F>& S,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const R1CSInstance<E>& U2, const R1CSWitness<E>& w2, const F& rT,
		R1CSProducts<F> *abc1 = 0, R1CSProducts<F> *abc2 = 0)
	{
		if (w1.W.size() != S.numVars || w2.W.size() != S.numVars || U1.X.size() != S.numIO || U2.X.size() != S.numIO || w1.E_.size() != S.numCons) return false;
		std::vector<F> T;
		local::PoolGuard<F> gT(T);
		R1CSProducts<F> tmp2;
		if (abc1 && abc2 == 0) abc2 = &tmp2; // needed to fold abc1
		if (!R::commitT(T, commT, S, ck, U1, w1, U2, w2, rT, abc1, abc2)) return false;
		F r;
		if (!computeScalar(r, ppDigest, U1, U2, commT)) return false;
		U = U1;
		U.fold(U2, commT, r);
		w = w1;
		w.fold(w2, T, rT, r);
		if (abc1) abc1->addMul(*abc2, r);
		return true;
	}
	// verifier: U = fold(U1, U2) with the proof commT. return false if the sizes of X are not the same or the challenge is not computed (see computeChallenge)
	static bool verify(RelaxedR1CSInstance<E>& U, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const R1CSInstance<E>& U2, const G& commT)
	{
		if (U1.X.size() != U2.X.size()) return false;
		F r;
		if (!computeScalar(r, ppDigest, U1, U2, commT)) return false;
		U = U1;
		U.fold(U2, commT, r);
		return true;
	}
};

/*
	NIFS for two relaxed pairs (used by the compressed SNARK to fold a random relaxed pair into the running pair)
	The challenge c = RO_(ppDigest, U1, U2, commT) absorbs both relaxed instances, the folding scalar is RO_::toScalar(c) as NIFS.
*/
template<class E, class RO_ = RO<E> >
struct NIFSRelaxed {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CS<E> R;
	typedef RO_ RO;

	// return false if RO_ can not absorb the instances (RO<E>: u of U1 or U2 is not less than the modulus of E::Base)
	static bool computeChallenge(F& c, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSInstance<E>& U2, const G& commT)
	{
		RO_ ro;
		ro.absorbDigest(ppDigest);
		ro.absorb(U1);
		ro.absorb(U2);
		ro.absorbPoint(commT);
		ro.squeezeChallenge(c);
		return ro.isOk();
	}
	static bool computeScalar(F& r, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSInstance<E>& U2, const G& commT)
	{
		F c;
		if (!computeChallenge(c, ppDigest, U1, U2, commT)) return false;
		RO_::toScalar(r, c);
		return true;
	}
	/*
		(U, w) may be the same objects as (U1, w1) (folded in place without a copy of the witness).
		abc1, abc2 (optional): Az, Bz, Cz of the two pairs (see R1CS::commitTrelaxed).
		If abc1 is given, it holds those of the folded pair (U, w) on return (abc1 += r abc2).
	*/
	static bool prove(G& commT, RelaxedR1CSInstance<E>& U, RelaxedR1CSWitness<E>& w,
		const CommitmentKey<G>& ck, const F& ppDigest, const R1CSShape<F>& S,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const RelaxedR1CSInstance<E>& U2, const RelaxedR1CSWitness<E>& w2, const F& rT,
		R1CSProducts<F> *abc1 = 0, R1CSProducts<F> *abc2 = 0)
	{
		if (w1.W.size() != S.numVars || w2.W.size() != S.numVars || U1.X.size() != S.numIO || U2.X.size() != S.numIO || w1.E_.size() != S.numCons || w2.E_.size() != S.numCons) return false;
		std::vector<F> T;
		local::PoolGuard<F> gT(T);
		R1CSProducts<F> tmp2;
		if (abc1 && abc2 == 0) abc2 = &tmp2; // needed to fold abc1
		if (!R::commitTrelaxed(T, commT, S, ck, U1, w1, U2, w2, rT, abc1, abc2)) return false;
		F r;
		if (!computeScalar(r, ppDigest, U1, U2, commT)) return false;
		if (&U != &U1) U = U1;
		U.foldRelaxed(U2, commT, r);
		if (&w != &w1) w = w1;
		w.foldRelaxed(w2, T, rT, r);
		if (abc1) abc1->addMul(*abc2, r);
		return true;
	}
	// return false if the sizes of X are not the same or the challenge is not computed (see computeChallenge)
	static bool verify(RelaxedR1CSInstance<E>& U, const F& ppDigest, const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSInstance<E>& U2, const G& commT)
	{
		if (U1.X.size() != U2.X.size()) return false;
		F r;
		if (!computeScalar(r, ppDigest, U1, U2, commT)) return false;
		U = U1;
		U.foldRelaxed(U2, commT, r);
		return true;
	}
};

} // mzkp
