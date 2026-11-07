#pragma once
/**
	@file
	@brief CompressedSNARK : the succinct zero-knowledge proof of a RecursiveSNARK (Spartan + IPA on both curves)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The construction follows the CompressedSNARK of microsoft/Nova (src/nova/mod.rs) :
	1. fold the latest secondary pair into the running secondary pair (NIFS),
	2. fold a random satisfying relaxed pair into each running pair (NIFSRelaxed) : the folded witnesses are uniformly random (zero knowledge),
	3. take out the blinding factors of the folded witnesses and derandomize the instances,
	4. prove the two derandomized relaxed pairs by RelaxedR1CSSNARK.
	The verifier recomputes the IVC hashes, replays the foldings, derandomizes and verifies the two SNARKs. The proof size is O(log |F|).
*/
#include <mnova/nova.hpp>
#include <mnova/spartan/snark.hpp>
#include <mnova/spartan/ppsnark.hpp>
#include <mnova/spartan/hyperkzg.hpp>

namespace mnova {

/*
	S1, S2 : the SNARKs of the primary / secondary relaxed R1CS (RelaxedR1CSSNARK<E, EE> or PreprocessedR1CSSNARK<E, EE>)
*/
template<class E1, class E2, class S1 = RelaxedR1CSSNARK<E1>, class S2 = RelaxedR1CSSNARK<E2> >
struct CompressedSNARKT {
	typedef typename E1::Scalar F1;
	typedef typename E2::Scalar F2;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef PublicParamsT<E1, E2> PP;
	typedef RecursiveSNARKT<E1, E2> RS;

	struct ProverKey {
		typename S1::ProverKey pk1;
		typename S2::ProverKey pk2;
	};
	struct VerifierKey {
		typename S1::VerifierKey vk1;
		typename S2::VerifierKey vk2;
	};

	// the proof
	RelaxedR1CSInstance<E2> rU2; // the running secondary instance of the IVC proof
	R1CSInstance<E2> lu2; // the latest secondary instance
	G2 T2; // the proof of folding lu2 into rU2
	RelaxedR1CSInstance<E2> lur2; // the random relaxed instance
	G2 Tn2; // the proof of folding lur2
	RelaxedR1CSInstance<E1> rU1;
	RelaxedR1CSInstance<E1> lur1;
	G1 Tn1;
	F1 blindW1, blindE1; // the blinding factors taken out of the folded primary witness
	F2 blindW2, blindE2;
	typename S1::Proof snark1;
	typename S2::Proof snark2;
	std::vector<F1> zn;

	static bool setup(ProverKey& pk, VerifierKey& vk, const PP& pp)
	{
		if (!S1::setup(pk.pk1, vk.vk1, pp.ck1, pp.shape1)) return false;
		if (!S2::setup(pk.pk2, vk.vk2, pp.ck2, pp.shape2)) return false;
		return true;
	}
	/*
		prove from the IVC proof rs (rs must be verifiable ; it is not checked here)
	*/
	bool prove(const PP& pp, const ProverKey& pk, const RS& rs)
	{
		if (rs.i == 0) return false;
		// 1. fold the latest secondary pair
		rU2 = rs.rU2;
		lu2 = rs.lu2;
		RelaxedR1CSInstance<E2> Uf2;
		RelaxedR1CSWitness<E2> Wf2;
		{
			F2 rT;
			rT.setByCSPRNG();
			if (!NIFS<E2>::prove(T2, Uf2, Wf2, pp.ck2, pp.digest2, pp.shape2, rs.rU2, rs.rW2, rs.lu2, rs.lw2, rT)) return false;
		}
		// 2. fold random relaxed pairs
		RelaxedR1CSInstance<E2> Un2;
		RelaxedR1CSWitness<E2> Wn2;
		{
			RelaxedR1CSWitness<E2> lwr2;
			if (!R1CS<E2>::sampleRandomInstanceWitness(lur2, lwr2, pp.shape2, pp.ck2)) return false;
			F2 rT;
			rT.setByCSPRNG();
			if (!NIFSRelaxed<E2>::prove(Tn2, Un2, Wn2, pp.ck2, pp.digest2, pp.shape2, Uf2, Wf2, lur2, lwr2, rT)) return false;
		}
		rU1 = rs.rU1;
		RelaxedR1CSInstance<E1> Un1;
		RelaxedR1CSWitness<E1> Wn1;
		{
			RelaxedR1CSWitness<E1> lwr1;
			if (!R1CS<E1>::sampleRandomInstanceWitness(lur1, lwr1, pp.shape1, pp.ck1)) return false;
			F1 rT;
			rT.setByCSPRNG();
			if (!NIFSRelaxed<E1>::prove(Tn1, Un1, Wn1, pp.ck1, pp.digest1, pp.shape1, rs.rU1, rs.rW1, lur1, lwr1, rT)) return false;
		}
		// 3. derandomize
		Wn1.derandomize(blindW1, blindE1);
		Un1.derandomize(pp.ck1.h, blindW1, blindE1);
		Wn2.derandomize(blindW2, blindE2);
		Un2.derandomize(pp.ck2.h, blindW2, blindE2);
		// 4. the SNARKs
		if (!S1::prove(snark1, pp.ck1, pk.pk1, pp.shape1, Un1, Wn1)) return false;
		if (!S2::prove(snark2, pp.ck2, pk.pk2, pp.shape2, Un2, Wn2)) return false;
		zn = rs.zi;
		return true;
	}
	/*
		verify the proof of numSteps steps from z0 and output z_numSteps
	*/
	bool verify(std::vector<F1>& zOut, const VerifierKey& vk, const PP& pp, uint64_t numSteps, const std::vector<F1>& z0) const
	{
		if (numSteps == 0 || z0.size() != pp.arity || zn.size() != pp.arity) return false;
		if (lu2.X.size() != NUM_IO || rU1.X.size() != NUM_IO || rU2.X.size() != NUM_IO || lur1.X.size() != NUM_IO || lur2.X.size() != NUM_IO) return false;
		// the IVC hashes
		std::vector<F2> z0s, zis;
		local::resizeZero(z0s, 1);
		local::resizeZero(zis, 1);
		F1 h1;
		ivcHash<E2>(h1, pp.digest1, numSteps, z0, zn, rU2);
		F2 h2;
		ivcHash<E1>(h2, pp.digest2, numSteps, z0s, zis, rU1);
		F2 h1as2;
		if (!local::convertField(h1as2, h1)) return false;
		if (lu2.X[0] != h1as2 || lu2.X[1] != h2) return false;
		// replay the foldings
		RelaxedR1CSInstance<E2> Uf2, Un2;
		NIFS<E2>::verify(Uf2, pp.digest2, rU2, lu2, T2);
		NIFSRelaxed<E2>::verify(Un2, pp.digest2, Uf2, lur2, Tn2);
		RelaxedR1CSInstance<E1> Un1;
		NIFSRelaxed<E1>::verify(Un1, pp.digest1, rU1, lur1, Tn1);
		// derandomize
		Un1.derandomize(pp.ck1.h, blindW1, blindE1);
		Un2.derandomize(pp.ck2.h, blindW2, blindE2);
		// the SNARKs
		if (!S1::verify(snark1, vk.vk1, pp.ck1, Un1)) return false;
		if (!S2::verify(snark2, vk.vk2, pp.ck2, Un2)) return false;
		zOut = zn;
		return true;
	}
	bool operator==(const CompressedSNARKT& rhs) const
	{
		return rU2 == rhs.rU2 && lu2 == rhs.lu2 && T2 == rhs.T2 && lur2 == rhs.lur2 && Tn2 == rhs.Tn2 && rU1 == rhs.rU1 && lur1 == rhs.lur1 && Tn1 == rhs.Tn1
			&& blindW1 == rhs.blindW1 && blindE1 == rhs.blindE1 && blindW2 == rhs.blindW2 && blindE2 == rhs.blindE2
			&& snark1 == rhs.snark1 && snark2 == rhs.snark2 && zn == rhs.zn;
	}
	static const uint32_t MAGIC = 0x7363766e; // "nvcs"
	static const uint32_t VERSION = 1;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		rU2.save(w);
		lu2.save(w);
		w.writeElem(T2);
		lur2.save(w);
		w.writeElem(Tn2);
		rU1.save(w);
		lur1.save(w);
		w.writeElem(Tn1);
		w.writeElem(blindW1);
		w.writeElem(blindE1);
		w.writeElem(blindW2);
		w.writeElem(blindE2);
		snark1.save(w);
		snark2.save(w);
		w.writeVec(zn);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	size_t deserialize(const void *buf, size_t bufSize)
	{
		CompressedSNARKT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return 0;
		if (r.readU32() != VERSION) return 0;
		t.rU2.load(r);
		t.lu2.load(r);
		r.readElem(t.T2);
		t.lur2.load(r);
		r.readElem(t.Tn2);
		t.rU1.load(r);
		t.lur1.load(r);
		r.readElem(t.Tn1);
		r.readElem(t.blindW1);
		r.readElem(t.blindE1);
		r.readElem(t.blindW2);
		r.readElem(t.blindE2);
		t.snark1.load(r);
		t.snark2.load(r);
		r.readVec(t.zn);
		if (!r.ok) return 0;
		*this = std::move(t);
		return r.pos;
	}
};

// Pedersen + IPA on both curves
typedef CompressedSNARKT<BnEngine, GrumpkinEngine> CompressedSNARK;
// HyperKZG on the BN254 side (the primary commitment key must be a KZG key : PublicParams::setupKZG), IPA on the Grumpkin side
typedef CompressedSNARKT<BnEngine, GrumpkinEngine, RelaxedR1CSSNARK<BnEngine, HyperKZG<BnEngine> >, RelaxedR1CSSNARK<GrumpkinEngine> > CompressedSNARKKZG;
// the preprocessing SNARK with HyperKZG on the BN254 side (PublicParams::setupKZG with preprocessing = true), IPA on the Grumpkin side
typedef CompressedSNARKT<BnEngine, GrumpkinEngine, PreprocessedR1CSSNARK<BnEngine, HyperKZG<BnEngine> >, RelaxedR1CSSNARK<GrumpkinEngine> > CompressedSNARKPP;

} // mnova
