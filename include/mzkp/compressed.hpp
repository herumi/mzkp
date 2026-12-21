#pragma once
/**
	@file
	@brief CompressedSNARK: the succinct zero-knowledge proof of a RecursiveSNARK (Spartan + IPA on both curves)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The construction follows the CompressedSNARK of microsoft/Nova (src/nova/mod.rs) adapted to the CycleFold IVC proof:
	1. fold the latest primary pair into the running primary pair (NIFS over E1::Scalar),
	2. fold a random satisfying relaxed pair into each running pair (the primary and the EC one, NIFSRelaxed): the folded witnesses are uniformly random (zero knowledge),
	3. take out the blinding factors of the folded witnesses and derandomize the instances,
	4. prove the two derandomized relaxed pairs by RelaxedR1CSSNARK.
	The instances of the IVC proof (rU1, lu1, rU2) and the random element ri of the latest IVC hash are in the proof as they are.
	They are hiding because RecursiveSNARK blinds the commitments of each step (commW and the cross term T) and
	puts a random element into the IVC hash of each step (see nova.hpp). Two proofs made from the same IVC proof share them (they are linkable).
	The verifier recomputes the IVC hash, replays the foldings, derandomizes and verifies the two SNARKs. The proof size is O(log |F|).
*/
#include <mzkp/nova.hpp>
#include <mzkp/spartan/snark.hpp>
#include <mzkp/spartan/ppsnark.hpp>
#include <mzkp/spartan/hyperkzg.hpp>

namespace mzkp {

/*
	S1, S2: the SNARKs of the primary / secondary relaxed R1CS (RelaxedR1CSSNARK<E, EE> or PreprocessedR1CSSNARK<E, EE>)
*/
template<class E1, class E2, class S1 = RelaxedR1CSSNARK<E1>, class S2 = RelaxedR1CSSNARK<E2> >
struct CompressedSNARKT {
	typedef typename E1::Scalar F1;
	typedef typename E2::Scalar F2;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef PublicParamsT<E1, E2> PP;
	typedef RecursiveSNARKT<E1, E2> RS;
	typedef typename RS::NIFS1 NIFS1;
	typedef NIFSRelaxed<E1, ROScalar<E1> > NIFSRelaxed1;
	typedef NIFSRelaxed<E2> NIFSRelaxed2;

	struct ProverKey {
		typename S1::ProverKey pk1;
		typename S2::ProverKey pk2;
	};
	struct VerifierKey {
		typename S1::VerifierKey vk1;
		typename S2::VerifierKey vk2;
	};

	// the proof
	RelaxedR1CSInstance<E1> rU1; // the running primary instance of the IVC proof
	R1CSInstance<E1> lu1; // the latest primary instance
	G1 T1; // the proof of folding lu1 into rU1
	RelaxedR1CSInstance<E1> lur1; // the random relaxed instance
	G1 Tn1; // the proof of folding lur1
	RelaxedR1CSInstance<E2> rU2; // the running EC instance
	RelaxedR1CSInstance<E2> lur2;
	G2 Tn2;
	F1 blindW1, blindE1; // the blinding factors taken out of the folded primary witness
	F2 blindW2, blindE2;
	typename S1::Proof snark1;
	typename S2::Proof snark2;
	std::vector<F1> zn;
	F1 ri; // the random element of the IVC hash lu1.X[0]

	CompressedSNARKT() { ri.clear(); }
	static bool setup(ProverKey& pk, VerifierKey& vk, const PP& pp)
	{
		if (!S1::setup(pk.pk1, vk.vk1, pp.ck1, pp.shape1)) return false;
		if (!S2::setup(pk.pk2, vk.vk2, pp.ck2, pp.shape2)) return false;
		return true;
	}
	/*
		make the keys from those of the compressed SNARK whose primary SNARK differs only in the evaluation argument
		(e.g. CompressedSNARKPPc2::convertKeys(pk2, vk2, pk, vk, pp) with the keys of CompressedSNARKPP).
		pkFrom, vkFrom are moved and become unusable. If it returns false, nothing is changed.
	*/
	template<class PK, class VK>
	static bool convertKeys(ProverKey& pk, VerifierKey& vk, PK& pkFrom, VK& vkFrom, const PP& pp)
	{
		if (!S1::convertKeys(pk.pk1, vk.vk1, pkFrom.pk1, vkFrom.vk1, pp.ck1)) return false;
		pk.pk2 = std::move(pkFrom.pk2);
		vk.vk2 = std::move(vkFrom.vk2);
		return true;
	}
	/*
		the part of prove which does not depend on the IVC proof (the random relaxed pairs of both curves).
		precompute() can be called while the IVC steps are running, and prove(..., &pre) uses it and clears it (a pair is used only once).
		prove with pre = null or with a used pre samples the pairs by itself.
		Precomputed can not be copied (see RandomRelaxedPair). It can be moved, and then the source is not ready.
	*/
	struct Precomputed {
		RandomRelaxedPair<E1> pair1;
		RandomRelaxedPair<E2> pair2;
		F1 digest1; // of the public parameters
		F2 digest2;
		bool isReady() const { return pair1.ready && pair2.ready; }
		void clear()
		{
			pair1.clear();
			pair2.clear();
		}
	};
	static bool precompute(Precomputed& pre, const PP& pp)
	{
		pre.digest1 = pp.digest1;
		pre.digest2 = pp.digest2;
		if (pre.pair1.make(pp.shape1, pp.ck1) && pre.pair2.make(pp.shape2, pp.ck2)) return true;
		pre.clear();
		return false;
	}
	/*
		prove from the IVC proof rs (rs must be verifiable; it is not checked here)
	*/
	bool prove(const PP& pp, const ProverKey& pk, const RS& rs, Precomputed *pre = 0)
	{
		if (rs.i == 0) return false;
		// ready pairs for other parameters are a misuse
		if (pre && (pre->pair1.ready || pre->pair2.ready) && (pre->digest1 != pp.digest1 || pre->digest2 != pp.digest2)) return false;
		// 1. fold the latest primary pair
		rU1 = rs.rU1;
		lu1 = rs.lu1;
		/*
			Az, Bz, Cz are linear in z, so they are computed once for each pair (the running one, the latest one and the random one),
			those of the folded pairs are their linear combinations and the SNARKs take them (abc1, abc2).
			(Un1, Wn1) is the folded pair of step 1 and then that of step 2 (folded in place).
			Those of the running pairs are taken from the cache of rs if it has them (rs.rABC1, rs.rABC2;
			the caller guarantees that they are those of the running pairs: see RecursiveSNARKT::clearCache).
		*/
		R1CSProducts<F1> abc1;
		if (rs.rABC1.isSize(pp.shape1.numCons)) abc1 = rs.rABC1;
		RelaxedR1CSInstance<E1> Un1;
		RelaxedR1CSWitness<E1> Wn1;
		{
			R1CSProducts<F1> abcL;
			F1 rT;
			rT.setByCSPRNG();
			if (!NIFS1::prove(T1, Un1, Wn1, pp.ck1, pp.digest1, pp.shape1, rs.rU1, rs.rW1, rs.lu1, rs.lw1, rT, &abc1, &abcL)) return false;
		}
		// 2. fold random relaxed pairs
		{
			RelaxedR1CSWitness<E1> lwr1;
			R1CSProducts<F1> abcR; // empty if the pair is a precomputed one (then it is computed by the folding)
			if (!(pre && pre->pair1.take(lur1, lwr1, pp.shape1))) {
				if (!R1CS<E1>::sampleRandomInstanceWitness(lur1, lwr1, pp.shape1, pp.ck1, &abcR)) return false;
			}
			F1 rT;
			rT.setByCSPRNG();
			if (!NIFSRelaxed1::prove(Tn1, Un1, Wn1, pp.ck1, pp.digest1, pp.shape1, Un1, Wn1, lur1, lwr1, rT, &abc1, &abcR)) return false;
		}
		rU2 = rs.rU2;
		R1CSProducts<F2> abc2;
		if (rs.rABC2.isSize(pp.shape2.numCons)) abc2 = rs.rABC2;
		RelaxedR1CSInstance<E2> Un2;
		RelaxedR1CSWitness<E2> Wn2;
		{
			RelaxedR1CSWitness<E2> lwr2;
			R1CSProducts<F2> abcR;
			if (!(pre && pre->pair2.take(lur2, lwr2, pp.shape2))) {
				if (!R1CS<E2>::sampleRandomInstanceWitness(lur2, lwr2, pp.shape2, pp.ck2, &abcR)) return false;
			}
			F2 rT;
			rT.setByCSPRNG();
			if (!NIFSRelaxed2::prove(Tn2, Un2, Wn2, pp.ck2, pp.digest2, pp.shape2, rs.rU2, rs.rW2, lur2, lwr2, rT, &abc2, &abcR)) return false;
		}
		// 3. derandomize
		Wn1.derandomize(blindW1, blindE1);
		Un1.derandomize(pp.ck1.h, blindW1, blindE1);
		Wn2.derandomize(blindW2, blindE2);
		Un2.derandomize(pp.ck2.h, blindW2, blindE2);
		// 4. the SNARKs
		if (!S1::prove(snark1, pp.ck1, pk.pk1, pp.shape1, Un1, Wn1, &abc1)) return false;
		if (!S2::prove(snark2, pp.ck2, pk.pk2, pp.shape2, Un2, Wn2, &abc2)) return false;
		zn = rs.zi;
		ri = rs.ri;
		return true;
	}
	/*
		verify the proof of numSteps steps from z0 and output z_numSteps
	*/
	bool verify(std::vector<F1>& zOut, const VerifierKey& vk, const PP& pp, uint64_t numSteps, const std::vector<F1>& z0) const
	{
		if (numSteps == 0 || z0.size() != pp.arity || zn.size() != pp.arity) return false;
		if (lu1.X.size() != NUM_IO || rU1.X.size() != NUM_IO || lur1.X.size() != NUM_IO) return false;
		if (rU2.X.size() != PP::Circuit2::NUM_IO || lur2.X.size() != PP::Circuit2::NUM_IO) return false;
		// the IVC hash
		F1 h;
		if (!ivcHash<E1, E2>(h, pp.digest1, numSteps, z0, zn, rU1, rU2, ri)) return false;
		if (lu1.X[0] != h) return false;
		// replay the foldings
		RelaxedR1CSInstance<E1> Uf1, Un1;
		if (!NIFS1::verify(Uf1, pp.digest1, rU1, lu1, T1)) return false;
		if (!NIFSRelaxed1::verify(Un1, pp.digest1, Uf1, lur1, Tn1)) return false;
		RelaxedR1CSInstance<E2> Un2;
		if (!NIFSRelaxed2::verify(Un2, pp.digest2, rU2, lur2, Tn2)) return false;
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
		return rU1 == rhs.rU1 && lu1 == rhs.lu1 && T1 == rhs.T1 && lur1 == rhs.lur1 && Tn1 == rhs.Tn1 && rU2 == rhs.rU2 && lur2 == rhs.lur2 && Tn2 == rhs.Tn2
			&& blindW1 == rhs.blindW1 && blindE1 == rhs.blindE1 && blindW2 == rhs.blindW2 && blindE2 == rhs.blindE2
			&& snark1 == rhs.snark1 && snark2 == rhs.snark2 && zn == rhs.zn && ri == rhs.ri;
	}
	static constexpr uint32_t MAGIC = 0x7363766e; // "nvcs"
	static constexpr uint32_t VERSION = 1;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		rU1.save(w);
		lu1.save(w);
		w.writeElem(T1);
		lur1.save(w);
		w.writeElem(Tn1);
		rU2.save(w);
		lur2.save(w);
		w.writeElem(Tn2);
		w.writeElem(blindW1);
		w.writeElem(blindE1);
		w.writeElem(blindW2);
		w.writeElem(blindE2);
		snark1.save(w);
		snark2.save(w);
		w.writeVec(zn);
		w.writeElem(ri);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	bool deserialize(const void *buf, size_t bufSize)
	{
		CompressedSNARKT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		t.rU1.load(r);
		t.lu1.load(r);
		r.readElem(t.T1);
		t.lur1.load(r);
		r.readElem(t.Tn1);
		t.rU2.load(r);
		t.lur2.load(r);
		r.readElem(t.Tn2);
		r.readElem(t.blindW1);
		r.readElem(t.blindE1);
		r.readElem(t.blindW2);
		r.readElem(t.blindE2);
		t.snark1.load(r);
		t.snark2.load(r);
		r.readVec(t.zn);
		r.readElem(t.ri);
		if (!r.isEnd()) return false;
		*this = std::move(t);
		return true;
	}
};

// Pedersen + IPA on both curves
typedef CompressedSNARKT<BnEngine, GrumpkinEngine> CompressedSNARK;
// HyperKZG on the BN254 side (the primary commitment key must be a KZG key: PublicParams::setupKZG), IPA on the Grumpkin side
typedef CompressedSNARKT<BnEngine, GrumpkinEngine, RelaxedR1CSSNARK<BnEngine, HyperKZGc1<BnEngine> >, RelaxedR1CSSNARK<GrumpkinEngine> > CompressedSNARKKZGc1;
typedef CompressedSNARKKZGc1 CompressedSNARKKZG;
// the preprocessing SNARK with HyperKZG on the BN254 side (PublicParams::setupKZG with preprocessing = true), IPA on the Grumpkin side
typedef CompressedSNARKT<BnEngine, GrumpkinEngine, PreprocessedR1CSSNARK<BnEngine, HyperKZGc1<BnEngine> >, RelaxedR1CSSNARK<GrumpkinEngine> > CompressedSNARKPPc1;
typedef CompressedSNARKPPc1 CompressedSNARKPP;
// the same with HyperKZGc2 (the opening by two commitments). HyperKZGc1 (one commitment) is the default
typedef CompressedSNARKT<BnEngine, GrumpkinEngine, RelaxedR1CSSNARK<BnEngine, HyperKZGc2<BnEngine> >, RelaxedR1CSSNARK<GrumpkinEngine> > CompressedSNARKKZGc2;
typedef CompressedSNARKT<BnEngine, GrumpkinEngine, PreprocessedR1CSSNARK<BnEngine, HyperKZGc2<BnEngine> >, RelaxedR1CSSNARK<GrumpkinEngine> > CompressedSNARKPPc2;

} // mzkp
