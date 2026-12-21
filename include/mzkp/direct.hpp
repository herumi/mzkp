#pragma once
/**
	@file
	@brief DirectSNARK: a zero-knowledge SNARK of one R1CS circuit (without IVC) by the random folding and Spartan
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The construction follows the DirectSNARK of microsoft/Nova (src/spartan/direct.rs):
	1. the prover synthesizes the circuit, commits the witness W with a random blinding factor (the strict instance u = (Com(W), X)),
	2. folds a uniformly random satisfying relaxed pair into (u, w) by NIFSRelaxed: the folded witness is uniformly random (zero knowledge),
	   (the challenge is made by SHA-256 (ROTranscript) because no circuit verifies this folding; the cost of Poseidon is linear in the number of the public inputs)
	3. takes out the blinding factors of the folded witness and derandomizes the instance,
	4. proves the derandomized relaxed pair by the SNARK S (RelaxedR1CSSNARK or PreprocessedR1CSSNARK).
	The verifier replays the folding from the public input X, derandomizes and verifies the SNARK.
	The proof is Com(W), the random instance, the cross term, the two blinding factors and the SNARK proof.

	The public inputs X_r of the random pair are zero and they are not a part of the proof (microsoft/Nova takes random ones),
	so the size of the proof does not depend on the number of the public inputs.
	- soundness: the verifier never checked that X_r is random, so a prover of the original scheme can take X_r = 0;
	  the verifier here is that of the original scheme with X_r = 0, and an accepted proof here is accepted there.
	- zero knowledge: X_r hides nothing. X, X_r and the challenge r are public, so is the folded X + r X_r.
	  The SNARK depends only on the folded pair (W + r W_r, E'), where W + r W_r is uniform because W_r is, and E' is determined by (W + r W_r, 1 + r u_r, X).
*/
#include <mzkp/cs.hpp>
#include <mzkp/nifs.hpp>
#include <mzkp/kzg.hpp>
#include <mzkp/spartan/snark.hpp>
#include <mzkp/spartan/ppsnark.hpp>
#include <mzkp/spartan/hyperkzg.hpp>
#include <mzkp/spartan/zksnark.hpp>
#include <mzkp/spartan/linear.hpp>

namespace mzkp {

namespace local {

// the KZG commitment key is only for BN254 (G1)
template<class G>
inline bool setupKeyFromSRS(CommitmentKey<G>&, const KZGSRS&, size_t, std::string_view) { return false; }
inline bool setupKeyFromSRS(CommitmentKey<mcl::G1>& ck, const KZGSRS& srs, size_t n, std::string_view label)
{
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	return ck.setupFromSRS(srs.tauG1, g2, n, label);
}

} // mzkp::local

/*
	a circuit for DirectSNARK: synthesize allocates the public inputs by cs.allocInput / cs.allocInputLin (in the order of X)
	and the private witness by cs.alloc / cs.allocLin.
	It is called with recordShape = true at setup (the values of the circuit object may be dummy) and with recordShape = false at prove,
	so the constraints must not depend on the values.
*/
template<class F>
struct Circuit {
	virtual ~Circuit() {}
	virtual bool synthesize(ConstraintSystem<F>& cs) const = 0;
};

/*
	the public parameters of DirectSNARK: the shape of the circuit, the commitment key and the digest
*/
template<class E>
struct DirectPublicParamsT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;

	R1CSShape<F> shape; // unpadded
	CommitmentKey<G> ck;
	uint8_t digest[32]; // HASH_BIT bits
	F digestF;
	/*
		0: the key of setup / setupKZG (keySize(false) generators or more)
		otherwise: the key of setupRows(rowBits), which has only rowKeySize(rowBits) generators
		It is kept by serialize / deserialize.
	*/
	uint32_t rowBits = 0;

	/*
		setup from the circuit with the Pedersen commitment key
		preprocessing = true: the key has sparkSize() generators for PreprocessedR1CSSNARK
	*/
	bool setup(const Circuit<F>& c, bool preprocessing = false) { return setupInternal(c, 0, preprocessing); }
	/*
		setup with the KZG SRS (BN254 only): the commitments become KZG commitments for HyperKZG
		srs.size() must be at least keySize(preprocessing)
	*/
	bool setupKZG(const Circuit<F>& c, const KZGSRS& srs, bool preprocessing = false) { return setupInternal(c, &srs, preprocessing); }
	/*
		setup from an R1CS shape made outside (e.g. loaded from a Circom .r1cs file by mzkp/circom.hpp)
		The witness is given to DirectSNARKT::prove(pp, pk, W, X).
	*/
	bool setup(const R1CSShape<F>& s, bool preprocessing = false)
	{
		shape = s;
		return setupKey(0, preprocessing);
	}
	bool setupKZG(const R1CSShape<F>& s, const KZGSRS& srs, bool preprocessing = false)
	{
		shape = s;
		return setupKey(&srs, preprocessing);
	}
	/*
		setup for DirectSNARKZT with rowBits or more: the Pedersen key has only the generators of a row (2^-rowBits of the padded number of variables).
		The other SNARKs can not use these parameters.
		rowBits must be positive and 2^rowBits must be less than the padded number of variables.
	*/
	bool setupRows(const Circuit<F>& c, size_t rowBits)
	{
		ConstraintSystem<F> cs(true);
		cs.checkSat = false; // the values may be dummy
		if (!c.synthesize(cs)) return false;
		if (!cs.getShape(shape)) return false;
		return setupRowsKey(rowBits);
	}
	bool setupRows(const R1CSShape<F>& s, size_t rowBits)
	{
		shape = s;
		return setupRowsKey(rowBits);
	}
	bool isKZG() const { return ck.isKZG(); }
	// the number of generators of the commitment key (the padded size, or sparkSize() if preprocessing)
	size_t keySize(bool preprocessing) const
	{
		return preprocessing ? shape.paddedSparkSize() : shape.paddedNumCons();
	}
	// the number of generators of the commitment key of setupRows(rowBits) (0 if rowBits is invalid for the shape)
	size_t rowKeySize(size_t rowBits) const
	{
		const size_t numVarsP = local::nextPow2(shape.numVars);
		if (rowBits == 0 || rowBits >= sizeof(size_t) * 8 || (size_t(1) << rowBits) >= numVarsP) return 0;
		const size_t C = numVarsP >> rowBits;
		return C < 4 ? 4 : C;
	}
	uint32_t numCons() const { return shape.numCons; }
	uint32_t numVars() const { return shape.numVars; }
	uint32_t numIO() const { return shape.numIO; }
private:
	bool setupInternal(const Circuit<F>& c, const KZGSRS *srs, bool preprocessing)
	{
		ConstraintSystem<F> cs(true);
		cs.checkSat = false; // the values may be dummy
		if (!c.synthesize(cs)) return false;
		if (!cs.getShape(shape)) return false;
		return setupKey(srs, preprocessing);
	}
	// make the commitment key and the digest for shape
	bool setupKey(const KZGSRS *srs, bool preprocessing)
	{
		if (shape.numCons == 0 || shape.numVars == 0 || !shape.canPad()) return false;
		if (shape.numIO + 1 > local::nextPow2(shape.numVars)) return false; // (u, X) must fit in the second half of z (Spartan)
		const size_t n = keySize(preprocessing);
		if (srs) {
			if (!local::setupKeyFromSRS(ck, *srs, n, "mzkp.direct.ck")) return false;
		} else {
			if (!ck.setup("mzkp.direct.ck", n)) return false;
		}
		rowBits = 0;
		computeDigest();
		return true;
	}
	bool setupRowsKey(size_t rowBits)
	{
		if (shape.numCons == 0 || shape.numVars == 0 || !shape.canPad()) return false;
		if (shape.numIO + 1 > local::nextPow2(shape.numVars)) return false;
		const size_t n = rowKeySize(rowBits);
		if (n == 0) return false;
		if (!ck.setup("mzkp.direct.ck", n)) return false;
		this->rowBits = uint32_t(rowBits);
		computeDigest();
		return true;
	}
public:
	void computeDigest()
	{
		cybozu::Sha256 h;
		h.update("mzkp.direct", 11);
		shape.update(h);
		ck.update(h);
		// the way of the setup (rowBits is in the serialized header)
		h.update(&rowBits, sizeof(rowBits));
		uint8_t md[32];
		h.digest(md, sizeof(md), 0, 0);
		memcpy(digest, md, 32);
		digest[31] &= HASH_TOP_MASK;
		bool b;
		digestF.setArray(&b, digest, 32);
		assert(b); (void)b;
	}
	bool operator==(const DirectPublicParamsT& rhs) const
	{
		return shape == rhs.shape && ck == rhs.ck && rowBits == rhs.rowBits && memcmp(digest, rhs.digest, 32) == 0;
	}
	static constexpr uint32_t MAGIC = 0x7070646e; // "ndpp"
	/*
		VERSION: the parameters of setup / setupKZG (the format is not changed)
		VERSION_ROWS: those of setupRows, which have rowBits after the version
	*/
	static constexpr uint32_t VERSION = 1;
	static constexpr uint32_t VERSION_ROWS = 2;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		if (rowBits == 0) {
			w.writeU32(VERSION);
		} else {
			w.writeU32(VERSION_ROWS);
			w.writeU32(rowBits);
		}
		shape.save(w);
		ck.save(w);
		w.write(digest, 32);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	bool deserialize(const void *buf, size_t bufSize)
	{
		DirectPublicParamsT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		const uint32_t ver = r.readU32();
		if (ver == VERSION_ROWS) {
			t.rowBits = r.readU32();
			if (t.rowBits == 0) return false;
		} else if (ver != VERSION) {
			return false;
		}
		t.shape.load(r);
		t.ck.load(r);
		uint8_t d[32];
		r.read(d, 32);
		if (!r.isEnd()) return false;
		if (t.shape.numCons == 0 || t.shape.numVars == 0 || !t.shape.canPad()) return false;
		if (t.shape.numIO + 1 > local::nextPow2(t.shape.numVars)) return false;
		// the length of the key is that of the way of the setup
		if (t.rowBits == 0) {
			if (t.ck.size() < t.keySize(false)) return false;
		} else {
			const size_t n = t.rowKeySize(t.rowBits);
			if (n == 0 || t.ck.size() < n) return false;
		}
		t.computeDigest();
		if (memcmp(d, t.digest, 32) != 0) return false;
		*this = std::move(t);
		return true;
	}
};

/*
	S: the SNARK of the relaxed R1CS (RelaxedR1CSSNARK<E, EE> or PreprocessedR1CSSNARK<E, EE>)
*/
template<class E, class S = RelaxedR1CSSNARK<E> >
struct DirectSNARKT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DirectPublicParamsT<E> PP;
	typedef NIFSRelaxed<E, ROTranscript<E> > NIFS;

	struct ProverKey {
		typename S::ProverKey pk;
	};
	struct VerifierKey {
		typename S::VerifierKey vk;
	};

	// the proof
	G commW; // the commitment of the witness (blinded)
	RelaxedR1CSInstance<E> Ur; // the random relaxed instance (Ur.X is empty: X_r = 0)
	G T; // the cross term of folding Ur into (commW, X)
	F blindW, blindE; // the blinding factors taken out of the folded witness
	typename S::Proof snark;

	static bool setup(ProverKey& pk, VerifierKey& vk, const PP& pp)
	{
		return S::setup(pk.pk, vk.vk, pp.ck, pp.shape);
	}
	// make the keys from those of the DirectSNARK whose SNARK differs only in the evaluation argument (see CompressedSNARKT::convertKeys)
	template<class PK, class VK>
	static bool convertKeys(ProverKey& pk, VerifierKey& vk, PK& pkFrom, VK& vkFrom, const PP& pp)
	{
		return S::convertKeys(pk.pk, vk.vk, pkFrom.pk, vkFrom.vk, pp.ck);
	}
	/*
		the part of prove which does not depend on the witness (the random relaxed pair: two MSMs of the size of the circuit).
		precompute() can be called before the witness is known, and prove(..., &pre) uses it and clears it (a pair is used only once).
		prove with pre = null or with a used pre samples the pair by itself.
		Precomputed can not be copied (see RandomRelaxedPair). It can be moved, and then the source is not ready.
	*/
	struct Precomputed {
		RandomRelaxedPair<E> pair;
		uint8_t digest[32]; // of the public parameters
		bool isReady() const { return pair.ready; }
		void clear() { pair.clear(); }
	};
	static bool precompute(Precomputed& pre, const PP& pp)
	{
		memcpy(pre.digest, pp.digest, 32);
		return pre.pair.make(pp.shape, pp.ck, true);
	}
	/*
		prove: the circuit c holds the values of the public inputs and the private witness
		X (optional) receives the public inputs
	*/
	bool prove(const PP& pp, const ProverKey& pk, const Circuit<F>& c, std::vector<F> *X = 0, Precomputed *pre = 0)
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		R1CSInstance<E> u;
		R1CSWitness<E> w;
		// Az, Bz and Cz of the witness are taken from the synthesis
		R1CSProducts<F> abc;
		{
			ConstraintSystem<F> cs(false);
			abc.reserve(pp.shape.numCons);
			cs.rec = &abc;
			if (!c.synthesize(cs)) return false;
			if (!cs.ok) return false;
			if (cs.numCons() != pp.shape.numCons || cs.numVars() != pp.shape.numVars || cs.numIO() != pp.shape.numIO) return false;
			cs.getWitness(w.W, u.X);
		}
		if (X) *X = u.X;
		return proveStrict(pp, pk, u, w, pre, &abc);
	}
	/*
		prove with the witness W[numVars] and the public inputs X[numIO] of pp.shape (for a shape made outside)
		return false if (W, X) does not satisfy the shape
		rW (optional): the blinding factor of commW, which must be uniformly random and used only once.
		It is for a caller who needs commW = Com(W, rW) before the shape is fixed.
	*/
	bool prove(const PP& pp, const ProverKey& pk, const std::vector<F>& W, const std::vector<F>& X, Precomputed *pre = 0, const F *rW = 0)
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		if (W.size() != pp.shape.numVars || X.size() != pp.shape.numIO) return false;
		// Az, Bz, Cz of the witness are kept for the next steps
		R1CSProducts<F> abc;
		if (!pp.shape.isSatZ(W.data(), F(1), X.data(), 0, &abc)) return false;
		R1CSInstance<E> u;
		R1CSWitness<E> w;
		local::poolCopy(w.W, W);
		u.X = X;
		return proveStrict(pp, pk, u, w, pre, &abc, rW);
	}
private:
	/*
		u.X and w.W are set (w.W is moved out)
		abc (optional): Az, Bz, Cz of (w.W, 1, u.X)
		Az, Bz, Cz are linear in z, so they are computed once for the witness and once for the random pair,
		and those of the folded pair are their linear combination.
	*/
	bool proveStrict(const PP& pp, const ProverKey& pk, R1CSInstance<E>& u, R1CSWitness<E>& w, Precomputed *pre, R1CSProducts<F> *abc = 0, const F *rW = 0)
	{
		R1CSProducts<F> abcTmp, abcR;
		if (abc == 0) abc = &abcTmp;
		// a ready pair for other parameters is a misuse
		if (pre && pre->isReady() && memcmp(pre->digest, pp.digest, 32) != 0) return false;
		// 1. the strict pair
		if (rW) {
			w.rW = *rW;
		} else {
			w.rW.setByCSPRNG();
		}
		if (!w.commit(u.commW, pp.ck)) return false;
		commW = u.commW;
		RelaxedR1CSInstance<E> U1;
		RelaxedR1CSWitness<E> W1;
		U1.setFromR1CS(u);
		W1.setFromR1CS(pp.shape, std::move(w));
		// 2. fold a random relaxed pair (in place: (U1, W1) becomes the folded pair)
		{
			RelaxedR1CSWitness<E> Wr;
			if (pre && pre->isReady()) {
				// a pair with nonzero X (not made by precompute) is a misuse
				const std::vector<F>& Xr = pre->pair.U.X;
				for (size_t i = 0; i < Xr.size(); i++) {
					if (!Xr[i].isZero()) return false;
				}
			}
			if (!(pre && pre->pair.take(Ur, Wr, pp.shape))) {
				if (!R1CS<E>::sampleRandomInstanceWitness(Ur, Wr, pp.shape, pp.ck, &abcR, true)) return false;
			}
			F rT;
			rT.setByCSPRNG();
			if (!NIFS::prove(T, U1, W1, pp.ck, pp.digestF, pp.shape, U1, W1, Ur, Wr, rT, abc, &abcR)) return false;
			Ur.X.clear(); // zero, not a part of the proof
		}
		// 3. derandomize
		W1.derandomize(blindW, blindE);
		U1.derandomize(pp.ck.h, blindW, blindE);
		// 4. the SNARK
		return S::prove(snark, pp.ck, pk.pk, pp.shape, U1, W1, abc);
	}
public:
	// verify the proof with the public inputs X
	bool verify(const VerifierKey& vk, const PP& pp, const std::vector<F>& X) const
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		if (X.size() != pp.shape.numIO || !Ur.X.empty()) return false;
		if (!commW.isValid() || !Ur.commW.isValid() || !Ur.commE.isValid() || !T.isValid()) return false;
		RelaxedR1CSInstance<E> U1;
		{
			R1CSInstance<E> u;
			u.commW = commW;
			u.X = X;
			U1.setFromR1CS(u);
		}
		RelaxedR1CSInstance<E> Un;
		{
			// the random instance with X_r = 0
			RelaxedR1CSInstance<E> Uz = Ur;
			F zero;
			zero.clear();
			Uz.X.assign(pp.shape.numIO, zero);
			if (!NIFS::verify(Un, pp.digestF, U1, Uz, T)) return false;
		}
		Un.derandomize(pp.ck.h, blindW, blindE);
		return S::verify(snark, vk.vk, pp.ck, Un);
	}
	bool operator==(const DirectSNARKT& rhs) const
	{
		return commW == rhs.commW && Ur == rhs.Ur && T == rhs.T && blindW == rhs.blindW && blindE == rhs.blindE && snark == rhs.snark;
	}
	static constexpr uint32_t MAGIC = 0x7364766e; // "nvds"
	static constexpr uint32_t VERSION = 1;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeElem(commW);
		// Ur without X
		w.writeElem(Ur.commW);
		w.writeElem(Ur.commE);
		w.writeElem(Ur.u);
		w.writeElem(T);
		w.writeElem(blindW);
		w.writeElem(blindE);
		snark.save(w);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	bool deserialize(const void *buf, size_t bufSize)
	{
		DirectSNARKT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		r.readElem(t.commW);
		r.readElem(t.Ur.commW);
		r.readElem(t.Ur.commE);
		r.readElem(t.Ur.u);
		r.readElem(t.T);
		r.readElem(t.blindW);
		r.readElem(t.blindE);
		t.snark.load(r);
		if (!r.isEnd()) return false;
		*this = std::move(t);
		return true;
	}
};

/*
	DirectSNARK with ZkR1CSSNARK (spartan/zksnark.hpp): the witness is not folded with a random pair of the size of the circuit.
	The statement, the public parameters and the keys are those of DirectSNARKT<E, RelaxedR1CSSNARK<E, EE> >.
	The proof is larger by the folded messages of the sum-checks.
*/
template<class E, class EE = IPA<typename E::Point> >
struct DirectSNARKZT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DirectPublicParamsT<E> PP;
	typedef ZkR1CSSNARK<E, EE> S;

	struct ProverKey {
		typename S::ProverKey pk;
	};
	struct VerifierKey {
		typename S::VerifierKey vk;
	};

	// the proof
	std::vector<G> commW; // the commitments of the rows of the witness (blinded), 2^rowBits points
	typename S::Proof snark;

	/*
		rowBits: the witness is committed by 2^rowBits rows (see spartan/zksnark.hpp). 0 is one commitment.
		pp of setup has enough generators for any rowBits, and that of setupRows(c, rowBits) has those for rowBits or more.
	*/
	static bool setup(ProverKey& pk, VerifierKey& vk, const PP& pp, size_t rowBits = 0)
	{
		return S::setup(pk.pk, vk.vk, pp.ck, pp.shape, rowBits);
	}
	// prove: the circuit c holds the values of the public inputs and the private witness. X (optional) receives the public inputs
	bool prove(const PP& pp, const ProverKey& pk, const Circuit<F>& c, std::vector<F> *X = 0)
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		R1CSInstance<E> u;
		R1CSWitness<E> w;
		// Az, Bz and Cz are taken from the synthesis (the buffers have the padded size, so that the prover does not reallocate them)
		R1CSProducts<F> abc;
		{
			ConstraintSystem<F> cs(false);
			abc.reserve(pk.pk.S.numCons);
			cs.rec = &abc;
			if (!c.synthesize(cs)) return false;
			if (!cs.ok) return false;
			if (cs.numCons() != pp.shape.numCons || cs.numVars() != pp.shape.numVars || cs.numIO() != pp.shape.numIO) return false;
			cs.getWitness(w.W, u.X);
		}
		if (X) *X = u.X;
		return proveStrict(pp, pk, w.W, u.X, 0, &abc);
	}
	/*
		prove with the witness W[numVars] and the public inputs X[numIO] of pp.shape
		return false if (W, X) does not satisfy the shape
		rW (optional): the blinding factors of commW (2^rowBits elements), which must be uniformly random and used only once
	*/
	bool prove(const PP& pp, const ProverKey& pk, const std::vector<F>& W, const std::vector<F>& X, const std::vector<F> *rW = 0)
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		if (W.size() != pp.shape.numVars || X.size() != pp.shape.numIO) return false;
		return proveStrict(pp, pk, W, X, rW);
	}
private:
	bool proveStrict(const PP& pp, const ProverKey& pk, const std::vector<F>& W, const std::vector<F>& X, const std::vector<F> *rW, R1CSProducts<F> *abc = 0)
	{
		const size_t numRows = size_t(1) << pk.pk.rowBits;
		std::vector<F> r;
		if (rW) {
			if (rW->size() != numRows) return false;
			r = *rW;
		} else {
			r.resize(numRows);
			for (size_t i = 0; i < numRows; i++) r[i].setByCSPRNG();
		}
		if (!S::commitRows(commW, pp.ck, W, pk.pk.S.numVars, pk.pk.rowBits, r)) return false;
		return S::prove(snark, pp.ck, pk.pk, pp.shape, commW, X, W, r, abc);
	}
public:
	// verify the proof with the public inputs X
	bool verify(const VerifierKey& vk, const PP& pp, const std::vector<F>& X) const
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		return S::verify(snark, vk.vk, pp.ck, commW, X);
	}
	bool operator==(const DirectSNARKZT& rhs) const { return commW == rhs.commW && snark == rhs.snark; }
	static constexpr uint32_t MAGIC = 0x7a64766e; // "nvdz"
	static constexpr uint32_t VERSION = 1;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeVec(commW);
		snark.save(w);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	bool deserialize(const void *buf, size_t bufSize)
	{
		DirectSNARKZT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		r.readVec(t.commW);
		t.snark.load(r);
		if (!r.isEnd()) return false;
		*this = std::move(t);
		return true;
	}
};

typedef DirectPublicParamsT<BnEngine> DirectPublicParams;
// Pedersen + IPA (no trusted setup)
typedef DirectSNARKT<BnEngine> DirectSNARK;
// HyperKZG (DirectPublicParams::setupKZG). c1 (the default): the opening by one commitment
typedef DirectSNARKT<BnEngine, RelaxedR1CSSNARK<BnEngine, HyperKZGc1<BnEngine> > > DirectSNARKKZGc1;
typedef DirectSNARKKZGc1 DirectSNARKKZG;
// the preprocessing SNARK with HyperKZG (DirectPublicParams::setupKZG(c, srs, true))
typedef DirectSNARKT<BnEngine, PreprocessedR1CSSNARK<BnEngine, HyperKZGc1<BnEngine> > > DirectSNARKPPc1;
typedef DirectSNARKPPc1 DirectSNARKPP;
// the same with HyperKZGc2 (the opening by two commitments: the prover has one more MSM, the verifier has one Miller loop less)
typedef DirectSNARKT<BnEngine, RelaxedR1CSSNARK<BnEngine, HyperKZGc2<BnEngine> > > DirectSNARKKZGc2;
typedef DirectSNARKT<BnEngine, PreprocessedR1CSSNARK<BnEngine, HyperKZGc2<BnEngine> > > DirectSNARKPPc2;
// ZkR1CSSNARK: the sum-checks run on the original witness (Pedersen + IPA, and HyperKZG)
typedef DirectSNARKZT<BnEngine> DirectSNARKZ;
typedef DirectSNARKZT<BnEngine, HyperKZGc1<BnEngine> > DirectSNARKZKZG;
/*
	the linear-size opening (spartan/linear.hpp): the proof has 2^(numVarsLog - rowBits) more scalars and the prover does not run the IPA.
	Use it with rowBits about the half of numVarsLog (rowBits = 0 sends a vector as long as the witness).
*/
typedef DirectSNARKZT<BnEngine, LinearEE<BnEngine::Point> > DirectSNARKZL;

} // mzkp
