#pragma once
/**
	@file
	@brief Nova IVC : the augmented circuit, PublicParams and RecursiveSNARK on the BN254 / Grumpkin cycle
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The construction follows microsoft/Nova (the two-chain IVC of Nguyen, Boneh and Setty, ePrint 2023/969) :
	- the primary circuit over E1::Scalar runs the step circuit F and verifies the folding of the secondary instances (points of E2 whose coordinates are in E1::Scalar),
	- the secondary circuit over E2::Scalar runs a trivial step and verifies the folding of the primary instances,
	- the public IO of each circuit is (the hash output of the other circuit, the hash of (params, i + 1, z0, z_{i+1}, U_{i+1})),
	- the IVC proof is (U_primary, W_primary), (U_secondary, W_secondary), (u_secondary, w_secondary).
	The hashes are Poseidon truncated to HASH_BITS bits so that they fit in both fields.
*/
#include <mnova/gadget.hpp>
#include <mnova/kzg.hpp>
#include <stdint.h>
#include <utility>

namespace mnova {

static const size_t HASH_BITS = 250;
static const size_t NUM_IO = 2;

/*
	the step function F of the IVC : z_{i+1} = F(z_i)
	synthesize writes the constraints of one step to cs and the output zOut[0..arity) (linear combinations with values).
	It is called with recordShape = true at setup (the values are dummy) and with recordShape = false at each step, so the constraints must not depend on the values.
	return false if the step fails (e.g. a value out of range).
*/
template<class F>
struct StepCircuit {
	virtual ~StepCircuit() {}
	virtual size_t arity() const = 0;
	virtual bool synthesize(ConstraintSystem<F>& cs, const Lin<F> *zIn, Lin<F> *zOut) const = 0;
};

// z_{i+1} = z_i
template<class F>
struct TrivialCircuit : StepCircuit<F> {
	size_t arity() const override { return 1; }
	bool synthesize(ConstraintSystem<F>&, const Lin<F> *zIn, Lin<F> *zOut) const override
	{
		zOut[0] = zIn[0];
		return true;
	}
};

namespace local {

// the lowest HASH_BITS bits of h
template<class F>
inline void truncateHash(F& out, const F& h)
{
	uint8_t buf[32];
	toLE32(buf, h);
	setDigest(out, buf); // clears the top 6 bits
}

} // mnova::local

/*
	the IVC hash H(params, i, z0, zi, U) in E::Base (U is an instance of E)
*/
template<class E>
inline void ivcHash(typename E::Base& out, const typename E::Base& params, uint64_t i, const std::vector<typename E::Base>& z0, const std::vector<typename E::Base>& zi, const RelaxedR1CSInstance<E>& U)
{
	typedef typename E::Base B;
	RO<E> ro;
	ro.absorbBase(params);
	B iB;
	bool b;
	iB.setArray(&b, &i, 1);
	assert(b); (void)b;
	ro.absorbBase(iB);
	for (size_t k = 0; k < z0.size(); k++) ro.absorbBase(z0[k]);
	for (size_t k = 0; k < zi.size(); k++) ro.absorbBase(zi[k]);
	ro.absorb(U);
	B h;
	ro.squeeze(h);
	local::truncateHash(out, h);
}

/*
	the augmented circuit over F = E1::Scalar for the instances of E2 (E2::Base = E1::Scalar)
*/
template<class E1, class E2>
struct AugmentedCircuit {
	typedef typename E1::Scalar F;
	typedef typename E2::Point G2;
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	typedef InstanceGadget<E2> IG;
	typedef typename IG::Relaxed Relaxed;
	typedef typename IG::Strict Strict;
	typedef PointGadget<G2> PG;
	typedef typename PG::Point Point;
	typedef LimbsGadget<F> LG;
	typedef typename LG::Limbs Limbs;

	struct Inputs {
		F params; // the digest of the public parameters
		uint64_t i;
		std::vector<F> z0;
		std::vector<F> zi;
		RelaxedR1CSInstance<E2> U; // the running instance of the other circuit
		R1CSInstance<E2> u; // the latest instance of the other circuit
		G2 T; // the proof of the folding of U and u
		// the base case : i = 0, zi = 0, U = default, u = default, T = 0
		void setBase(const F& _params, const std::vector<F>& _z0)
		{
			params = _params;
			i = 0;
			z0 = _z0;
			local::resizeZero(zi, z0.size());
			U.setDefault(NUM_IO);
			u.setDefault(NUM_IO);
			T.clear();
		}
	};

	bool isPrimary;
	const StepCircuit<F> *step;

	AugmentedCircuit(bool _isPrimary, const StepCircuit<F> *_step) : isPrimary(_isPrimary), step(_step) {}

	// the hash H(params, i, z0, zi, U) truncated to HASH_BITS bits (the same as ivcHash<E2>)
	static void hashGadget(CS& cs, L& out, const L& params, const L& i, const std::vector<L>& z0, const std::vector<L>& zi, const Relaxed& U)
	{
		ROGadget<F> ro;
		ro.absorb(params);
		ro.absorb(i);
		for (size_t k = 0; k < z0.size(); k++) ro.absorb(z0[k]);
		for (size_t k = 0; k < zi.size(); k++) ro.absorb(zi[k]);
		IG::absorb(ro, U);
		L h;
		ro.squeeze(cs, h);
		std::vector<L> bits;
		cs.toBitsStrict(bits, h);
		CS::fromBits(out, bits.data(), HASH_BITS);
	}
	/*
		synthesize the augmented circuit
		zNext : the values of z_{i+1}
		The public IO is (u.X[1], H(params, i + 1, z0, z_{i+1}, U_{i+1})).
	*/
	bool synthesize(CS& cs, const Inputs& in, std::vector<F>& zNext) const
	{
		const size_t arity = step->arity();
		if (in.z0.size() != arity || in.zi.size() != arity || in.U.X.size() != NUM_IO || in.u.X.size() != NUM_IO) return false;
		// allocate the witness
		L params = cs.allocLin(in.params);
		F iF;
		{
			bool b;
			iF.setArray(&b, &in.i, 1);
			if (!b) return false;
		}
		L i = cs.allocLin(iF);
		std::vector<L> z0(arity), zi(arity);
		for (size_t k = 0; k < arity; k++) {
			z0[k] = cs.allocLin(in.z0[k]);
			zi[k] = cs.allocLin(in.zi[k]);
		}
		Relaxed U;
		IG::alloc(cs, U, in.U);
		// u : the X are hashes (< 2^HASH_BITS) allocated as field elements
		Point uW;
		PG::alloc(cs, uW, in.u.commW);
		L uX[NUM_IO];
		for (size_t k = 0; k < NUM_IO; k++) {
			F x;
			if (!local::convertField(x, in.u.X[k])) return false;
			uX[k] = cs.allocLin(x);
		}
		Point T;
		PG::alloc(cs, T, in.T);

		// is this the base case ?
		L isBase;
		cs.isZero(isBase, i);

		// the strict instance u with the limbs of X for the folding
		Strict u;
		u.W = uW;
		for (size_t k = 0; k < NUM_IO; k++) LG::fromLin(cs, u.X[k], uX[k]);

		// base case : U_new = default (primary) or u as a relaxed instance (secondary)
		Relaxed UnewBase;
		if (isPrimary) {
			IG::setDefault(UnewBase);
		} else {
			UnewBase.W = u.W;
			PG::setInfinity(UnewBase.E_);
			UnewBase.u.setConst(F(1));
			for (size_t k = 0; k < NUM_IO; k++) UnewBase.X[k] = u.X[k];
		}

		// non-base case : check u.X[0] = H(params, i, z0, zi, U) and fold
		L hashIn;
		hashGadget(cs, hashIn, params, i, z0, zi, U);
		L checkPass;
		cs.isEqual(checkPass, uX[0], hashIn);
		Relaxed Ufold;
		IG::nifsVerify(cs, Ufold, params, U, u, T);
		// isBase or checkPass : (1 - isBase) (1 - checkPass) = 0
		cs.enforce(CS::one() - isBase, CS::one() - checkPass, CS::zero());

		Relaxed Unew;
		IG::select(cs, Unew, isBase, UnewBase, Ufold);

		// i + 1
		L iNew = i + F(1);
		// z_{i+1} = F(isBase ? z0 : zi)
		std::vector<L> zIn(arity), zOut(arity);
		for (size_t k = 0; k < arity; k++) cs.select(zIn[k], isBase, z0[k], zi[k]);
		if (!step->synthesize(cs, zIn.data(), zOut.data())) return false;
		zNext.resize(arity);
		for (size_t k = 0; k < arity; k++) zNext[k] = zOut[k].value;

		// the output hash
		L hashOut;
		hashGadget(cs, hashOut, params, iNew, z0, zOut, Unew);

		// public IO
		L X0 = cs.allocInputLin(uX[1].value);
		cs.assertEqual(X0, uX[1]);
		L X1 = cs.allocInputLin(hashOut.value);
		cs.assertEqual(X1, hashOut);
		return cs.ok;
	}
};

/*
	public parameters : the shapes of the two augmented circuits, the commitment keys and the digest
*/
template<class E1, class E2>
struct PublicParamsT {
	typedef typename E1::Scalar F1;
	typedef typename E2::Scalar F2;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef AugmentedCircuit<E1, E2> Circuit1;
	typedef AugmentedCircuit<E2, E1> Circuit2;

	R1CSShape<F1> shape1;
	R1CSShape<F2> shape2;
	CommitmentKey<G1> ck1;
	CommitmentKey<G2> ck2;
	size_t arity;
	uint8_t digest[32]; // HASH_BITS bits
	F1 digest1;
	F2 digest2;

	PublicParamsT() : arity(0) {}
	/*
		setup from the step circuit (the secondary step circuit is trivial)
		return false if the synthesis fails
	*/
	/*
		preprocessing = true : the primary commitment key has sparkSize() generators (pow2(max(nnz, 2 numVars, numCons)), about 2^18 for the
		augmented circuit) so that the preprocessing SNARK (PreprocessedR1CSSNARK) can be used. The IVC uses only the first numVars generators.
	*/
	bool setup(const StepCircuit<F1>& step, bool preprocessing = false) { return setupInternal(step, 0, preprocessing); }
	/*
		setup with the KZG SRS (powers of tau) of BN254 as the primary commitment key : the primary commitments become KZG commitments
		so that CompressedSNARKKZG (HyperKZG) can be used. srs.size() must be at least the padded size of the primary circuit (sparkSize if preprocessing).
	*/
	bool setupKZG(const StepCircuit<F1>& step, const KZGSRS& srs, bool preprocessing = false) { return setupInternal(step, &srs, preprocessing); }
	bool isKZG() const { return ck1.isKZG(); }
	// the size of the primary commitment key for the preprocessing SNARK
	size_t primaryKeySizeForPreprocessing() const
	{
		R1CSShape<F1> P;
		shape1.getPadded(P);
		return P.sparkSize();
	}
private:
	bool setupInternal(const StepCircuit<F1>& step, const KZGSRS *srs, bool preprocessing)
	{
		arity = step.arity();
		TrivialCircuit<F2> trivial;
		// the shapes do not depend on the values
		{
			Circuit1 c1(true, &step);
			typename Circuit1::Inputs in;
			std::vector<F1> z0;
			local::resizeZero(z0, arity);
			in.setBase(F1(0), z0);
			ConstraintSystem<F1> cs(true);
			std::vector<F1> zNext;
			if (!c1.synthesize(cs, in, zNext)) return false;
			if (!cs.getShape(shape1)) return false;
		}
		{
			Circuit2 c2(false, &trivial);
			typename Circuit2::Inputs in;
			std::vector<F2> z0;
			local::resizeZero(z0, 1);
			in.setBase(F2(0), z0);
			ConstraintSystem<F2> cs(true);
			std::vector<F2> zNext;
			if (!c2.synthesize(cs, in, zNext)) return false;
			if (!cs.getShape(shape2)) return false;
		}
		if (shape1.numIO != NUM_IO || shape2.numIO != NUM_IO) return false;
		// the sizes are powers of two for the padded shapes of the compressed SNARK
		const size_t n1 = preprocessing ? primaryKeySizeForPreprocessing() : local::nextPow2(std::max(shape1.numVars, shape1.numCons));
		if (srs) {
			std::vector<uint8_t> g2;
			srs->getG2Bytes(g2);
			if (!ck1.setupFromSRS(srs->tauG1, g2, n1, "mnova.ck1")) return false;
		} else {
			ck1.setup("mnova.ck1", n1);
		}
		ck2.setup("mnova.ck2", local::nextPow2(std::max(shape2.numVars, shape2.numCons)));
		computeDigest();
		return true;
	}
public:
	void computeDigest()
	{
		cybozu::Sha256 h;
		h.update("mnova.pp", 8);
		uint64_t a = arity;
		h.update(&a, sizeof(a));
		shape1.update(h);
		shape2.update(h);
		ck1.update(h);
		ck2.update(h);
		uint8_t md[32];
		h.digest(md, sizeof(md), 0, 0);
		memcpy(digest, md, 32);
		digest[31] &= 0x03;
		bool b;
		digest1.setArray(&b, digest, 32);
		assert(b);
		digest2.setArray(&b, digest, 32);
		assert(b); (void)b;
	}
	uint32_t numConsPrimary() const { return shape1.numCons; }
	uint32_t numConsSecondary() const { return shape2.numCons; }
	bool operator==(const PublicParamsT& rhs) const
	{
		return arity == rhs.arity && shape1 == rhs.shape1 && shape2 == rhs.shape2 && ck1 == rhs.ck1 && ck2 == rhs.ck2 && memcmp(digest, rhs.digest, 32) == 0;
	}
	static const uint32_t MAGIC = 0x7070766e; // "nvpp"
	static const uint32_t VERSION = 1;
	/*
		serialize : return the written size if success else 0
		buf = 0 returns the size
	*/
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeU64(arity);
		shape1.save(w);
		shape2.save(w);
		ck1.save(w);
		ck2.save(w);
		w.write(digest, 32);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	/*
		deserialize : return the read size if success else 0
		The digest is recomputed and compared with the stored one.
	*/
	size_t deserialize(const void *buf, size_t bufSize)
	{
		// load into a temporary so that *this is unchanged on failure
		PublicParamsT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return 0;
		if (r.readU32() != VERSION) return 0;
		uint64_t a = r.readU64();
		t.shape1.load(r);
		t.shape2.load(r);
		t.ck1.load(r);
		t.ck2.load(r);
		uint8_t d[32];
		r.read(d, 32);
		if (!r.ok) return 0;
		if (t.shape1.numIO != NUM_IO || t.shape2.numIO != NUM_IO) return 0;
		if (t.ck1.size() < local::nextPow2(std::max(t.shape1.numVars, t.shape1.numCons)) || t.ck2.size() < local::nextPow2(std::max(t.shape2.numVars, t.shape2.numCons))) return 0;
		t.arity = size_t(a);
		t.computeDigest();
		if (memcmp(d, t.digest, 32) != 0) return 0;
		*this = std::move(t);
		return r.pos;
	}
};

/*
	the IVC proof and the prover / verifier
	init(pp, step, z0), then proveStep(pp, step) numSteps times, then verify(pp, numSteps, z0).
	The first proveStep only sets i = 1 (the step of z0 is synthesized by init) as in microsoft/Nova.
*/
template<class E1, class E2>
struct RecursiveSNARKT {
	typedef typename E1::Scalar F1;
	typedef typename E2::Scalar F2;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef PublicParamsT<E1, E2> PP;
	typedef AugmentedCircuit<E1, E2> Circuit1;
	typedef AugmentedCircuit<E2, E1> Circuit2;

	RelaxedR1CSInstance<E1> rU1;
	RelaxedR1CSWitness<E1> rW1;
	RelaxedR1CSInstance<E2> rU2;
	RelaxedR1CSWitness<E2> rW2;
	R1CSInstance<E2> lu2;
	R1CSWitness<E2> lw2;
	uint64_t i;
	std::vector<F1> z0;
	std::vector<F1> zi;
	std::vector<F2> z0s; // (0)
	std::vector<F2> zis;

	RecursiveSNARKT() : i(0) {}
	const std::vector<F1>& outputs() const { return zi; }
	uint64_t numSteps() const { return i; }
	bool operator==(const RecursiveSNARKT& rhs) const
	{
		return rU1 == rhs.rU1 && rW1 == rhs.rW1 && rU2 == rhs.rU2 && rW2 == rhs.rW2 && lu2 == rhs.lu2 && lw2 == rhs.lw2
			&& i == rhs.i && z0 == rhs.z0 && zi == rhs.zi && z0s == rhs.z0s && zis == rhs.zis;
	}
	static const uint32_t MAGIC = 0x6e73766e; // "nvsn"
	static const uint32_t VERSION = 1;
	// serialize : return the written size if success else 0. buf = 0 returns the size
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeU64(i);
		w.writeVec(z0);
		w.writeVec(zi);
		w.writeVec(z0s);
		w.writeVec(zis);
		rU1.save(w);
		rW1.save(w);
		rU2.save(w);
		rW2.save(w);
		lu2.save(w);
		lw2.save(w);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	// deserialize : return the read size if success else 0 (the proof is not verified ; call verify)
	size_t deserialize(const void *buf, size_t bufSize)
	{
		// load into a temporary so that *this is unchanged on failure
		RecursiveSNARKT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return 0;
		if (r.readU32() != VERSION) return 0;
		t.i = r.readU64();
		r.readVec(t.z0);
		r.readVec(t.zi);
		r.readVec(t.z0s);
		r.readVec(t.zis);
		t.rU1.load(r);
		t.rW1.load(r);
		t.rU2.load(r);
		t.rW2.load(r);
		t.lu2.load(r);
		t.lw2.load(r);
		if (!r.ok) return 0;
		if (t.z0.size() != t.zi.size() || t.z0s.size() != 1 || t.zis.size() != 1) return 0;
		*this = std::move(t);
		return r.pos;
	}
private:
	// synthesize a circuit and make the strict pair (u, w)
	template<class E, class EE>
	static bool trace(R1CSInstance<E>& u, R1CSWitness<E>& w, std::vector<typename E::Scalar>& zNext, const AugmentedCircuit<E, EE>& c, const typename AugmentedCircuit<E, EE>::Inputs& in, const R1CSShape<typename E::Scalar>& S, const CommitmentKey<typename E::Point>& ck)
	{
		ConstraintSystem<typename E::Scalar> cs(false);
		if (!c.synthesize(cs, in, zNext)) return false;
		if (cs.numCons() != S.numCons || cs.numVars() != S.numVars || cs.numIO() != S.numIO) return false;
		cs.getWitness(w.W, u.X);
		w.rW.clear();
		return w.commit(u.commW, ck);
	}
public:
	// the base step : synthesize both circuits for i = 0
	bool init(const PP& pp, const StepCircuit<F1>& step, const std::vector<F1>& _z0)
	{
		if (_z0.size() != pp.arity || step.arity() != pp.arity) return false;
		z0 = _z0;
		local::resizeZero(z0s, 1);
		// primary
		Circuit1 c1(true, &step);
		typename Circuit1::Inputs in1;
		in1.setBase(pp.digest1, z0);
		R1CSInstance<E1> u1;
		R1CSWitness<E1> w1;
		if (!trace(u1, w1, zi, c1, in1, pp.shape1, pp.ck1)) return false;
		// secondary with u = u1
		TrivialCircuit<F2> trivial;
		Circuit2 c2(false, &trivial);
		typename Circuit2::Inputs in2;
		in2.setBase(pp.digest2, z0s);
		in2.u = u1;
		if (!trace(lu2, lw2, zis, c2, in2, pp.shape2, pp.ck2)) return false;
		// the IVC proof
		rU1.setFromR1CS(u1);
		rW1.setFromR1CS(pp.shape1, w1);
		rU2.setDefault(pp.shape2);
		rW2.setDefault(pp.shape2);
		i = 0;
		return true;
	}
	bool proveStep(const PP& pp, const StepCircuit<F1>& step)
	{
		if (step.arity() != pp.arity) return false;
		if (i == 0) {
			i = 1;
			return true;
		}
		// fold the latest secondary pair into the running secondary pair
		G2 T2;
		RelaxedR1CSInstance<E2> rU2new;
		RelaxedR1CSWitness<E2> rW2new;
		F2 rT;
		rT.clear();
		if (!NIFS<E2>::prove(T2, rU2new, rW2new, pp.ck2, pp.digest2, pp.shape2, rU2, rW2, lu2, lw2, rT)) return false;
		// the primary circuit verifies the folding
		Circuit1 c1(true, &step);
		typename Circuit1::Inputs in1;
		in1.params = pp.digest1;
		in1.i = i;
		in1.z0 = z0;
		in1.zi = zi;
		in1.U = rU2;
		in1.u = lu2;
		in1.T = T2;
		R1CSInstance<E1> lu1;
		R1CSWitness<E1> lw1;
		std::vector<F1> ziNew;
		if (!trace(lu1, lw1, ziNew, c1, in1, pp.shape1, pp.ck1)) return false;
		// fold the new primary pair into the running primary pair
		G1 T1;
		RelaxedR1CSInstance<E1> rU1new;
		RelaxedR1CSWitness<E1> rW1new;
		F1 rT1;
		rT1.clear();
		if (!NIFS<E1>::prove(T1, rU1new, rW1new, pp.ck1, pp.digest1, pp.shape1, rU1, rW1, lu1, lw1, rT1)) return false;
		// the secondary circuit verifies the folding
		TrivialCircuit<F2> trivial;
		Circuit2 c2(false, &trivial);
		typename Circuit2::Inputs in2;
		in2.params = pp.digest2;
		in2.i = i;
		in2.z0 = z0s;
		in2.zi = zis;
		in2.U = rU1;
		in2.u = lu1;
		in2.T = T1;
		R1CSInstance<E2> lu2new;
		R1CSWitness<E2> lw2new;
		std::vector<F2> zisNew;
		if (!trace(lu2new, lw2new, zisNew, c2, in2, pp.shape2, pp.ck2)) return false;
		// update
		zi = ziNew;
		zis = zisNew;
		lu2 = lu2new;
		lw2 = lw2new;
		rU1 = rU1new;
		rW1 = rW1new;
		rU2 = rU2new;
		rW2 = rW2new;
		i++;
		return true;
	}
	/*
		verify the IVC proof for numSteps steps from z0 and output z_numSteps
	*/
	bool verify(std::vector<F1>& zOut, const PP& pp, uint64_t numSteps, const std::vector<F1>& _z0) const
	{
		if (numSteps == 0 || i != numSteps) return false;
		if (_z0 != z0 || z0.size() != pp.arity || zi.size() != pp.arity) return false;
		if (lu2.X.size() != NUM_IO || rU1.X.size() != NUM_IO || rU2.X.size() != NUM_IO) return false;
		// the hashes
		F1 h1;
		ivcHash<E2>(h1, pp.digest1, numSteps, z0, zi, rU2);
		F2 h2;
		ivcHash<E1>(h2, pp.digest2, numSteps, z0s, zis, rU1);
		F2 h1as2;
		if (!local::convertField(h1as2, h1)) return false;
		if (lu2.X[0] != h1as2 || lu2.X[1] != h2) return false;
		// the satisfiability
		if (!R1CS<E1>::isSatRelaxed(pp.shape1, pp.ck1, rU1, rW1)) return false;
		if (!R1CS<E2>::isSatRelaxed(pp.shape2, pp.ck2, rU2, rW2)) return false;
		if (!R1CS<E2>::isSat(pp.shape2, pp.ck2, lu2, lw2)) return false;
		zOut = zi;
		return true;
	}
};

typedef PublicParamsT<BnEngine, GrumpkinEngine> PublicParams;
typedef RecursiveSNARKT<BnEngine, GrumpkinEngine> RecursiveSNARK;

} // mnova
