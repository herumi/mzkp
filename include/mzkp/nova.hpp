#pragma once
/**
	@file
	@brief Nova IVC with CycleFold: the primary circuit, the EC circuit, PublicParams and RecursiveSNARK on the BN254 / Grumpkin cycle
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The construction follows CycleFold (Kothapalli and Setty, ePrint 2023/1192) applied to Nova:
	- the primary circuit over E1::Scalar runs the step circuit F and folds the primary instances (the ones of E1) itself: u and X are native,
	  the two point operations of E1 (W + r W2 and E + r T, coordinates in E1::Base) are delegated to the EC circuit,
	- the EC circuit C_EC over E2::Scalar (= E1::Base) computes R1 = P1 + r Q1 and R2 = P2 + r Q2 natively with the public IO (c, P1, Q1, R1, P2, Q2, R2),
	  where c is the CHALLENGE_BIT-bit challenge and r = (2 k1 + 1) + lambda (2 k2 + 1) (c = k1 + 2^64 k2) is the folding scalar: the GLV
	  endomorphism phi = [lambda] of E1 halves the scalar multiplications of C_EC ([r] Q = [2 k1 + 1] Q + [2 k2 + 1] phi(Q) with 64 shared doublings),
	- the primary circuit reads the results from the public IO of the EC instance u_EC and folds u_EC into the running EC instance U_EC (the Nova verifier for E2 whose points are native in E1::Scalar),
	- the public IO of the primary circuit is the hash H(params, i + 1, z0, z_{i+1}, U_{i+1}, U_EC_{i+1}, r_{i+1}) (one element),
	- the IVC proof is (U_primary, W_primary), (u_primary, w_primary), (U_EC, W_EC) and r_i of the latest step.
	The hashes are Poseidon over E1::Scalar truncated to HASH_BIT bits.
	r_i is a random element taken at each step by the prover as in microsoft/Nova. It hides z_i of the intermediate steps:
	the hashes of the steps are folded into X of the running instance, which CompressedSNARK puts into its proof
	(without r_i, X[0] / u of the running instance of two steps is the hash of (params, 1, z0, z_1) and the default instances,
	then z_1 is tested by the hash). Only r_i of the latest step is disclosed.
*/
#include <mzkp/config.hpp>
#if MCL_USE_GRUMPKIN == 0
	#error "mzkp/nova.hpp (the IVC) requires the 2-cycle : MCL_USE_GRUMPKIN=1 or 2"
#endif
#include <mzkp/gadget.hpp>
#include <mzkp/kzg.hpp>
#include <stdint.h>
#include <utility>

namespace mzkp {

// the number of the public IO of the primary circuit
static const size_t NUM_IO = 1;

/*
	the step function F of the IVC: z_{i+1} = F(z_i)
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

// the lowest HASH_BIT bits of h
template<class F>
inline void truncateHash(F& out, const F& h)
{
	uint8_t buf[FIELD_BYTE];
	toLE(buf, h);
	setDigest(out, buf); // the lower 32 bytes masked to HASH_BIT bits
}

} // mzkp::local

/*
	the EC circuit C_EC of CycleFold over F = E::Base (the base field of the points of E):
	R1 = P1 + r Q1, R2 = P2 + r Q2 for the points of E and the challenge c (< 2^CHALLENGE_BIT), r = ROScalar<E>::toScalar(c) = (2 k1 + 1) + lambda (2 k2 + 1)
	(c = k1 + 2^64 k2, lambda: the GLV endomorphism of E, local::challengeToGLVScalar) computed as [2 k1 + 1] Q + [2 k2 + 1] phi(Q) by PointGadget::scalarMulGLV
	public IO: (c, P1, Q1, R1, P2, Q2, R2), a point as (x, y) in affine coordinates and (0, 0) for the point at infinity
	((0, 0) is not on the curve y^2 = x^3 + b, so the flag of infinity is determined by (x, y): PointGadget::assertOnCurve)
	about 1.6k constraints (2 scalarMulGLV of 64 steps, the 128 bits of c and their 64 products, 2 complete additions, the on-curve checks)
*/
template<class E>
struct ECCircuit {
	typedef typename E::Base F;
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	typedef PointGadget<G> PG;
	typedef typename PG::Point Point;
	static constexpr size_t NUM_POINTS = 6;
	static constexpr size_t NUM_IO = 1 + 2 * NUM_POINTS;

	struct Inputs {
		F c; // the challenge (< 2^CHALLENGE_BIT)
		G P1, Q1, P2, Q2;
		void setDummy()
		{
			c.clear();
			P1.clear();
			Q1.clear();
			P2.clear();
			Q2.clear();
		}
	};
	// the affine coordinates of P ((0, 0) for the point at infinity)
	static void pointToXY(F& x, F& y, const G& P)
	{
		if (P.isZero()) {
			x.clear();
			y.clear();
			return;
		}
		G Q(P);
		Q.normalize();
		x = Q.x;
		y = Q.y;
	}
	// the public IO of (in, R1, R2)
	static void makeIO(std::vector<F>& X, const Inputs& in, const G& R1, const G& R2)
	{
		X.resize(NUM_IO);
		X[0] = in.c;
		const G *P[NUM_POINTS] = { &in.P1, &in.Q1, &R1, &in.P2, &in.Q2, &R2 };
		for (size_t k = 0; k < NUM_POINTS; k++) pointToXY(X[1 + 2 * k], X[2 + 2 * k], *P[k]);
	}
	// the native computation of (R1, R2)
	static bool compute(G& R1, G& R2, const Inputs& in)
	{
		S c, r;
		if (!local::convertField(c, in.c)) return false;
		local::challengeToGLVScalar<E>(r, c);
		G t;
		G::mul(t, in.Q1, r);
		G::add(R1, in.P1, t);
		G::mul(t, in.Q2, r);
		G::add(R2, in.P2, t);
		return true;
	}
	/*
		synthesize the EC circuit and output the native results
	*/
	static bool synthesize(CS& cs, const Inputs& in, G& R1, G& R2)
	{
		L c = cs.allocInputLin(in.c);
		std::vector<L> cBits;
		cs.toBits(cBits, c, CHALLENGE_BIT); // c < 2^CHALLENGE_BIT
		// the products bits[i] bits[64 + i] shared by the two scalar multiplications
		std::vector<L> andBits(CHALLENGE_BIT / 2);
		for (size_t i = 0; i < CHALLENGE_BIT / 2; i++) cs.mul(andBits[i], cBits[i], cBits[CHALLENGE_BIT / 2 + i]);
		const G *P[2] = { &in.P1, &in.P2 };
		const G *Q[2] = { &in.Q1, &in.Q2 };
		G *R[2] = { &R1, &R2 };
		for (size_t k = 0; k < 2; k++) {
			Point cP, cQ, rQ, cR;
			PG::alloc(cs, cP, *P[k]);
			PG::alloc(cs, cQ, *Q[k]);
			inputize(cs, cP);
			inputize(cs, cQ);
			PG::scalarMulGLV(cs, rQ, cQ, cBits.data(), CHALLENGE_BIT / 2, E::glvBeta(), andBits.data());
			PG::addComplete(cs, cR, cP, rQ);
			inputize(cs, cR);
			PG::toNative(*R[k], cR);
		}
		return cs.ok;
	}
private:
	// (x, y) of P as public inputs
	static void inputize(CS& cs, const Point& P)
	{
		L x = cs.allocInputLin(P.x.value);
		cs.assertEqual(x, P.x);
		L y = cs.allocInputLin(P.y.value);
		cs.assertEqual(y, P.y);
	}
};

/*
	the IVC hash H(params, i, z0, zi, U, Uec, r) in E1::Scalar
	U: the running primary instance (of E1), Uec: the running EC instance (of E2), r: the random element of the step
	return false if u of Uec is not less than the modulus of E1::Scalar (RO<E2> can not absorb it)
*/
template<class E1, class E2>
inline bool ivcHash(typename E1::Scalar& out, const typename E1::Scalar& params, uint64_t i, const std::vector<typename E1::Scalar>& z0, const std::vector<typename E1::Scalar>& zi, const RelaxedR1CSInstance<E1>& U, const RelaxedR1CSInstance<E2>& Uec, const typename E1::Scalar& r)
{
	typedef typename E1::Scalar F;
	ROScalar<E1> ro;
	ro.absorb(params);
	F iF;
	bool b;
	iF.setArray(&b, &i, 1);
	assert(b); (void)b;
	ro.absorb(iF);
	for (size_t k = 0; k < z0.size(); k++) ro.absorb(z0[k]);
	for (size_t k = 0; k < zi.size(); k++) ro.absorb(zi[k]);
	ro.absorb(U);
	RO<E2> ro2;
	ro2.absorb(Uec);
	ro.v.insert(ro.v.end(), ro2.v.begin(), ro2.v.end());
	ro.absorb(r);
	F h;
	ro.squeeze(h);
	local::truncateHash(out, h);
	return ro2.isOk();
}

/*
	the primary (augmented) circuit over F = E1::Scalar
*/
template<class E1, class E2>
struct AugmentedCircuit {
	typedef typename E1::Scalar F;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	typedef ScalarInstanceGadget<E1> SG; // the primary instances
	typedef InstanceGadget<E2> IG; // the EC instances
	typedef PointGadget<G2> PG;
	typedef typename PG::Point Point;
	typedef LimbsGadget<F> LG;
	typedef ECCircuit<E1> EC;

	struct Inputs {
		F params; // the digest of the public parameters
		uint64_t i;
		std::vector<F> z0;
		std::vector<F> zi;
		RelaxedR1CSInstance<E1> U; // the running primary instance
		R1CSInstance<E1> u; // the latest primary instance (the output of the previous step)
		G1 T; // the proof of the folding of U and u
		RelaxedR1CSInstance<E2> Uec; // the running EC instance
		R1CSInstance<E2> uec; // the EC instance of this step: X = (r, U.W, u.W, Unew.W, U.E, T, Unew.E)
		G2 Tec; // the proof of the folding of Uec and uec
		F ri; // the random element of the input hash u.X[0] (not used in the base case)
		F rNext; // the random element of the output hash
		// the base case: i = 0, zi = 0, the instances are default, T = 0 (rNext = 0: set it after this)
		void setBase(const F& _params, const std::vector<F>& _z0)
		{
			params = _params;
			i = 0;
			z0 = _z0;
			local::resizeZero(zi, z0.size());
			U.setDefault(NUM_IO);
			u.setDefault(NUM_IO);
			T.clear();
			Uec.setDefault(EC::NUM_IO);
			uec.setDefault(EC::NUM_IO);
			Tec.clear();
			ri.clear();
			rNext.clear();
		}
	};

	const StepCircuit<F> *step;

	explicit AugmentedCircuit(const StepCircuit<F> *_step) : step(_step) {}

	// the hash H(params, i, z0, zi, U, Uec, r) truncated to HASH_BIT bits (the same as ivcHash<E1, E2>)
	static void hashGadget(CS& cs, L& out, const L& params, const L& i, const std::vector<L>& z0, const std::vector<L>& zi, const typename SG::Relaxed& U, const typename IG::Relaxed& Uec, const L& r)
	{
		ROGadget<F> ro;
		ro.absorb(params);
		ro.absorb(i);
		for (size_t k = 0; k < z0.size(); k++) ro.absorb(z0[k]);
		for (size_t k = 0; k < zi.size(); k++) ro.absorb(zi[k]);
		SG::absorb(ro, U);
		IG::absorb(ro, Uec);
		ro.absorb(r);
		L h;
		ro.squeeze(cs, h);
		std::vector<L> bits;
		cs.toBitsStrict(bits, h);
		CS::fromBits(out, bits.data(), HASH_BIT);
	}
	/*
		synthesize the primary circuit
		zNext: the values of z_{i+1}
		The public IO is H(params, i + 1, z0, z_{i+1}, U_{i+1}, Uec_{i+1}, rNext).
	*/
	bool synthesize(CS& cs, const Inputs& in, std::vector<F>& zNext) const
	{
		const size_t arity = step->arity();
		if (in.z0.size() != arity || in.zi.size() != arity) return false;
		if (in.U.X.size() != NUM_IO || in.u.X.size() != NUM_IO || in.Uec.X.size() != EC::NUM_IO || in.uec.X.size() != EC::NUM_IO) return false;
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
		// the random elements of the hashes (free witnesses: the prover chooses them)
		L ri = cs.allocLin(in.ri);
		L rNext = cs.allocLin(in.rNext);
		// the running instances are bound by the input hash to the outputs of the previous step: no range checks
		typename SG::Relaxed U;
		SG::alloc(cs, U, in.U, false);
		typename IG::Relaxed Uec;
		IG::alloc(cs, Uec, in.Uec, false);
		// the latest primary instance and the proof of its folding
		typename SG::Strict u;
		SG::alloc(cs, u, in.u);
		typename SG::PointL T;
		SG::allocPoint(cs, T, in.T);
		// the folded commitments W + r u.W and E + r T (computed by the EC circuit, read from the public IO of uec)
		typename SG::PointL Wnew, Enew;
		SG::allocPointXY(cs, Wnew, in.uec.X[5], in.uec.X[6]);
		SG::allocPointXY(cs, Enew, in.uec.X[11], in.uec.X[12]);
		// the EC instance (X is built below) and the proof of its folding
		typename IG::Strict uec;
		PG::alloc(cs, uec.W, in.uec.commW);
		Point Tec;
		PG::alloc(cs, Tec, in.Tec);

		// is this the base case ?
		L isBase;
		cs.isZero(isBase, i);

		// non-base case: check u.X[0] = H(params, i, z0, zi, U, Uec, ri)
		L hashIn;
		hashGadget(cs, hashIn, params, i, z0, zi, U, Uec, ri);
		L checkPass;
		cs.isEqual(checkPass, u.X[0], hashIn);
		// isBase or checkPass: (1 - isBase) (1 - checkPass) = 0
		cs.enforce(CS::one() - isBase, CS::one() - checkPass, CS::zero());

		// fold u into U: r = RO(params, U, u, T), u += r, X += r x, the commitments from the EC circuit
		std::vector<L> rBits;
		SG::computeChallenge(cs, rBits, params, U, u, T);
		typename SG::Relaxed Ufold;
		{
			typename SG::PointC WnewC, EnewC;
			SG::toChunks(WnewC, Wnew);
			SG::toChunks(EnewC, Enew);
			SG::fold(cs, Ufold, U, u, rBits, WnewC, EnewC);
		}
		// the public IO of the EC instance: (r, U.W, u.W, Wnew, U.E, T, Enew) as limbs
		{
			typename SG::PointL UW, UE;
			SG::limbsFromChunks(cs, UW, U.W);
			SG::limbsFromChunks(cs, UE, U.E_);
			uec.X.resize(EC::NUM_IO);
			LG::limbsFromChallenge(uec.X[0], rBits.data());
			const typename SG::PointL *P[EC::NUM_POINTS] = { &UW, &u.W, &Wnew, &UE, &T, &Enew };
			for (size_t k = 0; k < EC::NUM_POINTS; k++) {
				uec.X[1 + 2 * k] = P[k]->x;
				uec.X[2 + 2 * k] = P[k]->y;
			}
		}
		// fold uec into Uec (the Nova verifier with native points)
		typename IG::Relaxed UecFold;
		IG::nifsVerify(cs, UecFold, params, Uec, uec, Tec);

		// base case: the default instances
		typename SG::Relaxed Unew;
		{
			typename SG::Relaxed Udef;
			SG::setDefault(Udef, NUM_IO);
			SG::select(cs, Unew, isBase, Udef, Ufold);
		}
		typename IG::Relaxed UecNew;
		{
			typename IG::Relaxed Udef;
			IG::setDefault(Udef, EC::NUM_IO);
			IG::select(cs, UecNew, isBase, Udef, UecFold);
		}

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
		hashGadget(cs, hashOut, params, iNew, z0, zOut, Unew, UecNew, rNext);

		// public IO
		L X0 = cs.allocInputLin(hashOut.value);
		cs.assertEqual(X0, hashOut);
		return cs.ok;
	}
};

/*
	public parameters: the shapes of the primary and the EC circuits, the commitment keys and the digest
*/
template<class E1, class E2>
struct PublicParamsT {
	typedef typename E1::Scalar F1;
	typedef typename E2::Scalar F2;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef AugmentedCircuit<E1, E2> Circuit1;
	typedef ECCircuit<E1> Circuit2;

	R1CSShape<F1> shape1; // the primary circuit
	R1CSShape<F2> shape2; // the EC circuit
	CommitmentKey<G1> ck1;
	CommitmentKey<G2> ck2;
	size_t arity;
	uint8_t digest[32]; // HASH_BIT bits
	F1 digest1;
	F2 digest2;

	PublicParamsT() : arity(0) {}
	/*
		setup from the step circuit
		return false if the synthesis fails
		preprocessing = true: the primary commitment key has sparkSize() generators (pow2(max(nnz, 2 numVars, numCons))) so that the preprocessing SNARK
		(PreprocessedR1CSSNARK) can be used. The IVC uses only the first numVars generators.
	*/
	bool setup(const StepCircuit<F1>& step, bool preprocessing = false) { return setupInternal(step, 0, preprocessing); }
	/*
		setup with the KZG SRS (powers of tau) of BN254 as the primary commitment key: the primary commitments become KZG commitments
		so that CompressedSNARKKZG (HyperKZG) can be used. srs.size() must be at least the padded size of the primary circuit (sparkSize if preprocessing).
	*/
	bool setupKZG(const StepCircuit<F1>& step, const KZGSRS& srs, bool preprocessing = false) { return setupInternal(step, &srs, preprocessing); }
	bool isKZG() const { return ck1.isKZG(); }
	// the size of the primary commitment key for the preprocessing SNARK
	size_t primaryKeySizeForPreprocessing() const
	{
		return shape1.paddedSparkSize();
	}
private:
	bool setupInternal(const StepCircuit<F1>& step, const KZGSRS *srs, bool preprocessing)
	{
		arity = step.arity();
		// the shapes do not depend on the values
		{
			Circuit1 c1(&step);
			typename Circuit1::Inputs in;
			std::vector<F1> z0;
			local::resizeZero(z0, arity);
			in.setBase(F1(0), z0);
			ConstraintSystem<F1> cs(true);
			cs.checkSat = false; // the values are dummy (a step circuit with a witness is not satisfied by z = 0)
			std::vector<F1> zNext;
			if (!c1.synthesize(cs, in, zNext)) return false;
			if (!cs.getShape(shape1)) return false;
		}
		{
			typename Circuit2::Inputs in;
			in.setDummy();
			ConstraintSystem<F2> cs(true);
			G1 R1, R2;
			if (!Circuit2::synthesize(cs, in, R1, R2)) return false;
			if (!cs.getShape(shape2)) return false;
		}
		if (shape1.numIO != NUM_IO || shape2.numIO != Circuit2::NUM_IO) return false;
		// the sizes are powers of two for the padded shapes of the compressed SNARK
		const size_t n1 = preprocessing ? primaryKeySizeForPreprocessing() : local::nextPow2((std::max)(shape1.numVars, shape1.numCons));
		if (srs) {
			std::vector<uint8_t> g2;
			srs->getG2Bytes(g2);
			if (!ck1.setupFromSRS(srs->tauG1, g2, n1, "mzkp.ck1")) return false;
		} else {
			if (!ck1.setup("mzkp.ck1", n1)) return false;
		}
		if (!ck2.setup("mzkp.ck2", local::nextPow2((std::max)(shape2.numVars, shape2.numCons)))) return false;
		computeDigest();
		return true;
	}
public:
	void computeDigest()
	{
		cybozu::Sha256 h;
		h.update("mzkp.pp", 7);
		uint64_t a = arity;
		h.update(&a, sizeof(a));
		shape1.update(h);
		shape2.update(h);
		ck1.update(h);
		ck2.update(h);
		uint8_t md[32];
		h.digest(md, sizeof(md), 0, 0);
		memcpy(digest, md, 32);
		digest[31] &= HASH_TOP_MASK;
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
	static constexpr uint32_t MAGIC = 0x7070766e; // "nvpp"
	static constexpr uint32_t VERSION = 1;
	/*
		serialize: return the written size if success else 0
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
		deserialize: return true if success. All of buf[0, bufSize) must be used.
		The digest is recomputed and compared with the stored one.
	*/
	bool deserialize(const void *buf, size_t bufSize)
	{
		// load into a temporary so that *this is unchanged on failure
		PublicParamsT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		uint64_t a = r.readU64();
		t.shape1.load(r);
		t.shape2.load(r);
		t.ck1.load(r);
		t.ck2.load(r);
		uint8_t d[32];
		r.read(d, 32);
		if (!r.isEnd()) return false;
		if (t.shape1.numIO != NUM_IO || t.shape2.numIO != Circuit2::NUM_IO) return false;
		if (t.ck1.size() < local::nextPow2((std::max)(t.shape1.numVars, t.shape1.numCons)) || t.ck2.size() < local::nextPow2((std::max)(t.shape2.numVars, t.shape2.numCons))) return false;
		// z0 and zi are variables of the primary circuit
		if (a > t.shape1.numVars / 2) return false;
		t.arity = size_t(a);
		t.computeDigest();
		if (memcmp(d, t.digest, 32) != 0) return false;
		*this = std::move(t);
		return true;
	}
};

/*
	the IVC proof and the prover / verifier
	init(pp, step, z0), then proveStep(pp, step) numSteps times, then verify(pp, numSteps, z0).
	The first proveStep only sets i = 1 (the step of z0 is synthesized by init) as in microsoft/Nova.
	The proof is (rU1, rW1): the running primary pair (the steps < i), (lu1, lw1): the latest primary pair (the step i, strict),
	(rU2, rW2): the running EC pair. lu1.X[0] = H(params, i, z0, z_i, rU1, rU2, ri) where ri is the random element taken at the step i.
*/
template<class E1, class E2>
struct RecursiveSNARKT {
	typedef typename E1::Scalar F1;
	typedef typename E2::Scalar F2;
	typedef typename E1::Point G1;
	typedef typename E2::Point G2;
	typedef PublicParamsT<E1, E2> PP;
	typedef AugmentedCircuit<E1, E2> Circuit1;
	typedef ECCircuit<E1> Circuit2;
	typedef NIFS<E1, ROScalar<E1> > NIFS1; // the primary folding (the challenge over E1::Scalar)
	typedef NIFS<E2> NIFS2; // the EC folding (the challenge over E2::Base = E1::Scalar)

	RelaxedR1CSInstance<E1> rU1;
	RelaxedR1CSWitness<E1> rW1;
	R1CSInstance<E1> lu1;
	R1CSWitness<E1> lw1;
	RelaxedR1CSInstance<E2> rU2;
	RelaxedR1CSWitness<E2> rW2;
	uint64_t i;
	std::vector<F1> z0;
	std::vector<F1> zi;
	F1 ri; // the random element of the hash lu1.X[0]
	/*
		cache: Az, Bz, Cz of the running pairs (rU1, rW1) and (rU2, rW2), carried over the steps by proveStep
		(they are linear in z, so those of the folded pair are the linear combination).
		empty means "not computed" (after init, deserialize, or a failed proveStep); then the next proveStep computes them.
		CompressedSNARK::prove also uses them if they are set.
		They are not serialized and not compared. Call clearCache() after modifying rU1, rW1, rU2 or rW2 directly.
	*/
	R1CSProducts<F1> rABC1;
	R1CSProducts<F2> rABC2;

	RecursiveSNARKT() : i(0) { ri.clear(); }
	void clearCache()
	{
		rABC1.clear();
		rABC2.clear();
	}
	const std::vector<F1>& outputs() const { return zi; }
	uint64_t numSteps() const { return i; }
	bool operator==(const RecursiveSNARKT& rhs) const
	{
		return rU1 == rhs.rU1 && rW1 == rhs.rW1 && lu1 == rhs.lu1 && lw1 == rhs.lw1 && rU2 == rhs.rU2 && rW2 == rhs.rW2
			&& i == rhs.i && z0 == rhs.z0 && zi == rhs.zi && ri == rhs.ri;
	}
	static constexpr uint32_t MAGIC = 0x6e73766e; // "nvsn"
	static constexpr uint32_t VERSION = 1;
	// serialize: return the written size if success else 0. buf = 0 returns the size
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeU64(i);
		w.writeVec(z0);
		w.writeVec(zi);
		w.writeElem(ri);
		rU1.save(w);
		rW1.save(w);
		lu1.save(w);
		lw1.save(w);
		rU2.save(w);
		rW2.save(w);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	// deserialize: return true if success. All of buf[0, bufSize) must be used (the proof is not verified; call verify)
	bool deserialize(const void *buf, size_t bufSize)
	{
		// load into a temporary so that *this is unchanged on failure
		RecursiveSNARKT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		t.i = r.readU64();
		r.readVec(t.z0);
		r.readVec(t.zi);
		r.readElem(t.ri);
		t.rU1.load(r);
		t.rW1.load(r);
		t.lu1.load(r);
		t.lw1.load(r);
		t.rU2.load(r);
		t.rW2.load(r);
		if (!r.isEnd()) return false;
		if (t.z0.size() != t.zi.size()) return false;
		*this = std::move(t);
		return true;
	}
private:
	// make the strict pair (u, w) from the synthesized constraint system
	template<class E>
	static bool finishTrace(R1CSInstance<E>& u, R1CSWitness<E>& w, const ConstraintSystem<typename E::Scalar>& cs, const R1CSShape<typename E::Scalar>& S, const CommitmentKey<typename E::Point>& ck)
	{
		if (!cs.ok) return false;
		if (cs.numCons() != S.numCons || cs.numVars() != S.numVars || cs.numIO() != S.numIO) return false;
		cs.getWitness(w.W, u.X);
		/*
			commW must be hiding: CompressedSNARK puts the instances of the IVC proof (rU1, lu1, rU2) into its proof as they are,
			and the folding with a random pair hides only the folded witness
		*/
		bool b;
		w.rW.setByCSPRNG(&b);
		if (!b) return false;
		return w.commit(u.commW, ck);
	}
	// synthesize the primary circuit
	static bool tracePrimary(R1CSInstance<E1>& u, R1CSWitness<E1>& w, std::vector<F1>& zNext, const Circuit1& c, const typename Circuit1::Inputs& in, const PP& pp)
	{
		ConstraintSystem<F1> cs(false);
		if (!c.synthesize(cs, in, zNext)) return false;
		return finishTrace(u, w, cs, pp.shape1, pp.ck1);
	}
	// synthesize the EC circuit
	static bool traceEC(R1CSInstance<E2>& u, R1CSWitness<E2>& w, G1& R1, G1& R2, const typename Circuit2::Inputs& in, const PP& pp)
	{
		ConstraintSystem<F2> cs(false);
		if (!Circuit2::synthesize(cs, in, R1, R2)) return false;
		return finishTrace(u, w, cs, pp.shape2, pp.ck2);
	}
public:
	// the base step: synthesize the primary circuit for i = 0
	bool init(const PP& pp, const StepCircuit<F1>& step, const std::vector<F1>& _z0)
	{
		if (_z0.size() != pp.arity || step.arity() != pp.arity) return false;
		z0 = _z0;
		Circuit1 c1(&step);
		typename Circuit1::Inputs in1;
		in1.setBase(pp.digest1, z0);
		{
			bool b;
			in1.rNext.setByCSPRNG(&b);
			if (!b) return false;
		}
		if (!tracePrimary(lu1, lw1, zi, c1, in1, pp)) return false;
		ri = in1.rNext;
		rU1.setDefault(pp.shape1);
		rW1.setDefault(pp.shape1);
		rU2.setDefault(pp.shape2);
		rW2.setDefault(pp.shape2);
		clearCache();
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
		/*
			take the cache out: it is put back only if the step succeeds
			(NIFS::prove updates it in place, so it is dropped on failure and computed again by the next call)
		*/
		R1CSProducts<F1> abc1;
		R1CSProducts<F2> abc2;
		std::swap(abc1, rABC1);
		std::swap(abc2, rABC2);
		// fold the latest primary pair into the running primary pair
		G1 T1;
		RelaxedR1CSInstance<E1> rU1new;
		RelaxedR1CSWitness<E1> rW1new;
		F1 c; // the challenge (the folding scalar is NIFS1::RO::toScalar(c))
		{
			// T is blinded for the same reason as commW (see finishTrace): commE of the running instance is in the proof of CompressedSNARK
			F1 rT;
			bool b;
			rT.setByCSPRNG(&b);
			if (!b) return false;
			if (!NIFS1::prove(T1, rU1new, rW1new, pp.ck1, pp.digest1, pp.shape1, rU1, rW1, lu1, lw1, rT, &abc1)) return false;
			NIFS1::computeChallenge(c, pp.digest1, rU1, lu1, T1);
		}
		// the EC circuit computes the folded commitments
		R1CSInstance<E2> lu2;
		R1CSWitness<E2> lw2;
		{
			typename Circuit2::Inputs in2;
			if (!local::convertField(in2.c, c)) return false;
			in2.P1 = rU1.commW;
			in2.Q1 = lu1.commW;
			in2.P2 = rU1.commE;
			in2.Q2 = T1;
			G1 R1, R2;
			if (!traceEC(lu2, lw2, R1, R2, in2, pp)) return false;
			if (R1 != rU1new.commW || R2 != rU1new.commE) return false;
		}
		// fold the EC pair into the running EC pair
		G2 T2;
		RelaxedR1CSInstance<E2> rU2new;
		RelaxedR1CSWitness<E2> rW2new;
		{
			// T is blinded for the same reason as commW (see finishTrace): commE of the running instance is in the proof of CompressedSNARK
			F2 rT;
			bool b;
			rT.setByCSPRNG(&b);
			if (!b) return false;
			if (!NIFS2::prove(T2, rU2new, rW2new, pp.ck2, pp.digest2, pp.shape2, rU2, rW2, lu2, lw2, rT, &abc2)) return false;
		}
		// the primary circuit verifies both foldings and runs the step
		Circuit1 c1(&step);
		typename Circuit1::Inputs in1;
		in1.params = pp.digest1;
		in1.i = i;
		in1.z0 = z0;
		in1.zi = zi;
		in1.U = rU1;
		in1.u = lu1;
		in1.T = T1;
		in1.Uec = rU2;
		in1.uec = lu2;
		in1.Tec = T2;
		in1.ri = ri;
		{
			// a new random element for each step: only that of the latest step is disclosed
			bool b;
			in1.rNext.setByCSPRNG(&b);
			if (!b) return false;
		}
		R1CSInstance<E1> lu1new;
		R1CSWitness<E1> lw1new;
		std::vector<F1> ziNew;
		if (!tracePrimary(lu1new, lw1new, ziNew, c1, in1, pp)) return false;
		// update
		zi.swap(ziNew);
		ri = in1.rNext;
		rU1 = std::move(rU1new);
		rW1 = std::move(rW1new);
		lu1 = std::move(lu1new);
		lw1 = std::move(lw1new);
		rU2 = std::move(rU2new);
		rW2 = std::move(rW2new);
		rABC1 = std::move(abc1);
		rABC2 = std::move(abc2);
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
		if (lu1.X.size() != NUM_IO || rU1.X.size() != NUM_IO || rU2.X.size() != Circuit2::NUM_IO) return false;
		// the hash
		F1 h;
		if (!ivcHash<E1, E2>(h, pp.digest1, numSteps, z0, zi, rU1, rU2, ri)) return false;
		if (lu1.X[0] != h) return false;
		// the satisfiability
		if (!R1CS<E1>::isSatRelaxed(pp.shape1, pp.ck1, rU1, rW1)) return false;
		if (!R1CS<E1>::isSat(pp.shape1, pp.ck1, lu1, lw1)) return false;
		if (!R1CS<E2>::isSatRelaxed(pp.shape2, pp.ck2, rU2, rW2)) return false;
		zOut = zi;
		return true;
	}
};

typedef PublicParamsT<BnEngine, GrumpkinEngine> PublicParams;
typedef RecursiveSNARKT<BnEngine, GrumpkinEngine> RecursiveSNARK;

} // mzkp
