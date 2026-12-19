#include <type_traits>
#include <mzkp/mzkp.hpp>
#include <mzkp/direct.hpp>
#include <mzkp/gadget.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <stdio.h>
#include <stdlib.h>

using namespace mzkp;
typedef mcl::Fr F;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
}

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

// I know x such that y = x^3 + x + 5 (y public)
template<class F>
struct CubicCircuit : Circuit<F> {
	F x, y;
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		L yL = cs.allocInputLin(y);
		L xL = cs.allocLin(x);
		L x2, x3;
		cs.sqr(x2, xL);
		cs.mul(x3, x2, xL);
		cs.assertEqual(x3 + xL + F(5), yL);
		return true;
	}
	void set(const F& _x)
	{
		x = _x;
		F t;
		F::sqr(t, x);
		t *= x;
		y = t + x + F(5);
	}
};

// I know m[0..n) such that h = Poseidon(m) (h public)
struct PreimageCircuit : Circuit<F> {
	std::vector<F> m;
	F h;
	size_t numHash; // the number of Poseidon calls (to make the circuit larger)
	PreimageCircuit() : numHash(1) {}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		L hL = cs.allocInputLin(h);
		std::vector<L> in(m.size());
		for (size_t i = 0; i < m.size(); i++) in[i] = cs.allocLin(m[i]);
		L out;
		for (size_t i = 0; i < numHash; i++) {
			PoseidonGadget<F>::hash(cs, out, in);
			in.resize(1);
			in[0] = out;
		}
		cs.assertEqual(out, hL);
		return true;
	}
	void set(size_t n, size_t _numHash)
	{
		numHash = _numHash;
		m.resize(n);
		for (size_t i = 0; i < n; i++) m[i].setByCSPRNG();
		std::vector<F> in = m;
		for (size_t i = 0; i < numHash; i++) {
			F out;
			PoseidonFr::hash(out, in.data(), in.size());
			in.resize(1);
			in[0] = out;
		}
		h = in[0];
	}
};

template<class E>
void testCubic()
{
	typedef typename E::Scalar F;
	typedef DirectSNARKT<E> DS;
	typedef typename DS::PP PP;
	CubicCircuit<F> c;
	c.set(F(3));
	PP pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	CYBOZU_TEST_EQUAL(pp.numCons(), 3u);
	CYBOZU_TEST_EQUAL(pp.numVars(), 3u);
	CYBOZU_TEST_EQUAL(pp.numIO(), 1u);
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp));
	DS ds;
	std::vector<F> X;
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, c, &X));
	CYBOZU_TEST_EQUAL(X.size(), 1u);
	CYBOZU_TEST_EQUAL(X[0], F(35));
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
	// the precomputed random pair
	{
		typename DS::Precomputed pre;
		CYBOZU_TEST_ASSERT(!pre.isReady());
		CYBOZU_TEST_ASSERT(DS::precompute(pre, pp));
		CYBOZU_TEST_ASSERT(pre.isReady());
		RelaxedR1CSInstance<E> Ur = pre.pair.U;
		// the public inputs of the random pair are zero and they are not in the proof
		CYBOZU_TEST_EQUAL(Ur.X.size(), pp.numIO());
		for (size_t i = 0; i < Ur.X.size(); i++) CYBOZU_TEST_ASSERT(Ur.X[i].isZero());
		CYBOZU_TEST_ASSERT(!Ur.u.isZero());
		Ur.X.clear();
		DS d1;
		CYBOZU_TEST_ASSERT(d1.prove(pp, pk, c, 0, &pre));
		CYBOZU_TEST_ASSERT(d1.verify(vk, pp, X));
		CYBOZU_TEST_ASSERT(d1.Ur == Ur); // the pair was used
		CYBOZU_TEST_ASSERT(ds.Ur.X.empty());
		{
			// a proof with X of the random instance is rejected even if it is zero
			DS bad = d1;
			bad.Ur.X.resize(pp.numIO());
			for (size_t i = 0; i < bad.Ur.X.size(); i++) bad.Ur.X[i].clear();
			CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
			// the other parts of the random instance are bound
			bad = d1;
			bad.Ur.u += 1;
			CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
			bad = d1;
			bad.Ur.commW += bad.Ur.commW;
			CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
			bad = d1;
			bad.Ur.commE += bad.Ur.commW;
			CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
		}
		{
			// a pair with random X (not made by precompute) is rejected and it is not used
			typename DS::Precomputed pre2;
			memcpy(pre2.digest, pp.digest, 32);
			CYBOZU_TEST_ASSERT(pre2.pair.make(pp.shape, pp.ck));
			DS d4;
			CYBOZU_TEST_ASSERT(!d4.prove(pp, pk, c, 0, &pre2));
			CYBOZU_TEST_ASSERT(pre2.isReady());
		}
		CYBOZU_TEST_ASSERT(!pre.isReady()); // only once
		CYBOZU_TEST_ASSERT(pre.pair.W.W.empty());
		{
			// a pair can not be copied, and a move takes it out of the source
			static_assert(!std::is_copy_constructible<typename DS::Precomputed>::value, "Precomputed must not be copyable");
			static_assert(!std::is_copy_assignable<typename DS::Precomputed>::value, "Precomputed must not be copyable");
			static_assert(!std::is_copy_constructible<RandomRelaxedPair<E> >::value, "RandomRelaxedPair must not be copyable");
			static_assert(!std::is_copy_assignable<RandomRelaxedPair<E> >::value, "RandomRelaxedPair must not be copyable");
			typename DS::Precomputed src;
			CYBOZU_TEST_ASSERT(DS::precompute(src, pp));
			const RelaxedR1CSInstance<E> U0 = src.pair.U;
			typename DS::Precomputed dst(std::move(src));
			CYBOZU_TEST_ASSERT(dst.isReady());
			CYBOZU_TEST_ASSERT(!src.isReady());
			CYBOZU_TEST_ASSERT(src.pair.W.W.empty());
			CYBOZU_TEST_ASSERT(dst.pair.U == U0);
			typename DS::Precomputed dst2;
			dst2 = std::move(dst);
			CYBOZU_TEST_ASSERT(dst2.isReady());
			CYBOZU_TEST_ASSERT(!dst.isReady());
			CYBOZU_TEST_ASSERT(dst.pair.W.W.empty());
			// the moved one is used and the sources are not : they sample new pairs
			DS m1, m2;
			CYBOZU_TEST_ASSERT(m1.prove(pp, pk, c, 0, &dst2));
			CYBOZU_TEST_ASSERT(m1.verify(vk, pp, X));
			CYBOZU_TEST_ASSERT(!dst2.isReady());
			CYBOZU_TEST_ASSERT(m2.prove(pp, pk, c, 0, &src));
			CYBOZU_TEST_ASSERT(m2.verify(vk, pp, X));
			RelaxedR1CSInstance<E> U1 = U0;
			U1.X.clear();
			CYBOZU_TEST_ASSERT(m1.Ur == U1);
			CYBOZU_TEST_ASSERT(!(m2.Ur == U1));
		}
		// a used pair : prove samples a new one
		DS d2;
		CYBOZU_TEST_ASSERT(d2.prove(pp, pk, c, 0, &pre));
		CYBOZU_TEST_ASSERT(d2.verify(vk, pp, X));
		CYBOZU_TEST_ASSERT(!(d2.Ur == Ur));
		// a failed prove does not use the pair
		CYBOZU_TEST_ASSERT(DS::precompute(pre, pp));
		CubicCircuit<F> bad = c;
		bad.y = F(36);
		DS d3;
		CYBOZU_TEST_ASSERT(!d3.prove(pp, pk, bad, 0, &pre));
		CYBOZU_TEST_ASSERT(pre.isReady());
		// a pair for other parameters is rejected
		pre.digest[0] ^= 1;
		CYBOZU_TEST_ASSERT(!d3.prove(pp, pk, c, 0, &pre));
		CYBOZU_TEST_ASSERT(pre.isReady());
		pre.digest[0] ^= 1;
		CYBOZU_TEST_ASSERT(d3.prove(pp, pk, c, 0, &pre));
		CYBOZU_TEST_ASSERT(d3.verify(vk, pp, X));
		CYBOZU_TEST_ASSERT(!pre.isReady());
	}
	// wrong public input
	std::vector<F> X2(1, F(36));
	CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
	CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, std::vector<F>()));
	// a wrong witness fails at prove (the constraints are not satisfied)
	c.y = F(36);
	DS ds2;
	CYBOZU_TEST_ASSERT(!ds2.prove(pp, pk, c));
	// another x gives another proof of the same statement
	c.set(F(3));
	DS ds3;
	CYBOZU_TEST_ASSERT(ds3.prove(pp, pk, c));
	CYBOZU_TEST_ASSERT(ds3.verify(vk, pp, X));
	CYBOZU_TEST_ASSERT(!(ds3 == ds)); // randomized
	CYBOZU_TEST_ASSERT(ds3.commW != ds.commW); // the blinded commitment hides W
	// serialize
	std::vector<uint8_t> buf(ds.getSerializedByteSize());
	CYBOZU_TEST_EQUAL(ds.serialize(buf.data(), buf.size()), buf.size());
	DS ds4;
	CYBOZU_TEST_ASSERT(ds4.deserialize(buf.data(), buf.size()));
	CYBOZU_TEST_ASSERT(ds4 == ds);
	CYBOZU_TEST_ASSERT(ds4.verify(vk, pp, X));
	CYBOZU_TEST_ASSERT(!ds4.deserialize(buf.data(), buf.size() - 1));
	{
		// an extra byte is rejected
		std::vector<uint8_t> b = buf;
		b.push_back(0);
		CYBOZU_TEST_ASSERT(!ds4.deserialize(b.data(), b.size()));
	}
	// pp serialize
	std::vector<uint8_t> pbuf(pp.getSerializedByteSize());
	CYBOZU_TEST_EQUAL(pp.serialize(pbuf.data(), pbuf.size()), pbuf.size());
	PP pp2;
	CYBOZU_TEST_ASSERT(pp2.deserialize(pbuf.data(), pbuf.size()));
	CYBOZU_TEST_ASSERT(pp2 == pp);
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp2, X));
	{
		// keySize is that of the padded shape
		R1CSShape<F> P;
		pp.shape.getPadded(P);
		CYBOZU_TEST_EQUAL(pp.keySize(false), P.numCons);
		CYBOZU_TEST_EQUAL(pp.keySize(true), P.sparkSize());
	}
	printf("cubic proof %zu bytes pp %zu bytes\n", buf.size(), pbuf.size());
}

CYBOZU_TEST_AUTO(cubic)
{
	testCubic<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testCubic<GrumpkinEngine>();
#endif
}

/*
	the forgery by the empty round polynomials (fixed by a1bbbd5) : a proof of an arbitrary public input without a witness.
	SumcheckProof::verify replaced the claim by 0 for an empty round polynomial, so all the three sum-checks end with e = 0.
	outer : claimAz = claimBz = claimCz = evalE = 0
	inner : evalW is chosen after ry such that z~(ry) = 0
	batch : evalsBatch = (0, 0)
	All the commitments and the blinding factors are zero, so the folded commitment is zero and the zero polynomial is opened honestly.
	The proof satisfies all the checks of the verifier except those of the round polynomials.
*/
template<class E>
void testForgeEmptyRound()
{
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DirectSNARKT<E> DS;
	typedef typename DS::PP PP;
	typedef RelaxedR1CSSNARK<E> SN;
	CubicCircuit<F> c;
	c.set(F(3));
	PP pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp));
	// the statement which the forger has no witness of
	std::vector<F> X(1, F(12345));
	DS ds;
	ds.commW.clear();
	ds.Ur.commW.clear();
	ds.Ur.commE.clear();
	ds.Ur.u = 7;
	ds.Ur.X.clear();
	ds.T.clear();
	ds.blindW.clear();
	ds.blindE.clear();
	F zero;
	zero.clear();
	// the folded instance which the verifier computes
	RelaxedR1CSInstance<E> Un;
	{
		RelaxedR1CSInstance<E> U1;
		R1CSInstance<E> u;
		u.commW = ds.commW;
		u.X = X;
		U1.setFromR1CS(u);
		RelaxedR1CSInstance<E> Uz = ds.Ur;
		Uz.X.assign(pp.shape.numIO, zero);
		DS::NIFS::verify(Un, pp.digestF, U1, Uz, ds.T);
		Un.derandomize(pp.ck.h, ds.blindW, ds.blindE);
	}
	// the transcript of RelaxedR1CSSNARK::verify with the empty round polynomials
	const R1CSShape<F>& S = vk.vk.S;
	const size_t nx = log2ceil(S.numCons);
	const size_t nvLog = log2ceil(S.numVars);
	const size_t ny = nvLog + 1;
	const size_t n = (std::max)(nvLog, nx);
	typename SN::Proof& pr = ds.snark;
	Transcript<F> T("RelaxedR1CSSNARK");
	T.absorb("vk", vk.vk.digest);
	T.absorb("U", Un);
	std::vector<F> tau(nx);
	T.squeeze("t", tau.data(), nx);
	const std::vector<F> empty;
	struct Local {
		static void rounds(std::vector<F>& r, size_t n, Transcript<F>& T)
		{
			const std::vector<F> empty;
			r.resize(n);
			for (size_t j = 0; j < n; j++) {
				T.absorb("p", empty);
				T.squeeze("c", r[j]);
			}
		}
	};
	std::vector<F> rx, ry, rb;
	pr.scOuter.polys.assign(nx, empty);
	Local::rounds(rx, nx, T);
	pr.claimAz.clear();
	pr.claimBz.clear();
	pr.claimCz.clear();
	pr.evalE.clear();
	{
		const F v[4] = { pr.claimAz, pr.claimBz, pr.claimCz, pr.evalE };
		T.absorb("claims_outer", v, 4);
	}
	F r;
	T.squeeze("r", r);
	pr.scInner.polys.assign(ny, empty);
	Local::rounds(ry, ny, T);
	// (1 - ry[0]) evalW + ry[0] (u, X)~(ry[1..]) = 0
	{
		std::vector<F> uX(1 + Un.X.size());
		uX[0] = Un.u;
		for (size_t i = 0; i < Un.X.size(); i++) uX[1 + i] = Un.X[i];
		const F evalX = SparsePoly<F>::evaluate(nvLog, uX.data(), uX.size(), ry.data() + 1);
		F d = F(1) - ry[0];
		F::inv(d, d);
		pr.evalW = -(ry[0] * evalX) * d;
	}
	T.absorb("w", pr.evalW);
	T.squeeze("r", r);
	pr.scBatch.polys.assign(n, empty);
	Local::rounds(rb, n, T);
	pr.evalsBatch.assign(2, zero);
	T.absorb("l", pr.evalsBatch);
	F cc;
	T.squeeze("c", cc);
	G comm;
	G::mul(comm, Un.commE, cc);
	comm += Un.commW;
	CYBOZU_TEST_ASSERT(comm.isZero());
	const std::vector<F> poly(size_t(1) << n, zero);
	typename IPA<G>::ProverKey ipk;
	CYBOZU_TEST_ASSERT(IPA<G>::prove(pr.ee, pp.ck, ipk, T, comm, poly, rb, zero));
	CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X));
	// each sum-check rejects the empty round polynomials by itself
	F e;
	std::vector<F> rr;
	Transcript<F> T2("test");
	CYBOZU_TEST_ASSERT(!pr.scOuter.verify(e, rr, zero, nx, 3, T2));
	CYBOZU_TEST_ASSERT(!pr.scInner.verify(e, rr, zero, ny, 2, T2));
	CYBOZU_TEST_ASSERT(!pr.scBatch.verify(e, rr, zero, n, 2, T2));
}

// the sizes in the header of the parameters are checked before any allocation of the padded size
CYBOZU_TEST_AUTO(ppHeader)
{
	typedef mcl::Fr Fr;
	const uint32_t row[1] = { 0 };
	const uint32_t col[1] = { 0 };
	const Fr val[1] = { Fr(1) };
	const struct {
		uint32_t numCons;
		uint32_t numVars;
		uint32_t numIO;
		bool ok;
	} tbl[] = {
		{ 1, 4, 1, true },
		{ 4, 3, 3, true },
		{ 1, 8, 1, false }, // the key is short
		{ 1, uint32_t(1) << 30, 1, false },
		{ 1, uint32_t(1) << 31, 1, false },
		{ 1, (uint32_t(1) << 31) + 1, 1, false }, // the padded size does not fit uint32_t
		{ 1, 0xfffffff0, 1, false },
		{ 1, 0, 1, false },
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.shape.set(tbl[i].numCons, tbl[i].numVars, tbl[i].numIO, row, col, val, 1, row, col, val, 1, row, col, val, 1));
		CYBOZU_TEST_ASSERT(pp.ck.setup("mzkp.direct.ck", 4));
		pp.computeDigest();
		std::vector<uint8_t> buf(pp.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(pp.serialize(buf.data(), buf.size()), buf.size());
		DirectPublicParams q;
		CYBOZU_TEST_EQUAL(q.deserialize(buf.data(), buf.size()), tbl[i].ok);
	}
}

CYBOZU_TEST_AUTO(forgeEmptyRound)
{
	testForgeEmptyRound<BnEngine>();
#if MCL_USE_GRUMPKIN != 0
	testForgeEmptyRound<GrumpkinEngine>();
#endif
}

template<class DS>
void testPreimage(const char *name, const DirectPublicParams& pp, const PreimageCircuit& c)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp));
	clk.end();
	double tSetup = msec(clk);
	DS ds;
	std::vector<F> X;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, c, &X));
	clk.end();
	double tProve = msec(clk);
	CYBOZU_TEST_EQUAL(X.size(), 1u);
	CYBOZU_TEST_EQUAL(X[0], c.h);
	clk.clear();
	clk.begin();
	bool ok = ds.verify(vk, pp, X);
	clk.end();
	CYBOZU_TEST_ASSERT(ok);
	double tVerify = msec(clk);
	std::vector<uint8_t> buf(ds.getSerializedByteSize());
	CYBOZU_TEST_EQUAL(ds.serialize(buf.data(), buf.size()), buf.size());
	printf("%s : numCons %u numVars %u : setup %.1f msec prove %.1f msec verify %.2f msec proof %zu bytes\n", name, pp.numCons(), pp.numVars(), tSetup, tProve, tVerify, buf.size());
	// wrong h
	std::vector<F> X2 = X;
	X2[0] += F(1);
	CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
	// tampered proof
	for (size_t pos = 8; pos < buf.size(); pos += buf.size() / 7) {
		std::vector<uint8_t> b = buf;
		b[pos] ^= 1;
		DS ds2;
		if (!ds2.deserialize(b.data(), b.size())) continue; // an invalid point
		CYBOZU_TEST_ASSERT(!ds2.verify(vk, pp, X));
	}
}

CYBOZU_TEST_AUTO(preimage)
{
	PreimageCircuit c;
	c.set(4, 16); // 4 elements, 16 hashes
	{
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(c));
		testPreimage<DirectSNARK>("IPA", pp, c);
		KZGSRS srs;
		srs.setupInsecure(pp.keySize(false));
		DirectPublicParams ppk;
		CYBOZU_TEST_ASSERT(ppk.setupKZG(c, srs));
		CYBOZU_TEST_ASSERT(ppk.isKZG());
		testPreimage<DirectSNARKKZGc2>("HyperKZGc2", ppk, c);
		testPreimage<DirectSNARKKZGc1>("HyperKZGc1", ppk, c);
		// the Pedersen key is smaller than sparkSize : the preprocessing setup fails
		DirectSNARKPPc2::ProverKey pk;
		DirectSNARKPPc2::VerifierKey vk;
		CYBOZU_TEST_ASSERT(!DirectSNARKPPc2::setup(pk, vk, ppk));
		KZGSRS srs2;
		srs2.setupInsecure(pp.keySize(true));
		DirectPublicParams ppp;
		CYBOZU_TEST_ASSERT(ppp.setupKZG(c, srs2, true));
		printf("preprocessing key %zu points\n", ppp.ck.size());
		testPreimage<DirectSNARKPPc2>("preprocessing c2", ppp, c);
		testPreimage<DirectSNARKPPc1>("preprocessing c1", ppp, c);
		// convertKeys : the keys of the other opening are made without the preprocessing
		{
			std::vector<F> X;
			DirectSNARKPPc2::ProverKey pk2;
			DirectSNARKPPc2::VerifierKey vk2;
			CYBOZU_TEST_ASSERT(DirectSNARKPPc2::setup(pk2, vk2, ppp));
			DirectSNARKPPc2 d2;
			CYBOZU_TEST_ASSERT(d2.prove(ppp, pk2, c, &X));
			CYBOZU_TEST_ASSERT(d2.verify(vk2, ppp, X));
			DirectSNARKPPc1::ProverKey pk1;
			DirectSNARKPPc1::VerifierKey vk1;
			CYBOZU_TEST_ASSERT(DirectSNARKPPc1::convertKeys(pk1, vk1, pk2, vk2, ppp));
			DirectSNARKPPc1 d1;
			CYBOZU_TEST_ASSERT(d1.prove(ppp, pk1, c));
			CYBOZU_TEST_ASSERT(d1.verify(vk1, ppp, X));
			CYBOZU_TEST_ASSERT(d1.getSerializedByteSize() < d2.getSerializedByteSize());
			// and back
			DirectSNARKPPc2::ProverKey pk3;
			DirectSNARKPPc2::VerifierKey vk3;
			CYBOZU_TEST_ASSERT(DirectSNARKPPc2::convertKeys(pk3, vk3, pk1, vk1, ppp));
			CYBOZU_TEST_ASSERT(d2.verify(vk3, ppp, X));
			DirectSNARKPPc2 d3;
			CYBOZU_TEST_ASSERT(d3.prove(ppp, pk3, c));
			CYBOZU_TEST_ASSERT(d3.verify(vk3, ppp, X));
			// a Pedersen key can not be converted to a KZG one
			DirectSNARK::ProverKey pk0;
			DirectSNARK::VerifierKey vk0;
			CYBOZU_TEST_ASSERT(DirectSNARK::setup(pk0, vk0, pp));
			DirectSNARKKZGc1::ProverKey pk4;
			DirectSNARKKZGc1::VerifierKey vk4;
			CYBOZU_TEST_ASSERT(!DirectSNARKKZGc1::convertKeys(pk4, vk4, pk0, vk0, pp));
			DirectSNARK d0;
			CYBOZU_TEST_ASSERT(d0.prove(pp, pk0, c));
			CYBOZU_TEST_ASSERT(d0.verify(vk0, pp, X));
		}
		// the public parameters do not depend on the values
		PreimageCircuit c2;
		c2.set(4, 16);
		DirectPublicParams pp2;
		CYBOZU_TEST_ASSERT(pp2.setup(c2));
		CYBOZU_TEST_ASSERT(pp2 == pp);
		testPreimage<DirectSNARK>("IPA (other witness)", pp, c2);
	}
}

// a larger circuit for timing
CYBOZU_TEST_AUTO(large)
{
	PreimageCircuit c;
	c.set(1, 50); // about 20k constraints
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	testPreimage<DirectSNARK>("IPA 50 hashes", pp, c);
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	DirectPublicParams ppk;
	CYBOZU_TEST_ASSERT(ppk.setupKZG(c, srs));
	testPreimage<DirectSNARKKZGc2>("HyperKZGc2 50 hashes", ppk, c);
	testPreimage<DirectSNARKKZGc1>("HyperKZGc1 50 hashes", ppk, c);
#ifdef NDEBUG // too slow for -O0 with the sanitizer (make test DEBUG=1). The preprocessing is tested by preimage.
	// the preprocessing key has 2^20 points (nnz is large : the MDS of Poseidon is dense)
	KZGSRS srs2;
	srs2.setupInsecure(pp.keySize(true));
	DirectPublicParams ppp;
	CYBOZU_TEST_ASSERT(ppp.setupKZG(c, srs2, true));
	printf("preprocessing key %zu points\n", ppp.ck.size());
	testPreimage<DirectSNARKPP>("preprocessing 50 hashes", ppp, c);
#endif
}
