#include <mnova/mnova.hpp>
#include <mnova/direct.hpp>
#include <cybozu/test.hpp>
#include <cybozu/benchmark.hpp>
#include <stdio.h>
#include <stdlib.h>

using namespace mnova;
typedef mcl::Fr F;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 3e6; }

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
	CYBOZU_TEST_EQUAL(ds4.deserialize(buf.data(), buf.size()), buf.size());
	CYBOZU_TEST_ASSERT(ds4 == ds);
	CYBOZU_TEST_ASSERT(ds4.verify(vk, pp, X));
	CYBOZU_TEST_EQUAL(ds4.deserialize(buf.data(), buf.size() - 1), 0u);
	// pp serialize
	std::vector<uint8_t> pbuf(pp.getSerializedByteSize());
	CYBOZU_TEST_EQUAL(pp.serialize(pbuf.data(), pbuf.size()), pbuf.size());
	PP pp2;
	CYBOZU_TEST_EQUAL(pp2.deserialize(pbuf.data(), pbuf.size()), pbuf.size());
	CYBOZU_TEST_ASSERT(pp2 == pp);
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp2, X));
	printf("cubic proof %zu bytes pp %zu bytes\n", buf.size(), pbuf.size());
}

CYBOZU_TEST_AUTO(cubic)
{
	testCubic<BnEngine>();
	testCubic<GrumpkinEngine>();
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
		if (ds2.deserialize(b.data(), b.size()) == 0) continue; // an invalid point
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
		testPreimage<DirectSNARKKZG>("HyperKZG", ppk, c);
		testPreimage<DirectSNARKKZGc1>("HyperKZGc1", ppk, c);
		// the Pedersen key is smaller than sparkSize : the preprocessing setup fails
		DirectSNARKPP::ProverKey pk;
		DirectSNARKPP::VerifierKey vk;
		CYBOZU_TEST_ASSERT(!DirectSNARKPP::setup(pk, vk, ppk));
		KZGSRS srs2;
		srs2.setupInsecure(pp.keySize(true));
		DirectPublicParams ppp;
		CYBOZU_TEST_ASSERT(ppp.setupKZG(c, srs2, true));
		printf("preprocessing key %zu points\n", ppp.ck.size());
		testPreimage<DirectSNARKPP>("preprocessing", ppp, c);
		testPreimage<DirectSNARKPPc1>("preprocessing1", ppp, c);
		// convertKeys : the keys of the other opening are made without the preprocessing
		{
			std::vector<F> X;
			DirectSNARKPP::ProverKey pk2;
			DirectSNARKPP::VerifierKey vk2;
			CYBOZU_TEST_ASSERT(DirectSNARKPP::setup(pk2, vk2, ppp));
			DirectSNARKPP d2;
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
			DirectSNARKPP::ProverKey pk3;
			DirectSNARKPP::VerifierKey vk3;
			CYBOZU_TEST_ASSERT(DirectSNARKPP::convertKeys(pk3, vk3, pk1, vk1, ppp));
			CYBOZU_TEST_ASSERT(d2.verify(vk3, ppp, X));
			DirectSNARKPP d3;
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
	testPreimage<DirectSNARKKZG>("HyperKZG 50 hashes", ppk, c);
	testPreimage<DirectSNARKKZGc1>("HyperKZGc1 50 hashes", ppk, c);
	// the preprocessing key has 2^20 points (nnz is large : the MDS of Poseidon is dense)
	KZGSRS srs2;
	srs2.setupInsecure(pp.keySize(true));
	DirectPublicParams ppp;
	CYBOZU_TEST_ASSERT(ppp.setupKZG(c, srs2, true));
	printf("preprocessing key %zu points\n", ppp.ck.size());
	testPreimage<DirectSNARKPP>("preprocessing 50 hashes", ppp, c);
}
