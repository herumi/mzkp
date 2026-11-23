#include <mnova/mnova.hpp>
#include <mnova/hidden.hpp>
#include <mnova/bbs.hpp>
#include <cybozu/test.hpp>

using namespace mnova;
typedef mcl::Fr F;
typedef mcl::G1 G;
typedef Lin<F> L;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

/*
	X = (a, b, x, y) : a = x y, b = x^(2^n) + y
	x and y are hidden if the key has two generators (y only if one).
*/
struct TestCircuit : Circuit<F> {
	size_t n;
	F a, b, x, y;
	explicit TestCircuit(size_t _n = 10) : n(_n)
	{
		a.clear();
		b.clear();
		x.clear();
		y.clear();
	}
	void set(const F& _x, const F& _y)
	{
		x = _x;
		y = _y;
		a = x * y;
		F t = x;
		for (size_t i = 0; i < n; i++) F::sqr(t, t);
		b = t + y;
	}
	void getX(std::vector<F>& X) const
	{
		X.clear();
		X.push_back(a);
		X.push_back(b);
		X.push_back(x);
		X.push_back(y);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		const L la = cs.allocInputLin(a);
		const L lb = cs.allocInputLin(b);
		const L lx = cs.allocInputLin(x);
		const L ly = cs.allocInputLin(y);
		cs.enforce(lx, ly, la);
		L t = lx;
		for (size_t i = 0; i < n; i++) cs.sqr(t, t);
		cs.assertEqual(t + ly, lb);
		return true;
	}
};

template<class S>
void testSnark(const char *name, const KZGSRS *srs, size_t k)
{
	TestCircuit vc;
	DirectPublicParams pp;
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	CommitmentKey<G> hk;
	hk.setup("hidden_test", k);

	TestCircuit c;
	F x, y, rX;
	x.setByCSPRNG();
	y.setByCSPRNG();
	rX.setByCSPRNG();
	c.set(x, y);
	std::vector<F> X;
	c.getX(X);
	const size_t numPub = X.size() - k;
	G expected;
	CYBOZU_TEST_ASSERT(hk.commit(expected, X.data() + numPub, k, rX));

	S snark;
	std::vector<F> Xpub;
	G commX;
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, hk, c, rX, &Xpub, &commX));
	CYBOZU_TEST_EQUAL(Xpub.size(), numPub);
	for (size_t i = 0; i < numPub; i++) CYBOZU_TEST_EQUAL(Xpub[i], X[i]);
	CYBOZU_TEST_EQUAL(commX, expected);
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, hk, Xpub, commX));
	printf("%s k=%zu proof %zu bytes\n", name, k, snark.getSerializedByteSize());
	// the folded hidden inputs are masked
	for (size_t i = 0; i < k; i++) CYBOZU_TEST_ASSERT(snark.Xh[i] != X[numPub + i]);
	// another public input
	for (size_t i = 0; i < numPub; i++) {
		std::vector<F> X2 = Xpub;
		X2[i] += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, X2, commX));
	}
	// the number of the public inputs
	{
		std::vector<F> X2 = Xpub;
		X2.push_back(X[numPub]);
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, X2, commX));
		if (numPub > 0) {
			X2 = Xpub;
			X2.pop_back();
			CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, X2, commX));
		}
	}
	// another commitment : another value, another blinding factor, the commitment by another key
	{
		std::vector<F> h(X.begin() + numPub, X.end());
		h[0] += 1;
		G C2;
		CYBOZU_TEST_ASSERT(hk.commit(C2, h.data(), k, rX));
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, Xpub, C2));
		CYBOZU_TEST_ASSERT(hk.commit(C2, X.data() + numPub, k, rX + 1));
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, Xpub, C2));
		CommitmentKey<G> hk2;
		hk2.setup("hidden_test2", k);
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk2, Xpub, commX));
		CYBOZU_TEST_ASSERT(hk2.commit(C2, X.data() + numPub, k, rX));
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk2, Xpub, C2));
		// the number of the hidden inputs
		hk2.setup("hidden_test", k + 1);
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk2, Xpub, commX));
	}
	// modified proofs
	{
		S bad = snark;
		bad.Xh[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
		bad = snark;
		bad.rXh += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
		bad = snark;
		bad.commXr += hk.h;
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
		// Xh and rXh are shifted consistently with the commitment, then the SNARK fails
		bad = snark;
		bad.Xh[0] += 1;
		G C2 = commX + hk.gen[0];
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, C2));
		bad = snark;
		bad.commW += pp.ck.h;
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
		bad = snark;
		bad.T += pp.ck.h;
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
		bad = snark;
		bad.Xh.push_back(F(0));
		CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	}
	// the serialization
	{
		std::vector<uint8_t> buf(snark.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(snark.serialize(buf.data(), buf.size()), buf.size());
		S t;
		CYBOZU_TEST_EQUAL(t.deserialize(buf.data(), buf.size()), buf.size());
		CYBOZU_TEST_ASSERT(t == snark);
		CYBOZU_TEST_ASSERT(t.verify(vk, pp, hk, Xpub, commX));
		CYBOZU_TEST_EQUAL(t.deserialize(buf.data(), buf.size() - 1), 0u);
	}
	// another proof of the same statement and the same commitment
	{
		S s2;
		G C2;
		CYBOZU_TEST_ASSERT(s2.prove(pp, pk, hk, c, rX, 0, &C2));
		CYBOZU_TEST_EQUAL(C2, commX);
		CYBOZU_TEST_ASSERT(s2.verify(vk, pp, hk, Xpub, commX));
		CYBOZU_TEST_ASSERT(!(s2 == snark));
		CYBOZU_TEST_ASSERT(s2.Xh[0] != snark.Xh[0]);
		CYBOZU_TEST_ASSERT(s2.rXh != snark.rXh);
	}
	// a wrong witness
	{
		TestCircuit bad = c;
		bad.y += 1;
		S s2;
		CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk, bad, rX));
	}
	// too many hidden inputs
	{
		CommitmentKey<G> hk2;
		hk2.setup("hidden_test", X.size() + 1);
		S s2;
		CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk2, c, rX));
	}
}

CYBOZU_TEST_AUTO(snark)
{
	TestCircuit c;
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	for (size_t k = 1; k <= 4; k++) {
		testSnark<HiddenInputSNARK>("hidden(IPA)", 0, k);
		testSnark<HiddenInputSNARKKZG>("hidden(HyperKZG)", &srs, k);
	}
}

// DirectSNARK is not changed by the option of the random pair
CYBOZU_TEST_AUTO(direct)
{
	TestCircuit vc;
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(vc));
	DirectSNARK::ProverKey pk;
	DirectSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DirectSNARK::setup(pk, vk, pp));
	TestCircuit c;
	c.set(F(3), F(5));
	DirectSNARK snark;
	std::vector<F> X;
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, X));
}

CYBOZU_TEST_AUTO(bbs)
{
	const size_t n = 4;
	bbs::Params params;
	params.setup(n);
	CYBOZU_TEST_EQUAL(params.numMsg(), n);
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	sec.init();
	sec.getPublicKey(pub, params);
	F m[n], s;
	for (size_t i = 0; i < n; i++) m[i].setByCSPRNG();
	s.setByCSPRNG();
	G C;
	CYBOZU_TEST_ASSERT(params.commit(C, m, n, s));
	CYBOZU_TEST_ASSERT(!params.commit(C, m, n - 1, s));
	bbs::Signature sig;
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, C));
	CYBOZU_TEST_ASSERT(sig.verifyCommitted(params, pub, C));
	CYBOZU_TEST_ASSERT(sig.verify(params, pub, m, n, s));
	// another message, another blinding factor, another key, a modified signature
	for (size_t i = 0; i < n; i++) {
		m[i] += 1;
		CYBOZU_TEST_ASSERT(!sig.verify(params, pub, m, n, s));
		m[i] -= 1;
	}
	CYBOZU_TEST_ASSERT(!sig.verify(params, pub, m, n, s + 1));
	CYBOZU_TEST_ASSERT(!sig.verify(params, pub, m, n - 1, s));
	{
		bbs::SecretKey sec2;
		bbs::PublicKey pub2;
		sec2.init();
		sec2.getPublicKey(pub2, params);
		CYBOZU_TEST_ASSERT(!sig.verify(params, pub2, m, n, s));
		bbs::Signature bad = sig;
		bad.e += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		bad = sig;
		bad.A += params.P1;
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		bad = sig;
		bad.A.clear();
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		bbs::Params p2;
		p2.setup(n, "mnova.bbs2");
		CYBOZU_TEST_ASSERT(!sig.verify(p2, pub, m, n, s));
	}
	// two signatures of the same commitment
	bbs::Signature sig2;
	CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec, C));
	CYBOZU_TEST_ASSERT(sig2.verify(params, pub, m, n, s));
	CYBOZU_TEST_ASSERT(sig2.e != sig.e);
}
