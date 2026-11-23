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

// the proof of the selective disclosure for all the subsets of the messages
CYBOZU_TEST_AUTO(bbsProof)
{
	const char *nonce = "nonce of the verifier";
	const size_t nonceSize = strlen(nonce);
	for (size_t n = 1; n <= 4; n++) {
		bbs::Params params;
		params.setup(n);
		bbs::SecretKey sec;
		bbs::PublicKey pub;
		sec.init();
		sec.getPublicKey(pub, params);
		std::vector<F> m(n);
		F s;
		for (size_t i = 0; i < n; i++) m[i].setByCSPRNG();
		s.setByCSPRNG();
		G C;
		CYBOZU_TEST_ASSERT(params.commit(C, m.data(), n, s));
		bbs::Signature sig;
		CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, C));
		for (size_t mask = 0; mask < (size_t(1) << n); mask++) {
			std::vector<size_t> disc;
			std::vector<F> dm;
			for (size_t i = 0; i < n; i++) {
				if ((mask >> i) & 1) {
					disc.push_back(i);
					dm.push_back(m[i]);
				}
			}
			const size_t dn = disc.size();
			bbs::Proof prf;
			CYBOZU_TEST_ASSERT(prf.prove(params, pub, sig, m.data(), n, s, disc.data(), dn, nonce, nonceSize));
			CYBOZU_TEST_EQUAL(prf.zm.size(), n - dn);
			CYBOZU_TEST_ASSERT(prf.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			if (mask == 0) printf("bbs proof n=%zu : %zu bytes (nothing is disclosed)\n", n, prf.getSerializedByteSize());
			// the signature itself does not appear
			CYBOZU_TEST_ASSERT(prf.Abar != sig.A);
			// another nonce
			CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize - 1));
			CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), disc.data(), dn, "Nonce of the verifier", nonceSize));
			// another disclosed message
			for (size_t i = 0; i < dn; i++) {
				std::vector<F> bad = dm;
				bad[i] += 1;
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub, bad.data(), disc.data(), dn, nonce, nonceSize));
			}
			// other sets of the indexes
			if (dn > 0) {
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), disc.data(), dn - 1, nonce, nonceSize));
				std::vector<size_t> bad = disc;
				bad[0] = n;
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), bad.data(), dn, nonce, nonceSize));
			}
			if (dn >= 2) {
				// not increasing
				std::vector<size_t> bad = disc;
				std::swap(bad[0], bad[1]);
				std::vector<F> bm = dm;
				std::swap(bm[0], bm[1]);
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub, bm.data(), bad.data(), dn, nonce, nonceSize));
				bad = disc;
				bad[1] = bad[0];
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), bad.data(), dn, nonce, nonceSize));
				bbs::Proof p2;
				CYBOZU_TEST_ASSERT(!p2.prove(params, pub, sig, m.data(), n, s, bad.data(), dn, nonce, nonceSize));
			}
			if (dn < n) {
				// a hidden message is claimed to be disclosed with another index set
				for (size_t i = 0; i < n; i++) {
					if ((mask >> i) & 1) continue;
					std::vector<size_t> d2;
					std::vector<F> m2;
					for (size_t j = 0; j < n; j++) {
						if (((mask >> j) & 1) || j == i) {
							d2.push_back(j);
							m2.push_back(m[j]);
						}
					}
					CYBOZU_TEST_ASSERT(!prf.verify(params, pub, m2.data(), d2.data(), d2.size(), nonce, nonceSize));
				}
			}
			// another public key, other parameters
			{
				bbs::SecretKey sec2;
				bbs::PublicKey pub2;
				sec2.init();
				sec2.getPublicKey(pub2, params);
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub2, dm.data(), disc.data(), dn, nonce, nonceSize));
				bbs::Params p2;
				p2.setup(n, "mnova.bbs2");
				CYBOZU_TEST_ASSERT(!prf.verify(p2, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			// modified proofs
			for (int k = 0; k < 10; k++) {
				bbs::Proof bad = prf;
				switch (k) {
				case 0: bad.Abar += params.P1; break;
				case 1: bad.Bbar += params.P1; break;
				case 2: bad.D += params.P1; break;
				case 3: bad.c += 1; break;
				case 4: bad.ze += 1; break;
				case 5: bad.zr1 += 1; break;
				case 6: bad.zr3 += 1; break;
				case 7: bad.zs += 1; break;
				case 8: if (bad.zm.empty()) continue; bad.zm[0] += 1; break;
				case 9: bad.Abar.clear(); bad.Bbar.clear(); break;
				}
				CYBOZU_TEST_ASSERT(!bad.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			// the serialization
			{
				std::vector<uint8_t> buf(prf.getSerializedByteSize());
				CYBOZU_TEST_EQUAL(prf.serialize(buf.data(), buf.size()), buf.size());
				bbs::Proof t;
				CYBOZU_TEST_EQUAL(t.deserialize(buf.data(), buf.size()), buf.size());
				CYBOZU_TEST_ASSERT(t == prf);
				CYBOZU_TEST_ASSERT(t.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_EQUAL(t.deserialize(buf.data(), buf.size() - 1), 0u);
			}
			// two proofs of the same signature share nothing
			{
				bbs::Proof p2;
				CYBOZU_TEST_ASSERT(p2.prove(params, pub, sig, m.data(), n, s, disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(p2.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(p2.Abar != prf.Abar);
				CYBOZU_TEST_ASSERT(p2.Bbar != prf.Bbar);
				CYBOZU_TEST_ASSERT(p2.D != prf.D);
				CYBOZU_TEST_ASSERT(p2.c != prf.c);
				CYBOZU_TEST_ASSERT(p2.zs != prf.zs);
			}
			// without a valid signature : a wrong message, a wrong blinding factor, a signature by another key
			{
				std::vector<F> m2 = m;
				m2[n - 1] += 1;
				std::vector<F> dm2;
				for (size_t i = 0; i < dn; i++) dm2.push_back(m2[disc[i]]);
				bbs::Proof p2;
				CYBOZU_TEST_ASSERT(p2.prove(params, pub, sig, m2.data(), n, s, disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(!p2.verify(params, pub, dm2.data(), disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(p2.prove(params, pub, sig, m.data(), n, s + 1, disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(!p2.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
				bbs::SecretKey sec2;
				sec2.init();
				bbs::Signature sig2;
				CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec2, C));
				CYBOZU_TEST_ASSERT(p2.prove(params, pub, sig2, m.data(), n, s, disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(!p2.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
		}
		// the number of the messages
		{
			bbs::Proof p2;
			CYBOZU_TEST_ASSERT(!p2.prove(params, pub, sig, m.data(), n - 1, s, 0, 0, nonce, nonceSize));
		}
	}
}
