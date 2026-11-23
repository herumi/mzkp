#include <mnova/mnova.hpp>
#include <mnova/hidden.hpp>
#include <mnova/bbs.hpp>
#include <cybozu/test.hpp>
#include <algorithm>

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

// the range of a hidden input
CYBOZU_TEST_AUTO(range)
{
	const size_t bits = 27;
	RangeCircuit vc(bits);
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(vc));
	printf("RangeCircuit bits=%zu : %u constraints\n", bits, pp.numCons());
	HiddenInputSNARK::ProverKey pk;
	HiddenInputSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HiddenInputSNARK::setup(pk, vk, pp));
	CommitmentKey<G> hk;
	hk.setup("range_test", 1);
	const struct {
		uint64_t lo, hi, x;
		bool ok;
	} tbl[] = {
		{ 0, 20061123, 19800229, true },
		{ 0, 20061123, 20061123, true },
		{ 0, 20061123, 20061124, false },
		{ 0, 20061123, 99999999, false },
		{ 0, 20061123, 0, true },
		{ 100, 200, 100, true },
		{ 100, 200, 200, true },
		{ 100, 200, 99, false },
		{ 100, 200, 201, false },
		{ 5, 5, 5, true },
		{ 6, 5, 5, false },
		{ 0, (uint64_t(1) << bits) - 1, (uint64_t(1) << bits) - 1, true },
		{ 0, uint64_t(1) << bits, 0, false },
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		const F lo = tbl[i].lo, hi = tbl[i].hi, x = tbl[i].x;
		RangeCircuit c(bits, lo, hi, x);
		F t;
		t.setByCSPRNG();
		HiddenInputSNARK snark;
		std::vector<F> Xpub, X;
		G commX, expected;
		CYBOZU_TEST_EQUAL(snark.prove(pp, pk, hk, c, t, &Xpub, &commX), tbl[i].ok);
		if (!tbl[i].ok) continue;
		CYBOZU_TEST_ASSERT(hk.commit(expected, &x, 1, t));
		CYBOZU_TEST_EQUAL(commX, expected);
		RangeCircuit::makeX(X, lo, hi);
		CYBOZU_TEST_ASSERT(X == Xpub);
		CYBOZU_TEST_ASSERT(snark.verify(vk, pp, hk, X, commX));
		// another range
		RangeCircuit::makeX(X, lo, hi + 1);
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, X, commX));
		// the commitment of another value
		const F x2 = x + 1;
		CYBOZU_TEST_ASSERT(hk.commit(expected, &x2, 1, t));
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, Xpub, expected));
	}
	// a negative value (a large element of the field)
	{
		RangeCircuit c(bits, F(0), F(100), F(-1));
		HiddenInputSNARK snark;
		CYBOZU_TEST_ASSERT(!snark.prove(pp, pk, hk, c, F(1)));
	}
}

// the BBS proof with the commitment of hidden messages
CYBOZU_TEST_AUTO(bbsCommit)
{
	const char *nonce = "nonce";
	const size_t nonceSize = strlen(nonce);
	const size_t n = 4;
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
	// all the pairs of the disjoint sets (disclosed, committed) where the committed set is not empty
	size_t count = 0;
	for (size_t dmask = 0; dmask < (size_t(1) << n); dmask++) {
		for (size_t cmask = 1; cmask < (size_t(1) << n); cmask++) {
			std::vector<size_t> disc, com;
			std::vector<F> dm, cm;
			for (size_t i = 0; i < n; i++) {
				if ((dmask >> i) & 1) {
					disc.push_back(i);
					dm.push_back(m[i]);
				}
				if ((cmask >> i) & 1) {
					com.push_back(i);
					cm.push_back(m[i]);
				}
			}
			const size_t dn = disc.size(), cn = com.size();
			CommitmentKey<G> hk;
			hk.setup("bbs_commit_test", cn);
			F t;
			t.setByCSPRNG();
			bbs::Proof prf;
			const bool disjoint = (dmask & cmask) == 0;
			CYBOZU_TEST_EQUAL(prf.proveWithCommitment(params, pub, sig, m.data(), n, s, disc.data(), dn, nonce, nonceSize, hk, com.data(), cn, t), disjoint);
			if (!disjoint) continue;
			count++;
			G expected;
			CYBOZU_TEST_ASSERT(hk.commit(expected, cm.data(), cn, t));
			CYBOZU_TEST_ASSERT(prf.hasCommit);
			CYBOZU_TEST_EQUAL(prf.commX, expected);
			CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
			// it is not a proof without the commitment
			CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			// the commitment of another value / another blinding factor
			{
				bbs::Proof bad = prf;
				std::vector<F> cm2 = cm;
				cm2[cn - 1] += 1;
				CYBOZU_TEST_ASSERT(hk.commit(bad.commX, cm2.data(), cn, t));
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				CYBOZU_TEST_ASSERT(hk.commit(bad.commX, cm.data(), cn, t + 1));
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				bad = prf;
				bad.zt += 1;
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				bad = prf;
				bad.zm[0] += 1;
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
			}
			// another key, other indexes of the committed messages
			{
				CommitmentKey<G> hk2;
				hk2.setup("bbs_commit_test2", cn);
				CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk2, com.data(), cn));
				for (size_t i = 0; i < n; i++) {
					if (((dmask | cmask) >> i) & 1) continue;
					// another hidden message at the last position
					std::vector<size_t> com2 = com;
					com2[cn - 1] = i;
					std::sort(com2.begin(), com2.end());
					CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com2.data(), cn));
				}
				if (dn > 0) {
					// a disclosed message as a committed one
					std::vector<size_t> com2 = com;
					com2[0] = disc[0];
					std::sort(com2.begin(), com2.end());
					CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com2.data(), cn));
				}
				CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn - 1));
			}
			// another nonce, another disclosed message
			CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize - 1, hk, com.data(), cn));
			if (dn > 0) {
				std::vector<F> bad = dm;
				bad[0] += 1;
				CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, bad.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
			}
			// the serialization
			{
				std::vector<uint8_t> buf(prf.getSerializedByteSize());
				CYBOZU_TEST_EQUAL(prf.serialize(buf.data(), buf.size()), buf.size());
				bbs::Proof t2;
				CYBOZU_TEST_EQUAL(t2.deserialize(buf.data(), buf.size()), buf.size());
				CYBOZU_TEST_ASSERT(t2 == prf);
				CYBOZU_TEST_ASSERT(t2.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
			}
			// the size of the key
			{
				CommitmentKey<G> hk2;
				hk2.setup("bbs_commit_test", cn + 1);
				bbs::Proof p2;
				CYBOZU_TEST_ASSERT(!p2.proveWithCommitment(params, pub, sig, m.data(), n, s, disc.data(), dn, nonce, nonceSize, hk2, com.data(), cn, t));
			}
		}
	}
	CYBOZU_TEST_EQUAL(count, 65u); // 3^4 - 2^4
	// a proof without the commitment is not accepted as one with it
	{
		CommitmentKey<G> hk;
		hk.setup("bbs_commit_test", 1);
		const size_t com[] = { 0 };
		bbs::Proof prf;
		CYBOZU_TEST_ASSERT(prf.prove(params, pub, sig, m.data(), n, s, 0, 0, nonce, nonceSize));
		CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 1));
		prf.hasCommit = true;
		CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 1));
	}
}

/*
	a predicate on a hidden message : the BBS proof commits the message and HiddenInputSNARK proves its range
*/
CYBOZU_TEST_AUTO(bbsRange)
{
	const char *nonce = "nonce";
	const size_t nonceSize = strlen(nonce);
	const size_t n = 3, bits = 27;
	bbs::Params params;
	params.setup(n);
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	sec.init();
	sec.getPublicKey(pub, params);
	F m[n], s;
	m[0].setByCSPRNG();
	m[1] = 19800229;
	m[2].setByCSPRNG();
	s.setByCSPRNG();
	G C;
	CYBOZU_TEST_ASSERT(params.commit(C, m, n, s));
	bbs::Signature sig;
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, C));
	// the parameters of the predicate
	CommitmentKey<G> hk;
	hk.setup("mnova.bbs.pred", 1);
	RangeCircuit vc(bits);
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(vc));
	HiddenInputSNARK::ProverKey pk;
	HiddenInputSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HiddenInputSNARK::setup(pk, vk, pp));
	const size_t com[] = { 1 };
	const F lo = 0, hi = 20061123;
	// the prover
	F t;
	t.setByCSPRNG();
	bbs::Proof prf;
	CYBOZU_TEST_ASSERT(prf.proveWithCommitment(params, pub, sig, m, n, s, 0, 0, nonce, nonceSize, hk, com, 1, t));
	HiddenInputSNARK snark;
	G commX;
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, hk, RangeCircuit(bits, lo, hi, m[1]), t, 0, &commX));
	CYBOZU_TEST_EQUAL(commX, prf.commX);
	// the verifier
	std::vector<F> X;
	RangeCircuit::makeX(X, lo, hi);
	CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 1));
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, hk, X, prf.commX));
	printf("bbs proof with a commitment %zu bytes, the range proof %zu bytes\n", prf.getSerializedByteSize(), snark.getSerializedByteSize());
	// the range proof of another value does not fit the commitment of the BBS proof
	{
		F t2;
		t2.setByCSPRNG();
		HiddenInputSNARK s2;
		G c2;
		CYBOZU_TEST_ASSERT(s2.prove(pp, pk, hk, RangeCircuit(bits, lo, hi, F(19000101)), t2, 0, &c2));
		CYBOZU_TEST_ASSERT(s2.verify(vk, pp, hk, X, c2));
		CYBOZU_TEST_ASSERT(!s2.verify(vk, pp, hk, X, prf.commX));
		bbs::Proof bad = prf;
		bad.commX = c2;
		CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 1));
	}
	// the signed value is out of the range
	{
		const F hi2 = 19800228;
		HiddenInputSNARK s2;
		CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk, RangeCircuit(bits, lo, hi2, m[1]), t));
	}
}

// the issuer adds its messages and the holder proves the ranges of two hidden messages by a circuit
CYBOZU_TEST_AUTO(bbsIssuerMsg)
{
	const char *nonce = "nonce";
	const size_t nonceSize = strlen(nonce);
	const size_t n = 5, hn = 3, bits = 27;
	bbs::Params params;
	params.setup(n);
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	sec.init();
	sec.getPublicKey(pub, params);
	CommitmentKey<G> sub;
	CYBOZU_TEST_ASSERT(!params.getSubKey(sub, n + 1));
	CYBOZU_TEST_ASSERT(params.getSubKey(sub, hn));
	CYBOZU_TEST_EQUAL(sub.size(), hn);
	// the holder commits m[0..hn) and the issuer sets m[hn..n)
	F m[n], s;
	m[0].setByCSPRNG();
	m[1] = 19800229;
	m[2].setByCSPRNG();
	m[3].setByCSPRNG();
	m[4] = 20261223;
	s.setByCSPRNG();
	G C, C2;
	CYBOZU_TEST_ASSERT(sub.commit(C, m, hn, s));
	bbs::Signature sig;
	CYBOZU_TEST_ASSERT(!sig.blindSign(params, sec, C, m, n + 1));
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, C, m + hn, n - hn));
	CYBOZU_TEST_ASSERT(sig.verify(params, pub, m, n, s));
	CYBOZU_TEST_ASSERT(params.commit(C2, m, n, s));
	CYBOZU_TEST_ASSERT(sig.verifyCommitted(params, pub, C2));
	CYBOZU_TEST_ASSERT(!sig.verifyCommitted(params, pub, C));
	for (size_t i = 0; i < n; i++) {
		F m2[n];
		for (size_t j = 0; j < n; j++) m2[j] = m[j];
		m2[i] += 1;
		CYBOZU_TEST_ASSERT(!sig.verify(params, pub, m2, n, s));
	}
	// no message of the issuer
	{
		bbs::Signature sig2;
		CYBOZU_TEST_ASSERT(params.commit(C2, m, n, s));
		CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec, C2, 0, 0));
		CYBOZU_TEST_ASSERT(sig2.verify(params, pub, m, n, s));
	}
	// the ranges of m[1] and m[4]
	CommitmentKey<G> hk;
	hk.setup("mnova.bbs.pred2", 2);
	RangeCircuit vc(bits, 2);
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(vc));
	printf("RangeCircuit bits=%zu n=2 : %u constraints\n", bits, pp.numCons());
	HiddenInputSNARK::ProverKey pk;
	HiddenInputSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HiddenInputSNARK::setup(pk, vk, pp));
	const size_t com[] = { 1, 4 };
	const F x[] = { m[1], m[4] };
	const F lo[] = { F(0), F(20261123) };
	const F hi[] = { F(20061123), F(99999999) };
	F t;
	t.setByCSPRNG();
	bbs::Proof prf;
	CYBOZU_TEST_ASSERT(prf.proveWithCommitment(params, pub, sig, m, n, s, 0, 0, nonce, nonceSize, hk, com, 2, t));
	HiddenInputSNARK snark;
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, hk, RangeCircuit(bits, lo, hi, x, 2), t));
	std::vector<F> X;
	RangeCircuit::makeX(X, lo, hi, 2);
	CYBOZU_TEST_EQUAL(X.size(), 4u);
	CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 2));
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, hk, X, prf.commX));
	printf("bbs proof with a commitment of two messages %zu bytes, the range proof %zu bytes\n", prf.getSerializedByteSize(), snark.getSerializedByteSize());
	// each bound
	for (size_t i = 0; i < X.size(); i++) {
		std::vector<F> X2 = X;
		X2[i] += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, X2, prf.commX));
	}
	// each value is on the boundary or out of the range
	for (size_t i = 0; i < 2; i++) {
		for (int k = 0; k < 4; k++) {
			F lo2[] = { lo[0], lo[1] };
			F hi2[] = { hi[0], hi[1] };
			// k = 0 : lo = x, 1 : hi = x, 2 : lo = x + 1, 3 : hi = x - 1
			if (k == 0) lo2[i] = x[i];
			if (k == 1) hi2[i] = x[i];
			if (k == 2) lo2[i] = x[i] + 1;
			if (k == 3) hi2[i] = x[i] - 1;
			HiddenInputSNARK s2;
			const bool ok = s2.prove(pp, pk, hk, RangeCircuit(bits, lo2, hi2, x, 2), t);
			CYBOZU_TEST_EQUAL(ok, k < 2);
			if (!ok) continue;
			RangeCircuit::makeX(X, lo2, hi2, 2);
			CYBOZU_TEST_ASSERT(s2.verify(vk, pp, hk, X, prf.commX));
		}
	}
	// the swapped values do not fit the commitment
	{
		const F x2[] = { F(20000101), m[4] };
		HiddenInputSNARK s2;
		G c2;
		CYBOZU_TEST_ASSERT(s2.prove(pp, pk, hk, RangeCircuit(bits, lo, hi, x2, 2), t, 0, &c2));
		RangeCircuit::makeX(X, lo, hi, 2);
		CYBOZU_TEST_ASSERT(s2.verify(vk, pp, hk, X, c2));
		CYBOZU_TEST_ASSERT(!s2.verify(vk, pp, hk, X, prf.commX));
	}
	// the sizes of the vectors are inconsistent
	{
		RangeCircuit bad(bits, lo, hi, x, 2);
		bad.hi.pop_back();
		HiddenInputSNARK s2;
		CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk, bad, t));
	}
}
