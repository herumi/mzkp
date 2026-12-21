#include <mzkp/mzkp.hpp>
#include <mzkp/hidden.hpp>
// the BBS signature is available only for BLS12-381
#if MZKP_CURVE == 3
#include <mzkp/bbs.hpp>
#endif
#include <cybozu/test.hpp>
#include <algorithm>

using namespace mzkp;
typedef mcl::Fr F;
typedef mcl::G1 G;
typedef Lin<F> L;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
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
		CYBOZU_TEST_ASSERT(t.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(t == snark);
		CYBOZU_TEST_ASSERT(t.verify(vk, pp, hk, Xpub, commX));
		CYBOZU_TEST_ASSERT(!t.deserialize(buf.data(), buf.size() - 1));
		{
			// an extra byte is rejected
			std::vector<uint8_t> b = buf;
			b.push_back(0);
			CYBOZU_TEST_ASSERT(!t.deserialize(b.data(), b.size()));
		}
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

#if MZKP_CURVE == 3

// the i-th G1 (48 bytes) of the proof of the spec : Abar, Bbar, D
const uint8_t *proofPoint(const bbs::Proof& prf, size_t i)
{
	return prf.data.data() + 48 * i;
}

// replace commX in the proof (both the member and the bytes)
void setCommX(bbs::Proof& prf, const G& P)
{
	prf.commX = P;
	CYBOZU_TEST_EQUAL(P.serialize(prf.data.data() + prf.data.size() - 80, 48), 48u);
}

CYBOZU_TEST_AUTO(bbs)
{
	const size_t n = 4;
	bbs::Params params;
	CYBOZU_TEST_ASSERT(params.setup(n));
	CYBOZU_TEST_EQUAL(params.numMsg(), n);
	{
		// the generators are those of the spec : the key is the same for the same number of the messages and a prefix for a smaller one
		bbs::Params p2, p3;
		CYBOZU_TEST_ASSERT(p2.setup(n));
		CYBOZU_TEST_ASSERT(p3.setup(n + 2));
		CYBOZU_TEST_ASSERT(params.setup(n));
		CYBOZU_TEST_ASSERT(p2.key.h == params.key.h);
		for (size_t i = 0; i < n; i++) {
			CYBOZU_TEST_ASSERT(p2.key.gen[i] == params.key.gen[i]);
			CYBOZU_TEST_ASSERT(p3.key.gen[i] == params.key.gen[i]);
		}
		CYBOZU_TEST_ASSERT(p3.key.gen[n] == params.key.h);
		CYBOZU_TEST_ASSERT(p3.key.h != params.key.h);
	}
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	CYBOZU_TEST_ASSERT(sec.init());
	CYBOZU_TEST_ASSERT(sec.getPublicKey(pub, params));
	F m[n], s;
	for (size_t i = 0; i < n; i++) m[i].setByCSPRNG();
	s.setByCSPRNG();
	G C;
	CYBOZU_TEST_ASSERT(params.commit(C, m, n, s));
	CYBOZU_TEST_ASSERT(!params.commit(C, m, n - 1, s));
	bbs::Signature sig;
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, pub, C));
	CYBOZU_TEST_ASSERT(sig.verify(params, pub, m, n, s));
	{
		// it is a signature of the spec for (m, s) without the header
		F ms[n + 1];
		for (size_t i = 0; i < n; i++) ms[i] = m[i];
		ms[n] = s;
		bbsPublicKey cpub;
		bbsSignature csig;
		memcpy(&cpub.v, &pub.X, sizeof(cpub.v));
		sig.get(csig);
		CYBOZU_TEST_ASSERT(bbsVerifyFr(&csig, &cpub, 0, 0, reinterpret_cast<const mclBnFr*>(ms), uint32_t(n + 1)));
		const uint8_t header[] = { 1 };
		CYBOZU_TEST_ASSERT(!bbsVerifyFr(&csig, &cpub, header, 1, reinterpret_cast<const mclBnFr*>(ms), uint32_t(n + 1)));
	}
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
		CYBOZU_TEST_ASSERT(sec2.init());
		CYBOZU_TEST_ASSERT(sec2.getPublicKey(pub2, params));
		CYBOZU_TEST_ASSERT(!sig.verify(params, pub2, m, n, s));
		bbs::Signature bad = sig;
		bad.e += 1;
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		bad = sig;
		bad.A += params.key.gen[0];
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		bad = sig;
		bad.A.clear();
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		// the signature with the public key of another secret key
		CYBOZU_TEST_ASSERT(bad.blindSign(params, sec, pub2, C));
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub, m, n, s));
		CYBOZU_TEST_ASSERT(!bad.verify(params, pub2, m, n, s));
		// the parameters of another number of the messages
		bbs::Params p2;
		CYBOZU_TEST_ASSERT(p2.setup(n + 1));
		CYBOZU_TEST_ASSERT(!sig.verify(p2, pub, m, n, s));
		F m2[n + 1];
		for (size_t i = 0; i < n; i++) m2[i] = m[i];
		m2[n] = s;
		CYBOZU_TEST_ASSERT(!sig.verify(p2, pub, m2, n + 1, s));
		CYBOZU_TEST_ASSERT(!sig.verify(p2, pub, m2, n + 1, F(0)));
	}
	// the signature is deterministic for the same commitment
	bbs::Signature sig2;
	CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec, pub, C));
	CYBOZU_TEST_ASSERT(sig2.verify(params, pub, m, n, s));
	CYBOZU_TEST_ASSERT(sig2.e == sig.e && sig2.A == sig.A);
	// another blinding factor of the same messages
	CYBOZU_TEST_ASSERT(params.commit(C, m, n, s + 1));
	CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec, pub, C));
	CYBOZU_TEST_ASSERT(sig2.verify(params, pub, m, n, s + 1));
	CYBOZU_TEST_ASSERT(sig2.e != sig.e && sig2.A != sig.A);
	// an invalid commitment
	{
		G bad;
		bad.x = 1;
		bad.y = 1;
		bad.z = 1;
		CYBOZU_TEST_ASSERT(!sig2.blindSign(params, sec, pub, bad));
	}
}

// the proof of the selective disclosure for all the subsets of the messages
CYBOZU_TEST_AUTO(bbsProof)
{
	const char *nonce = "nonce of the verifier";
	const size_t nonceSize = strlen(nonce);
	for (size_t n = 1; n <= 4; n++) {
		bbs::Params params;
		CYBOZU_TEST_ASSERT(params.setup(n));
		bbs::SecretKey sec;
		bbs::PublicKey pub;
		CYBOZU_TEST_ASSERT(sec.init());
		CYBOZU_TEST_ASSERT(sec.getPublicKey(pub, params));
		std::vector<F> m(n);
		F s;
		for (size_t i = 0; i < n; i++) m[i].setByCSPRNG();
		s.setByCSPRNG();
		G C;
		CYBOZU_TEST_ASSERT(params.commit(C, m.data(), n, s));
		bbs::Signature sig;
		CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, pub, C));
		uint8_t sigA[48];
		CYBOZU_TEST_EQUAL(sig.A.serialize(sigA, sizeof(sigA)), sizeof(sigA));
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
			// the blinding factor is always hidden
			CYBOZU_TEST_EQUAL(prf.numHidden(), n - dn + 1);
			CYBOZU_TEST_EQUAL(prf.data.size(), bbsGetProofSize(uint32_t(n - dn + 1)));
			CYBOZU_TEST_ASSERT(!prf.hasCommit());
			CYBOZU_TEST_ASSERT(prf.commX.isZero());
			CYBOZU_TEST_ASSERT(prf.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			{
				// commX of a proof without the commitment is zero (it is not bound to the proof)
				bbs::Proof bad = prf;
				bad.commX = params.key.h;
				CYBOZU_TEST_ASSERT(!bad.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			if (mask == 0) printf("bbs proof n=%zu : %zu bytes (nothing is disclosed)\n", n, prf.getSerializedByteSize());
			{
				// data is a proof of the spec for (m, s) without the header where the nonce is the presentation header
				bbsPublicKey cpub;
				memcpy(&cpub.v, &pub.X, sizeof(cpub.v));
				std::vector<uint32_t> d32(dn);
				for (size_t i = 0; i < dn; i++) d32[i] = uint32_t(disc[i]);
				CYBOZU_TEST_ASSERT(bbsProofVerifyFr(&cpub, prf.data.data(), prf.data.size(), 0, 0, reinterpret_cast<const uint8_t*>(nonce), nonceSize, reinterpret_cast<const mclBnFr*>(dm.data()), d32.data(), uint32_t(dn)));
			}
			// the signature itself does not appear
			CYBOZU_TEST_ASSERT(memcmp(proofPoint(prf, 0), sigA, 48) != 0);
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
				CYBOZU_TEST_ASSERT(sec2.init());
				CYBOZU_TEST_ASSERT(sec2.getPublicKey(pub2, params));
				CYBOZU_TEST_ASSERT(!prf.verify(params, pub2, dm.data(), disc.data(), dn, nonce, nonceSize));
				bbs::Params p2;
				CYBOZU_TEST_ASSERT(p2.setup(n + 1));
				CYBOZU_TEST_ASSERT(!prf.verify(p2, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			// modified proofs : all the bytes for n = 2, and one byte of each point and each scalar for the others
			for (size_t i = 0; i < prf.data.size(); i++) {
				if (n != 2 && !(i < 144 ? (i % 48) == 17 : (i % 32) == 21)) continue;
				bbs::Proof bad = prf;
				bad.data[i] ^= 1;
				CYBOZU_TEST_ASSERT(!bad.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			// the size of the proof
			{
				const int diffTbl[] = { -32, -1, 1, 32, 80 };
				for (size_t k = 0; k < CYBOZU_NUM_OF_ARRAY(diffTbl); k++) {
					bbs::Proof bad = prf;
					bad.data.resize(prf.data.size() + diffTbl[k]);
					CYBOZU_TEST_ASSERT(!bad.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
				}
				bbs::Proof bad;
				CYBOZU_TEST_ASSERT(!bad.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			// the serialization
			{
				std::vector<uint8_t> buf(prf.getSerializedByteSize());
				CYBOZU_TEST_EQUAL(prf.serialize(buf.data(), buf.size()), buf.size());
				bbs::Proof t;
				CYBOZU_TEST_ASSERT(t.deserialize(buf.data(), buf.size()));
				CYBOZU_TEST_ASSERT(t == prf);
				CYBOZU_TEST_ASSERT(t.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(!t.deserialize(buf.data(), buf.size() - 1));
				{
					// an extra byte is rejected
					std::vector<uint8_t> b = buf;
					b.push_back(0);
					CYBOZU_TEST_ASSERT(!t.deserialize(b.data(), b.size()));
				}
			}
			// two proofs of the same signature share nothing
			{
				bbs::Proof p2;
				CYBOZU_TEST_ASSERT(p2.prove(params, pub, sig, m.data(), n, s, disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(p2.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
				// Abar, Bbar, D, the responses and the challenge
				for (size_t k = 0; k < 3; k++) CYBOZU_TEST_ASSERT(memcmp(proofPoint(p2, k), proofPoint(prf, k), 48) != 0);
				for (size_t pos = 144; pos < prf.data.size(); pos += 32) {
					CYBOZU_TEST_ASSERT(memcmp(&p2.data[pos], &prf.data[pos], 32) != 0);
				}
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
				CYBOZU_TEST_ASSERT(sec2.init());
				bbs::Signature sig2;
				CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec2, pub, C));
				CYBOZU_TEST_ASSERT(p2.prove(params, pub, sig2, m.data(), n, s, disc.data(), dn, nonce, nonceSize));
				CYBOZU_TEST_ASSERT(!p2.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
		}
		// the number of the messages
		{
			bbs::Proof p2;
			CYBOZU_TEST_ASSERT(!p2.prove(params, pub, sig, m.data(), n - 1, s, 0, 0, nonce, nonceSize));
			// the blinding factor can not be disclosed
			const size_t sIdx = n;
			CYBOZU_TEST_ASSERT(!p2.prove(params, pub, sig, m.data(), n, s, &sIdx, 1, nonce, nonceSize));
		}
	}
}

#endif // MZKP_CURVE == 3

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
		CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, bits, lo, hi));
		CYBOZU_TEST_ASSERT(X == Xpub);
		CYBOZU_TEST_ASSERT(snark.verify(vk, pp, hk, X, commX));
		// another range
		if (RangeCircuit::makeX(X, bits, lo, hi + 1)) {
			CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, hk, X, commX));
		} else {
			// hi + 1 = 2^bits is rejected
			CYBOZU_TEST_EQUAL(tbl[i].hi + 1, uint64_t(1) << bits);
			CYBOZU_TEST_ASSERT(X.empty());
		}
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

/*
	bits near the bit size of the field
	x - lo, hi - x < 2^bits do not mean lo <= x <= hi as integers if the sum of them exceeds the modulus,
	so bits is limited to maxBits().
*/
CYBOZU_TEST_AUTO(rangeLargeBits)
{
	const size_t maxBits = RangeCircuit::maxBits();
	CYBOZU_TEST_EQUAL(maxBits, F::getBitSize() - 3);
	// 2^(maxBits + 2) <= p
	{
		mpz_class t = 1;
		t <<= maxBits + 2;
		CYBOZU_TEST_ASSERT(t <= F::getOp().mp);
	}
	std::vector<F> X;
	// too large bits : lo = hi = 0 and x = (p-1)/2 satisfied the constraints for bits = bitSize - 1
	{
		const size_t tbl[] = { maxBits + 1, F::getBitSize() - 1, F::getBitSize(), F::getBitSize() + 100 };
		const F half = F(-1) / F(2);
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
			DirectPublicParams pp;
			CYBOZU_TEST_ASSERT(!pp.setup(RangeCircuit(tbl[i])));
			ConstraintSystem<F> cs;
			CYBOZU_TEST_ASSERT(!RangeCircuit(tbl[i], F(0), F(0), half).synthesize(cs));
			CYBOZU_TEST_ASSERT(!RangeCircuit::makeX(X, tbl[i], F(0), F(0)));
			CYBOZU_TEST_ASSERT(X.empty());
		}
	}
	// the bound of lo and hi
	{
		F pw = 1; // 2^maxBits
		for (size_t i = 0; i < maxBits; i++) pw += pw;
		CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, maxBits, pw - 1, pw - 1));
		CYBOZU_TEST_ASSERT(!RangeCircuit::makeX(X, maxBits, pw, pw - 1));
		CYBOZU_TEST_ASSERT(!RangeCircuit::makeX(X, maxBits, F(0), pw));
		CYBOZU_TEST_ASSERT(!RangeCircuit::makeX(X, maxBits, F(0), F(-1)));
		CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, 8, F(255), F(0)));
		CYBOZU_TEST_ASSERT(!RangeCircuit::makeX(X, 8, F(256), F(0)));
		CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, 0, F(0), F(0)));
		CYBOZU_TEST_ASSERT(!RangeCircuit::makeX(X, 0, F(1), F(0)));
	}
	// the max bits
	const size_t bits = maxBits;
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(RangeCircuit(bits)));
	HiddenInputSNARK::ProverKey pk;
	HiddenInputSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HiddenInputSNARK::setup(pk, vk, pp));
	CommitmentKey<G> hk;
	hk.setup("range_test", 1);
	F pw = 1; // 2^bits
	for (size_t i = 0; i < bits; i++) pw += pw;
	const F maxV = pw - 1;
	const F half = F(-1) / F(2);
	const struct {
		F lo, hi, x;
		bool ok;
	} tbl[] = {
		{ F(0), maxV, maxV, true },
		{ F(0), maxV, F(0), true },
		{ maxV, maxV, maxV, true },
		{ F(0), maxV, pw, false },
		{ F(0), maxV, F(-1), false },
		{ F(0), F(0), half, false },
		{ F(0), maxV, half, false },
		{ F(1), maxV, F(0), false },
		// lo > hi : the empty range
		{ maxV, F(0), F(0), false },
		{ maxV, F(0), maxV, false },
		{ maxV, F(0), half, false },
		{ maxV, F(0), pw, false },
		{ maxV, F(0), F(-1), false },
		{ maxV, F(0), maxV + maxV, false },
		{ maxV, maxV - 1, maxV, false },
		{ maxV, maxV - 1, maxV - 1, false },
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		HiddenInputSNARK snark;
		std::vector<F> Xpub;
		G commX;
		CYBOZU_TEST_EQUAL(snark.prove(pp, pk, hk, RangeCircuit(bits, tbl[i].lo, tbl[i].hi, tbl[i].x), F(1), &Xpub, &commX), tbl[i].ok);
		if (!tbl[i].ok) continue;
		CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, bits, tbl[i].lo, tbl[i].hi));
		CYBOZU_TEST_ASSERT(X == Xpub);
		CYBOZU_TEST_ASSERT(snark.verify(vk, pp, hk, X, commX));
	}
}

#if MZKP_CURVE == 3

// the BBS proof with the commitment of hidden messages
CYBOZU_TEST_AUTO(bbsCommit)
{
	const char *nonce = "nonce";
	const size_t nonceSize = strlen(nonce);
	const size_t n = 4;
	bbs::Params params;
	CYBOZU_TEST_ASSERT(params.setup(n));
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	CYBOZU_TEST_ASSERT(sec.init());
	CYBOZU_TEST_ASSERT(sec.getPublicKey(pub, params));
	std::vector<F> m(n);
	F s;
	for (size_t i = 0; i < n; i++) m[i].setByCSPRNG();
	s.setByCSPRNG();
	G C;
	CYBOZU_TEST_ASSERT(params.commit(C, m.data(), n, s));
	bbs::Signature sig;
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, pub, C));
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
			CYBOZU_TEST_ASSERT(prf.hasCommit());
			CYBOZU_TEST_EQUAL(prf.numHidden(), n - dn + 1);
			CYBOZU_TEST_EQUAL(prf.data.size(), bbsGetProofComSize(uint32_t(n - dn + 1)));
			CYBOZU_TEST_EQUAL(prf.commX, expected);
			CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
			// it is not a proof without the commitment
			CYBOZU_TEST_ASSERT(!prf.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			{
				bbs::Proof bad = prf;
				bad.data.resize(prf.data.size() - 80);
				bad.commX.clear();
				CYBOZU_TEST_ASSERT(!bad.hasCommit());
				CYBOZU_TEST_ASSERT(!bad.verify(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize));
			}
			// the commitment of another value / another blinding factor
			{
				bbs::Proof bad = prf;
				std::vector<F> cm2 = cm;
				cm2[cn - 1] += 1;
				G P;
				// only the member is replaced
				CYBOZU_TEST_ASSERT(hk.commit(bad.commX, cm2.data(), cn, t));
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				// the member and the bytes are replaced
				CYBOZU_TEST_ASSERT(hk.commit(P, cm2.data(), cn, t));
				setCommX(bad, P);
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				CYBOZU_TEST_ASSERT(hk.commit(P, cm.data(), cn, t + 1));
				setCommX(bad, P);
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				setCommX(bad, prf.commX);
				CYBOZU_TEST_ASSERT(bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				// the response of t, the response of the first hidden message
				bad = prf;
				bad.data[bad.data.size() - 1] ^= 1;
				CYBOZU_TEST_ASSERT(!bad.verifyWithCommitment(params, pub, dm.data(), disc.data(), dn, nonce, nonceSize, hk, com.data(), cn));
				bad = prf;
				bad.data[240 + 31] ^= 1;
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
				CYBOZU_TEST_ASSERT(t2.deserialize(buf.data(), buf.size()));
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
		// the size of a proof with a commitment
		prf.data.resize(prf.data.size() + 80);
		CYBOZU_TEST_ASSERT(prf.hasCommit());
		CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 1));
		G zero;
		zero.clear();
		setCommX(prf, zero);
		CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(params, pub, 0, 0, 0, nonce, nonceSize, hk, com, 1));
		// the blinding factor of BBS can not be committed
		const size_t sIdx[] = { n };
		F t;
		t.setByCSPRNG();
		CYBOZU_TEST_ASSERT(!prf.proveWithCommitment(params, pub, sig, m.data(), n, s, 0, 0, nonce, nonceSize, hk, sIdx, 1, t));
		CYBOZU_TEST_ASSERT(prf.data.empty());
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
	CYBOZU_TEST_ASSERT(params.setup(n));
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	CYBOZU_TEST_ASSERT(sec.init());
	CYBOZU_TEST_ASSERT(sec.getPublicKey(pub, params));
	F m[n], s;
	m[0].setByCSPRNG();
	m[1] = 19800229;
	m[2].setByCSPRNG();
	s.setByCSPRNG();
	G C;
	CYBOZU_TEST_ASSERT(params.commit(C, m, n, s));
	bbs::Signature sig;
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, pub, C));
	// the parameters of the predicate
	CommitmentKey<G> hk;
	hk.setup("mzkp.bbs.pred", 1);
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
	CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, bits, lo, hi));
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
		setCommX(bad, c2);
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
	CYBOZU_TEST_ASSERT(params.setup(n));
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	CYBOZU_TEST_ASSERT(sec.init());
	CYBOZU_TEST_ASSERT(sec.getPublicKey(pub, params));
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
	CYBOZU_TEST_ASSERT(!sig.blindSign(params, sec, pub, C, m, n + 1));
	CYBOZU_TEST_ASSERT(sig.blindSign(params, sec, pub, C, m + hn, n - hn));
	CYBOZU_TEST_ASSERT(sig.verify(params, pub, m, n, s));
	{
		// the signature of C without the messages of the issuer is that of the messages (m[0..hn), 0, ...)
		bbs::Signature sig2;
		CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec, pub, C));
		CYBOZU_TEST_ASSERT(!sig2.verify(params, pub, m, n, s));
		F m2[n];
		for (size_t j = 0; j < n; j++) m2[j] = j < hn ? m[j] : F(0);
		CYBOZU_TEST_ASSERT(sig2.verify(params, pub, m2, n, s));
	}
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
		CYBOZU_TEST_ASSERT(sig2.blindSign(params, sec, pub, C2, 0, 0));
		CYBOZU_TEST_ASSERT(sig2.verify(params, pub, m, n, s));
	}
	// the ranges of m[1] and m[4]
	CommitmentKey<G> hk;
	hk.setup("mzkp.bbs.pred2", 2);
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
	CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, bits, lo, hi, 2));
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
			CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, bits, lo2, hi2, 2));
			CYBOZU_TEST_ASSERT(s2.verify(vk, pp, hk, X, prf.commX));
		}
	}
	// the swapped values do not fit the commitment
	{
		const F x2[] = { F(20000101), m[4] };
		HiddenInputSNARK s2;
		G c2;
		CYBOZU_TEST_ASSERT(s2.prove(pp, pk, hk, RangeCircuit(bits, lo, hi, x2, 2), t, 0, &c2));
		CYBOZU_TEST_ASSERT(RangeCircuit::makeX(X, bits, lo, hi, 2));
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

#endif // MZKP_CURVE == 3
