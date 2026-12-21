#include <mzkp/mzkp.hpp>
#include <mzkp/direct.hpp>
#include <mzkp/hidden.hpp>
#include <mzkp/gadget.hpp>
#include <mzkp/sha256.hpp>
#include <cybozu/test.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <chrono>

using namespace mzkp;
typedef mcl::Fr F;
typedef BnEngine E;
typedef E::Point G;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
}

static double now()
{
	return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// I know x such that y = x^3 + x + 5 (y public)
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

// I know m[0..n) such that h = Poseidon^numHash(m) (h public)
struct PreimageCircuit : Circuit<F> {
	std::vector<F> m;
	F h;
	size_t numHash;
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

// the final claim of a sum-check as a linear form of the compressed round polynomials
CYBOZU_TEST_AUTO(finalClaim)
{
	typedef ZkR1CSSNARK<E>::Checks Checks;
	for (size_t len = 2; len <= 3; len++) {
		const size_t n = 5;
		std::vector<F> r(n), msg(n * len), coef(n * len);
		for (size_t i = 0; i < n; i++) r[i].setByCSPRNG();
		for (size_t i = 0; i < n * len; i++) msg[i].setByCSPRNG();
		F e0;
		e0.setByCSPRNG();
		// the verifier of the sum-check
		F e = e0;
		for (size_t j = 0; j < n; j++) {
			std::vector<F> comp(msg.begin() + j * len, msg.begin() + (j + 1) * len);
			UniPoly<F> p = UniPoly<F>::decompress(comp, e);
			CYBOZU_TEST_EQUAL(p.evalAtZero() + p.evalAtOne(), e);
			e = p.evaluate(r[j]);
		}
		const F prod = Checks::finalClaim(coef.data(), r, len);
		F t = prod * e0;
		for (size_t i = 0; i < n * len; i++) t += coef[i] * msg[i];
		CYBOZU_TEST_EQUAL(t, e);
	}
}

template<class DS, class PP, class C>
void testTamper(const DS& ds, const typename DS::VerifierKey& vk, const PP& pp, const std::vector<F>& X, const C&)
{
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
	const G P = pp.ck.gen[0];
	const size_t numSeg = ds.snark.seg.size();
	const size_t m = ds.snark.wF.size();
	DS bad;
	// the public input
	if (!X.empty()) {
		std::vector<F> X2 = X;
		X2[0] += 1;
		CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
		X2 = X;
		X2.push_back(F(0));
		CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
	}
	for (size_t i = 0; i < ds.commW.size(); i++) {
		bad = ds; bad.commW[i] += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	}
	bad = ds; bad.commW.push_back(P); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.commW.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	if (ds.commW.size() >= 2) {
		// the rows are bound to their positions
		bad = ds; std::swap(bad.commW[0], bad.commW[1]); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	}
	for (size_t i = 0; i < numSeg; i++) {
		bad = ds; bad.snark.seg[i] += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
		bad = ds; bad.snark.segR[i] += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
		bad = ds; bad.snark.blindF[i] += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	}
	for (size_t i = 0; i < m; i++) {
		bad = ds; bad.snark.wF[i] += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	}
	bad = ds; bad.snark.commEr += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.commT += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.uR += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.eF += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.rEF += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.D += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.commEd += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.rz += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.y += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.ry += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	// the sizes
	bad = ds; bad.snark.seg.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.segR.push_back(P); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.wF.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.wF.push_back(F(0)); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	bad = ds; bad.snark.blindF.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	// the segments are bound to their positions
	if (numSeg >= 2) {
		bad = ds; std::swap(bad.snark.seg[0], bad.snark.seg[1]); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, X));
	}
	// the serialization
	{
		const size_t size = ds.getSerializedByteSize();
		CYBOZU_TEST_ASSERT(size > 0);
		std::vector<uint8_t> buf(size);
		CYBOZU_TEST_EQUAL(ds.serialize(buf.data(), size), size);
		CYBOZU_TEST_EQUAL(ds.serialize(buf.data(), size - 1), 0u);
		DS d2;
		CYBOZU_TEST_ASSERT(d2.deserialize(buf.data(), size));
		CYBOZU_TEST_ASSERT(d2 == ds);
		CYBOZU_TEST_ASSERT(d2.verify(vk, pp, X));
		CYBOZU_TEST_ASSERT(!d2.deserialize(buf.data(), size - 1));
		{
			// an extra byte is rejected
			std::vector<uint8_t> b = buf;
			b.push_back(0);
			CYBOZU_TEST_ASSERT(!d2.deserialize(b.data(), b.size()));
		}
		buf[0] ^= 1;
		CYBOZU_TEST_ASSERT(!d2.deserialize(buf.data(), size));
	}
}

template<class DS>
void testCircuit(const Circuit<F>& c, const DirectPublicParams& pp, const char *name, bool tamper, size_t rowBits = 0)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp, rowBits));
	DS ds;
	std::vector<F> X;
	double t = now();
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, c, &X));
	const double tp = now() - t;
	t = now();
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
	const double tv = now() - t;
	CYBOZU_TEST_EQUAL(ds.commW.size(), size_t(1) << rowBits);
	printf("%s rowBits=%zu : cons=%u vars=%u key=%zu prove %.1f ms verify %.2f ms proof %zu bytes (seg %zu, messages %zu)\n", name, rowBits, pp.numCons(), pp.numVars(), pp.ck.size(), tp, tv, ds.getSerializedByteSize(), ds.snark.seg.size(), ds.snark.wF.size());
	{
		// the keys of another rowBits reject the proof
		typename DS::ProverKey pk2;
		typename DS::VerifierKey vk2;
		if (DS::setup(pk2, vk2, pp, rowBits + 1)) CYBOZU_TEST_ASSERT(!ds.verify(vk2, pp, X));
		if (rowBits > 0 && DS::setup(pk2, vk2, pp, rowBits - 1)) CYBOZU_TEST_ASSERT(!ds.verify(vk2, pp, X));
	}
	// the proofs are randomized
	DS d2;
	CYBOZU_TEST_ASSERT(d2.prove(pp, pk, c));
	CYBOZU_TEST_ASSERT(d2.verify(vk, pp, X));
	CYBOZU_TEST_ASSERT(!(d2 == ds));
	for (size_t i = 0; i < ds.commW.size(); i++) CYBOZU_TEST_ASSERT(d2.commW[i] != ds.commW[i]);
	for (size_t i = 0; i < ds.snark.seg.size(); i++) CYBOZU_TEST_ASSERT(d2.snark.seg[i] != ds.snark.seg[i]);
	for (size_t i = 0; i < ds.snark.wF.size(); i++) CYBOZU_TEST_ASSERT(d2.snark.wF[i] != ds.snark.wF[i]);
	if (tamper) testTamper(ds, vk, pp, X, c);
	// the interface of (W, X) with the blinding factor of the caller
	{
		ConstraintSystem<F> cs(false);
		CYBOZU_TEST_ASSERT(c.synthesize(cs));
		std::vector<F> W, X2;
		cs.getWitness(W, X2);
		CYBOZU_TEST_ASSERT(X2 == X);
		const size_t numRows = size_t(1) << rowBits;
		std::vector<F> rW(numRows);
		for (size_t i = 0; i < numRows; i++) rW[i].setByCSPRNG();
		DS d3;
		CYBOZU_TEST_ASSERT(d3.prove(pp, pk, W, X, &rW));
		CYBOZU_TEST_ASSERT(d3.verify(vk, pp, X));
		// the rows : commW[i] = Com(W[i C .. (i + 1) C), rW[i])
		const size_t C = local::nextPow2(W.size()) >> rowBits;
		for (size_t i = 0; i < numRows; i++) {
			std::vector<F> row;
			for (size_t j = i * C; j < (i + 1) * C && j < W.size(); j++) row.push_back(W[j]);
			G commW;
			CYBOZU_TEST_ASSERT(pp.ck.commit(commW, row, rW[i]));
			CYBOZU_TEST_EQUAL(d3.commW[i], commW);
		}
		{
			// a wrong number of the blinding factors
			std::vector<F> r2 = rW;
			r2.push_back(F(1));
			DS d5;
			CYBOZU_TEST_ASSERT(!d5.prove(pp, pk, W, X, &r2));
		}
		// a witness which does not satisfy the shape
		std::vector<F> Wbad = W;
		Wbad[0] += 1;
		DS d4;
		CYBOZU_TEST_ASSERT(!d4.prove(pp, pk, Wbad, X, &rW));
		std::vector<F> Xbad = X;
		if (!Xbad.empty()) {
			Xbad[0] += 1;
			CYBOZU_TEST_ASSERT(!d4.prove(pp, pk, W, Xbad, &rW));
		}
		CYBOZU_TEST_ASSERT(!d4.prove(pp, pk, std::vector<F>(W.begin(), W.end() - 1), X, &rW));
	}
}

static bool setupKZG(DirectPublicParams& pp, const Circuit<F>& c)
{
	DirectPublicParams tmp;
	if (!tmp.setup(c)) return false;
	KZGSRS srs;
	F tau;
	tau.setHashOf("zksnark_test", 12);
	srs.setupInsecure(tmp.keySize(false), &tau);
	return pp.setupKZG(c, srs);
}

// the rows of commitRows are the Pedersen commitments of the rows for any mixture of 0, 1, -1 and the other values
CYBOZU_TEST_AUTO(commitRows)
{
	typedef ZkR1CSSNARK<E> S;
	const size_t rowBits = 3;
	const size_t R = size_t(1) << rowBits;
	const size_t C = 32;
	CommitmentKey<G> ck;
	CYBOZU_TEST_ASSERT(ck.setup("commitRows", C));
	// the kind of the rows : all 0, all 1, 0 / 1, mostly 0 / 1, mostly others, all others, small values, a short row of 0 / 1 / -1
	const size_t n = R * C - 5;
	std::vector<F> W(n);
	for (size_t i = 0; i < n; i++) {
		const size_t row = i / C, j = i % C;
		F& x = W[i];
		switch (row) {
		case 0: x.clear(); break;
		case 1: x = 1; break;
		case 2: x = int(j * 7 % 3 == 0); break;
		case 3: if (j % 8 == 5) x.setByCSPRNG(); else x = int(j & 1); break;
		case 4: if (j % 8 == 5) x = int(j & 1); else x.setByCSPRNG(); break;
		case 5: x.setByCSPRNG(); break;
		case 6: x = int(j % 5); break;
		default: if (j % 4 == 0) x = -1; else x = int(j % 2); break;
		}
	}
	std::vector<F> blind(R);
	for (size_t i = 0; i < R; i++) blind[i].setByCSPRNG();
	const size_t savedThreads = getNumThreads();
	for (int threads = 1; threads <= 16; threads *= 4) {
		// R >= threads : a serial MSM for a row, R < threads : a parallel MSM
		setNumThreads(threads);
		std::vector<G> rows;
		CYBOZU_TEST_ASSERT(S::commitRows(rows, ck, W, n, rowBits, blind));
		CYBOZU_TEST_EQUAL(rows.size(), R);
		for (size_t i = 0; i < R; i++) {
			const size_t len = (std::min)(C, n - i * C);
			G P, t;
			P.clear();
			for (size_t j = 0; j < len; j++) {
				G::mul(t, ck.gen[j], W[i * C + j]);
				P += t;
			}
			G::mul(t, ck.h, blind[i]);
			P += t;
			CYBOZU_TEST_EQUAL(rows[i], P);
		}
	}
	setNumThreads(savedThreads);
}

CYBOZU_TEST_AUTO(cubic)
{
	CubicCircuit c;
	c.set(F(3));
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	testCircuit<DirectSNARKZ>(c, pp, "cubic IPA", true);
	testCircuit<DirectSNARKZ>(c, pp, "cubic IPA", true, 1); // 4 variables : 2 rows of 2
	{
		// rowBits must be less than log2 of the padded number of variables
		DirectSNARKZ::ProverKey pk;
		DirectSNARKZ::VerifierKey vk;
		CYBOZU_TEST_ASSERT(!DirectSNARKZ::setup(pk, vk, pp, 2));
		CYBOZU_TEST_ASSERT(!DirectSNARKZ::setup(pk, vk, pp, 100));
	}
	DirectPublicParams ppK;
	CYBOZU_TEST_ASSERT(setupKZG(ppK, c));
	testCircuit<DirectSNARKZKZG>(c, ppK, "cubic HyperKZG", true);
}

CYBOZU_TEST_AUTO(preimage)
{
	PreimageCircuit c;
	c.set(3, 4);
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	testCircuit<DirectSNARKZ>(c, pp, "poseidon IPA", true);
	// 2048 variables
	testCircuit<DirectSNARKZ>(c, pp, "poseidon IPA", true, 1);
	testCircuit<DirectSNARKZ>(c, pp, "poseidon IPA", true, 4);
	testCircuit<DirectSNARKZ>(c, pp, "poseidon IPA", false, 10);
	{
		// the key of the rows only
		DirectPublicParams ppR;
		CYBOZU_TEST_ASSERT(ppR.setupRows(c, 5));
		CYBOZU_TEST_EQUAL(ppR.ck.size(), 64u);
		for (size_t i = 0; i < ppR.ck.size(); i++) CYBOZU_TEST_EQUAL(ppR.ck.gen[i], pp.ck.gen[i]);
		testCircuit<DirectSNARKZ>(c, ppR, "poseidon IPA (key of rows)", true, 5);
		testCircuit<DirectSNARKZ>(c, ppR, "poseidon IPA (key of rows)", false, 6);
		DirectSNARKZ::ProverKey pk;
		DirectSNARKZ::VerifierKey vk;
		CYBOZU_TEST_ASSERT(!DirectSNARKZ::setup(pk, vk, ppR, 4)); // not enough generators
		CYBOZU_TEST_ASSERT(!ppR.setupRows(c, 11));
		CYBOZU_TEST_ASSERT(!ppR.setupRows(c, 0));
		CYBOZU_TEST_ASSERT(ppR.setupRows(c, 5));
		CYBOZU_TEST_EQUAL(ppR.rowBits, 5u);
		CYBOZU_TEST_EQUAL(pp.rowBits, 0u);
		{
			// the parameters of setupRows are saved and loaded with the short key
			std::vector<uint8_t> buf(ppR.getSerializedByteSize());
			CYBOZU_TEST_ASSERT(!buf.empty());
			CYBOZU_TEST_EQUAL(ppR.serialize(buf.data(), buf.size()), buf.size());
			DirectPublicParams ppL;
			CYBOZU_TEST_ASSERT(ppL.deserialize(buf.data(), buf.size()));
			CYBOZU_TEST_ASSERT(ppL == ppR);
			CYBOZU_TEST_EQUAL(ppL.rowBits, 5u);
			CYBOZU_TEST_EQUAL(ppL.ck.size(), 64u);
			testCircuit<DirectSNARKZ>(c, ppL, "poseidon IPA (loaded key of rows)", true, 5);
			CYBOZU_TEST_ASSERT(!DirectSNARKZ::setup(pk, vk, ppL, 4));
			// the short key is not accepted as that of setup, and a wrong rowBits is rejected
			DirectPublicParams ppB;
			std::vector<uint8_t> bad = buf;
			bad[8] = 4; // rowBits (little endian) : the key is too short
			CYBOZU_TEST_ASSERT(!ppB.deserialize(bad.data(), bad.size()));
			bad[8] = 0;
			CYBOZU_TEST_ASSERT(!ppB.deserialize(bad.data(), bad.size()));
			bad[8] = 11; // 2^rowBits is not less than the padded number of variables
			CYBOZU_TEST_ASSERT(!ppB.deserialize(bad.data(), bad.size()));
			bad[8] = 6; // the key is long enough, but rowBits is in the digest
			CYBOZU_TEST_ASSERT(!ppB.deserialize(bad.data(), bad.size()));
			bad = buf;
			bad.erase(bad.begin() + 8, bad.begin() + 12);
			bad[4] = 1; // VERSION without rowBits
			CYBOZU_TEST_ASSERT(!ppB.deserialize(bad.data(), bad.size()));
			// the format of the parameters of setup is not changed
			std::vector<uint8_t> buf0(pp.getSerializedByteSize());
			CYBOZU_TEST_EQUAL(pp.serialize(buf0.data(), buf0.size()), buf0.size());
			CYBOZU_TEST_EQUAL(buf0[4], 1);
			CYBOZU_TEST_ASSERT(ppB.deserialize(buf0.data(), buf0.size()));
			CYBOZU_TEST_ASSERT(ppB == pp);
			CYBOZU_TEST_EQUAL(ppB.rowBits, 0u);
		}
	}
	DirectPublicParams ppK;
	CYBOZU_TEST_ASSERT(setupKZG(ppK, c));
	testCircuit<DirectSNARKZKZG>(c, ppK, "poseidon HyperKZG", false);
}

// the proof of DirectSNARK for the same statement, to compare
template<class DS>
void runDirect(const Circuit<F>& c, const DirectPublicParams& pp, const char *name)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp));
	DS ds;
	std::vector<F> X;
	double t = now();
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, c, &X));
	const double tp = now() - t;
	t = now();
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
	const double tv = now() - t;
	printf("%s : cons=%u vars=%u prove %.1f ms verify %.2f ms proof %zu bytes\n", name, pp.numCons(), pp.numVars(), tp, tv, ds.getSerializedByteSize());
}

// the linear-size opening (LinearEE) : the proof holds the opened vector of 2^(numVarsLog - rowBits) scalars
CYBOZU_TEST_AUTO(linear)
{
	{
		CubicCircuit c;
		c.set(3);
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(c));
		testCircuit<DirectSNARKZL>(c, pp, "cubic linear", true);
		testCircuit<DirectSNARKZL>(c, pp, "cubic linear", true, 1);
	}
	PreimageCircuit c;
	c.set(3, 4);
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	testCircuit<DirectSNARKZL>(c, pp, "poseidon linear", true);
	testCircuit<DirectSNARKZL>(c, pp, "poseidon linear", true, 4);
	testCircuit<DirectSNARKZL>(c, pp, "poseidon linear", false, 10);
	const size_t rowBits = 5;
	DirectPublicParams ppR;
	CYBOZU_TEST_ASSERT(ppR.setupRows(c, rowBits));
	testCircuit<DirectSNARKZL>(c, ppR, "poseidon linear (key of rows)", true, rowBits);
	typedef DirectSNARKZL DS;
	DS::ProverKey pk;
	DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, ppR, rowBits));
	DS ds;
	std::vector<F> X;
	CYBOZU_TEST_ASSERT(ds.prove(ppR, pk, c, &X));
	CYBOZU_TEST_ASSERT(ds.verify(vk, ppR, X));
	const size_t n = ds.snark.ee.a.size();
	CYBOZU_TEST_EQUAL(n, ppR.ck.size());
	// the opened vector
	DS bad;
	for (size_t i = 0; i < n; i += n / 8) {
		bad = ds; bad.snark.ee.a[i] += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	}
	bad = ds; bad.snark.ee.a[n - 1] += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; std::swap(bad.snark.ee.a[0], bad.snark.ee.a[1]); CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; bad.snark.ee.a.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; bad.snark.ee.a.push_back(F(0)); CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; bad.snark.ee.a.resize(n / 2); CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; bad.snark.ee.a.clear(); CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	// the evaluation and the commitments of the mask
	bad = ds; bad.snark.y += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; bad.snark.rz += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	bad = ds; bad.snark.D += ppR.ck.gen[0]; CYBOZU_TEST_ASSERT(!bad.verify(vk, ppR, X));
	// the proof of the IPA version is another type : its bytes are rejected
	{
		DirectSNARKZ::ProverKey pkI;
		DirectSNARKZ::VerifierKey vkI;
		CYBOZU_TEST_ASSERT(DirectSNARKZ::setup(pkI, vkI, ppR, rowBits));
		DirectSNARKZ di;
		CYBOZU_TEST_ASSERT(di.prove(ppR, pkI, c));
		std::vector<uint8_t> buf(di.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(di.serialize(buf.data(), buf.size()), buf.size());
		DS t;
		CYBOZU_TEST_ASSERT(!t.deserialize(buf.data(), buf.size()) || !t.verify(vk, ppR, X));
	}
	// the serialization
	{
		std::vector<uint8_t> buf(ds.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(ds.serialize(buf.data(), buf.size()), buf.size());
		DS t;
		CYBOZU_TEST_ASSERT(t.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(t == ds);
		CYBOZU_TEST_ASSERT(t.verify(vk, ppR, X));
	}
}

CYBOZU_TEST_AUTO(sha256)
{
	// two blocks
	std::vector<uint8_t> msg(100);
	for (size_t i = 0; i < msg.size(); i++) msg[i] = uint8_t(i * 7 + 1);
	Sha256PreimageCircuit c(msg.data(), msg.size());
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	testCircuit<DirectSNARKZ>(c, pp, "sha256 IPA (zk)", false);
	testCircuit<DirectSNARKZ>(c, pp, "sha256 IPA (zk)", false, 4);
	testCircuit<DirectSNARKZ>(c, pp, "sha256 IPA (zk)", false, 8);
	testCircuit<DirectSNARKZL>(c, pp, "sha256 linear (zk)", false, 8);
	runDirect<DirectSNARK>(c, pp, "sha256 IPA (direct)");
	DirectPublicParams ppK;
	CYBOZU_TEST_ASSERT(setupKZG(ppK, c));
	testCircuit<DirectSNARKZKZG>(c, ppK, "sha256 HyperKZG (zk)", false);
	runDirect<DirectSNARKKZG>(c, ppK, "sha256 HyperKZG (direct)");
}

// I know the public y and the hidden (x1, x2), and a private s such that y = x1 x2 + x1 + s^2 and x2 = s + 7
struct HiddenCircuit : Circuit<F> {
	F y, x1, x2, s;
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		L yL = cs.allocInputLin(y);
		L x1L = cs.allocInputLin(x1);
		L x2L = cs.allocInputLin(x2);
		L sL = cs.allocLin(s);
		L p, s2;
		cs.mul(p, x1L, x2L);
		cs.sqr(s2, sL);
		cs.assertEqual(p + x1L + s2, yL);
		cs.assertEqual(sL + F(7), x2L);
		return true;
	}
	void set(const F& _x1, const F& _s)
	{
		x1 = _x1;
		s = _s;
		x2 = s + F(7);
		y = x1 * x2 + x1 + s * s;
	}
};

// a larger one : the hidden input is the digest of Poseidon and a value added to it
struct HiddenPreimageCircuit : Circuit<F> {
	PreimageCircuit base;
	F a, b; // hidden : a = h + 1, b = m[0]
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		if (!base.synthesize(cs)) return false; // the public h
		L aL = cs.allocInputLin(a);
		L bL = cs.allocInputLin(b);
		L mL = cs.allocLin(base.m[0]);
		L hL = cs.allocLin(base.h);
		cs.assertEqual(hL + F(1), aL);
		cs.assertEqual(mL, bL);
		return true;
	}
	void set(size_t n, size_t numHash)
	{
		base.set(n, numHash);
		a = base.h + F(1);
		b = base.m[0];
	}
};

template<class HS, class C>
void testHiddenT(const C& c, const std::vector<F>& hidden, size_t rowBits, const char *name)
{
	const size_t k = hidden.size();
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	CommitmentKey<G> hk;
	hk.setup("zksnark_test.hk", k);
	typename HS::ProverKey pk;
	typename HS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HS::setup(pk, vk, pp, rowBits));
	F rX;
	rX.setByCSPRNG();
	HS hs;
	std::vector<F> Xpub;
	G commX;
	double t = now();
	CYBOZU_TEST_ASSERT(hs.prove(pp, pk, hk, c, rX, &Xpub, &commX));
	const double tp = now() - t;
	CYBOZU_TEST_EQUAL(Xpub.size(), pp.numIO() - k);
	{
		G expect;
		CYBOZU_TEST_ASSERT(hk.commit(expect, hidden, rX));
		CYBOZU_TEST_EQUAL(commX, expect);
	}
	t = now();
	CYBOZU_TEST_ASSERT(hs.verify(vk, pp, hk, Xpub, commX));
	const double tv = now() - t;
	printf("%s rowBits=%zu : cons=%u io=%u hidden=%zu prove %.1f ms verify %.2f ms proof %zu bytes\n", name, rowBits, pp.numCons(), pp.numIO(), k, tp, tv, hs.getSerializedByteSize());
	const G P = pp.ck.gen[0];
	// another commitment, another key, other public inputs
	CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk, Xpub, commX + P));
	CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk, Xpub, commX + hk.gen[0]));
	CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk, Xpub, commX + hk.h));
	{
		// the commitment of other values with the same blinding factor
		std::vector<F> h2 = hidden;
		h2[0] += 1;
		G c2;
		CYBOZU_TEST_ASSERT(hk.commit(c2, h2, rX));
		CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk, Xpub, c2));
		CommitmentKey<G> hk2;
		hk2.setup("zksnark_test.hk2", k);
		CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk2, Xpub, commX));
		if (k > 1) {
			CommitmentKey<G> hk3;
			hk3.setup("zksnark_test.hk", k - 1);
			CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk3, Xpub, commX));
		}
		CommitmentKey<G> hk4;
		hk4.setup("zksnark_test.hk", k + 1);
		CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk4, Xpub, commX));
	}
	if (!Xpub.empty()) {
		std::vector<F> X2 = Xpub;
		X2[0] += 1;
		CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk, X2, commX));
	}
	{
		// the hidden inputs given as public ones : the proof is not that of DirectSNARKZ
		std::vector<F> X2 = Xpub;
		X2.insert(X2.end(), hidden.begin(), hidden.end());
		CYBOZU_TEST_ASSERT(!hs.verify(vk, pp, hk, X2, commX));
		CYBOZU_TEST_ASSERT(!HS::S::verify(hs.snark, vk.vk, pp.ck, hs.commW, X2));
	}
	// the proof
	HS bad;
	const size_t numSeg = hs.snark.segR.size();
	const size_t m = hs.snark.wF.size();
	CYBOZU_TEST_EQUAL(hs.snark.seg.size() + 1, numSeg);
	bad = hs; bad.snark.segR[numSeg - 1] += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	bad = hs; bad.snark.blindF[numSeg - 1] += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	for (size_t i = 0; i < m; i++) {
		bad = hs; bad.snark.wF[i] += 1; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	}
	bad = hs; bad.snark.wF.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	bad = hs; bad.snark.segR.pop_back(); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	bad = hs; bad.snark.seg.push_back(commX); CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	bad = hs; bad.commW[0] += P; CYBOZU_TEST_ASSERT(!bad.verify(vk, pp, hk, Xpub, commX));
	// two proofs for the same commitment (the same rX) : both are accepted and they differ
	{
		HS h2;
		G c2;
		CYBOZU_TEST_ASSERT(h2.prove(pp, pk, hk, c, rX, 0, &c2));
		CYBOZU_TEST_EQUAL(c2, commX);
		CYBOZU_TEST_ASSERT(h2.verify(vk, pp, hk, Xpub, commX));
		CYBOZU_TEST_ASSERT(!(h2 == hs));
		for (size_t i = 0; i < m; i++) CYBOZU_TEST_ASSERT(h2.snark.wF[i] != hs.snark.wF[i]);
	}
	// the serialization
	{
		const size_t size = hs.getSerializedByteSize();
		std::vector<uint8_t> buf(size);
		CYBOZU_TEST_EQUAL(hs.serialize(buf.data(), size), size);
		HS h2;
		CYBOZU_TEST_ASSERT(h2.deserialize(buf.data(), size));
		CYBOZU_TEST_ASSERT(h2 == hs);
		CYBOZU_TEST_ASSERT(h2.verify(vk, pp, hk, Xpub, commX));
		CYBOZU_TEST_ASSERT(!h2.deserialize(buf.data(), size - 1));
		{
			// an extra byte is rejected
			std::vector<uint8_t> b = buf;
			b.push_back(0);
			CYBOZU_TEST_ASSERT(!h2.deserialize(b.data(), b.size()));
		}
	}
	// the number of the hidden inputs must be at most that of the public inputs
	{
		CommitmentKey<G> hkBig;
		hkBig.setup("zksnark_test.hk", pp.numIO() + 1);
		HS h2;
		CYBOZU_TEST_ASSERT(!h2.prove(pp, pk, hkBig, c, rX));
	}
}

template<class C>
void testHidden(const C& c, const std::vector<F>& hidden, size_t rowBits, const char *name)
{
	testHiddenT<HiddenInputSNARKZ>(c, hidden, rowBits, name);
}

CYBOZU_TEST_AUTO(hidden)
{
	{
		HiddenCircuit c;
		c.set(F(5), F(11));
		std::vector<F> hidden = { c.x1, c.x2 };
		testHidden(c, hidden, 0, "hidden small");
		testHidden(c, hidden, 1, "hidden small");
		// all the public inputs are hidden
		std::vector<F> all = { c.y, c.x1, c.x2 };
		testHidden(c, all, 0, "hidden all");
		// only the last one
		std::vector<F> last = { c.x2 };
		testHidden(c, last, 1, "hidden last");
	}
	{
		HiddenPreimageCircuit c;
		c.set(3, 4);
		std::vector<F> hidden = { c.a, c.b };
		testHidden(c, hidden, 0, "hidden poseidon");
		testHidden(c, hidden, 4, "hidden poseidon");
		testHiddenT<HiddenInputSNARKZL>(c, hidden, 0, "hidden poseidon linear");
		testHiddenT<HiddenInputSNARKZL>(c, hidden, 5, "hidden poseidon linear");
	}
}
