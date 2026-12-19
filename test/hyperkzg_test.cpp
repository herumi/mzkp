#include <mzkp/kzg.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <stdlib.h>

using namespace mzkp;
typedef mcl::Fr F;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initCurve());
}

CYBOZU_TEST_AUTO(srsInsecure)
{
	KZGSRS srs;
	F tau = 7;
	srs.setupInsecure(8, &tau);
	CYBOZU_TEST_EQUAL(srs.size(), 8u);
	CYBOZU_TEST_ASSERT(srs.isValid());
	const mcl::G1& G = BnEngine::getBasePoint();
	CYBOZU_TEST_EQUAL(srs.tauG1[0], G);
	mcl::G1 t;
	F tp = 1;
	for (size_t i = 0; i < 8; i++) {
		mcl::G1::mul(t, G, tp);
		CYBOZU_TEST_EQUAL(srs.tauG1[i], t);
		tp *= tau;
	}
	mcl::G2 tH;
	mcl::G2::mul(tH, srs.g2, tau);
	CYBOZU_TEST_EQUAL(srs.tauG2, tH);
	mcl::G2::mul(tH, srs.g2, tau * tau);
	CYBOZU_TEST_EQUAL(srs.tau2G2, tH);
	mcl::G2::mul(tH, srs.g2, tau * tau * tau);
	CYBOZU_TEST_EQUAL(srs.tau3G2, tH);
	// a wrong power of G2 is detected
	{
		KZGSRS bad = srs;
		bad.tau2G2 = bad.tauG2;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = srs;
		bad.tau3G2 = bad.tau2G2;
		CYBOZU_TEST_ASSERT(!bad.isValid());
	}
	// random tau
	KZGSRS srs2;
	srs2.setupInsecure(4);
	CYBOZU_TEST_ASSERT(srs2.isValid());
	CYBOZU_TEST_ASSERT(srs2.tauG1[1] != srs.tauG1[1]);
	// G2 bytes round trip
	std::vector<uint8_t> bytes;
	srs.getG2Bytes(bytes);
	{
		const size_t g2Size = mcl::G2::getSerializedByteSize();
		CYBOZU_TEST_EQUAL(bytes.size(), 4 * g2Size);
		mcl::G2 Q[4];
		CYBOZU_TEST_ASSERT(KZGSRS::parseG2Bytes(Q, 4, bytes));
		CYBOZU_TEST_EQUAL(Q[0], srs.g2);
		CYBOZU_TEST_EQUAL(Q[1], srs.tauG2);
		CYBOZU_TEST_EQUAL(Q[2], srs.tau2G2);
		CYBOZU_TEST_EQUAL(Q[3], srs.tau3G2);
		CYBOZU_TEST_ASSERT(!KZGSRS::parseG2Bytes(Q, 5, bytes));
		// the old form (H, tau H) gives only two points
		std::vector<uint8_t> old(bytes.begin(), bytes.begin() + 2 * g2Size);
		mcl::G2 R[4];
		CYBOZU_TEST_ASSERT(KZGSRS::parseG2Bytes(R, 2, old));
		CYBOZU_TEST_EQUAL(R[1], srs.tauG2);
		CYBOZU_TEST_ASSERT(!KZGSRS::parseG2Bytes(R, 4, old));
		// a broken size
		old.resize(3 * g2Size);
		CYBOZU_TEST_ASSERT(!KZGSRS::parseG2Bytes(R, 2, old));
	}
	// commitment key from the SRS
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, bytes, 8, "kzg"));
	CYBOZU_TEST_ASSERT(ck.isKZG());
	CYBOZU_TEST_EQUAL(ck.size(), 8u);
	CYBOZU_TEST_EQUAL(ck.gen[3], srs.tauG1[3]);
	CYBOZU_TEST_ASSERT(!ck.setupFromSRS(srs.tauG1, bytes, 9, "kzg"));
	// the commitment is the KZG commitment : Com(v) = (sum v_i tau^i) G
	std::vector<F> v(8);
	F poly;
	poly.clear();
	tp = 1;
	for (size_t i = 0; i < 8; i++) {
		setRand(v[i]);
		poly += v[i] * tp;
		tp *= tau;
	}
	mcl::G1 c;
	F zero;
	zero.clear();
	CYBOZU_TEST_ASSERT(ck.commit(c, v, zero));
	mcl::G1::mul(t, G, poly);
	CYBOZU_TEST_EQUAL(c, t);
	// serialize keeps kzgG2 and the digest differs from the Pedersen key
	{
		local::Writer w(0, 0);
		ck.save(w);
		std::vector<uint8_t> buf(w.pos);
		local::Writer w2(buf.data(), buf.size());
		ck.save(w2);
		local::Reader r(buf.data(), buf.size());
		CommitmentKey<mcl::G1> ck2;
		ck2.load(r);
		CYBOZU_TEST_ASSERT(r.ok);
		CYBOZU_TEST_ASSERT(ck2 == ck);
		CommitmentKey<mcl::G1> ped;
		ped.setup("kzg", 8);
		CYBOZU_TEST_ASSERT(!ped.isKZG());
		CYBOZU_TEST_ASSERT(!(ped == ck));
	}
}

// write a ptau with our writer (snarkjs layout, Montgomery LE) and load it back
CYBOZU_TEST_AUTO(ptauRoundTrip)
{
	const uint32_t power = 4;
	KZGSRS srs;
	srs.setupInsecure((1u << (power + 1)) - 1);
	const char *path = "/tmp/mzkp_test_pot4.ptau";
	CYBOZU_TEST_ASSERT(srs.savePtau(path, power));
	KZGSRS srs2;
	{
		// string_view which is not terminated by 0
		const std::string s = std::string(path) + "xyz";
		const std::string_view sv = std::string_view(s).substr(0, strlen(path));
		CYBOZU_TEST_ASSERT(srs2.loadPtau(sv, 1 << power));
		CYBOZU_TEST_ASSERT(!srs2.loadPtau(s, 1 << power));
	}
	CYBOZU_TEST_ASSERT(srs2.loadPtau(path, 1 << power));
	CYBOZU_TEST_EQUAL(srs2.size(), size_t(1) << power);
	for (size_t i = 0; i < srs2.size(); i++) CYBOZU_TEST_EQUAL(srs2.tauG1[i], srs.tauG1[i]);
	CYBOZU_TEST_EQUAL(srs2.g2, srs.g2);
	CYBOZU_TEST_EQUAL(srs2.tauG2, srs.tauG2);
	CYBOZU_TEST_EQUAL(srs2.tau2G2, srs.tau2G2);
	CYBOZU_TEST_EQUAL(srs2.tau3G2, srs.tau3G2);
	CYBOZU_TEST_ASSERT(srs2.isValid());
	// a file with less than four points of G2 can not be written
	CYBOZU_TEST_ASSERT(!srs.savePtau("/tmp/mzkp_test_pot1.ptau", 1));
	remove("/tmp/mzkp_test_pot1.ptau");
	// too many points requested
	CYBOZU_TEST_ASSERT(!srs2.loadPtau(path, 1 << (power + 1)));
	CYBOZU_TEST_ASSERT(!srs2.loadPtau("no-such-file.ptau", 1 << power));
	// the data of the file, and the truncated ones
	{
		std::vector<uint8_t> buf;
		FILE *fp = fopen(path, "rb");
		CYBOZU_TEST_ASSERT(fp != 0);
		int c;
		while ((c = fgetc(fp)) != EOF) buf.push_back(uint8_t(c));
		fclose(fp);
		KZGSRS srs3;
		CYBOZU_TEST_ASSERT(srs3.loadPtau(buf.data(), buf.size(), 1 << power));
		CYBOZU_TEST_ASSERT(srs3.tauG1 == srs2.tauG1 && srs3.tau3G2 == srs2.tau3G2);
		for (size_t i = 0; i < buf.size(); i++) {
			CYBOZU_TEST_ASSERT(!srs3.loadPtau(buf.data(), i, 1 << power));
		}
		// another curve : the modulus is changed
		buf[4 + 4 + 4 + 12 + 4 + 1] ^= 1;
		CYBOZU_TEST_ASSERT(!srs3.loadPtau(buf.data(), buf.size(), 1 << power));
	}
	// a broken file : flip a byte of a point
	{
		FILE *fp = fopen(path, "r+b");
		CYBOZU_TEST_ASSERT(fp != 0);
		fseek(fp, 4 + 4 + 4 + 12 + 44 + 12 + 70, SEEK_SET); // inside the second G1 point
		int c = fgetc(fp);
		fseek(fp, -1, SEEK_CUR);
		fputc(c ^ 1, fp);
		fclose(fp);
		KZGSRS srs3;
		CYBOZU_TEST_ASSERT(!srs3.loadPtau(path, 1 << power));
	}
	remove(path);
}

// set MZKP_PTAU=/path/to/powersOfTau28_hez_final_XX.ptau to test the loader with a real file
CYBOZU_TEST_AUTO(ptau)
{
	const char *path = getenv("MZKP_PTAU");
	if (path == 0) {
		printf("skip ptau test (set MZKP_PTAU)\n");
		return;
	}
	KZGSRS srs;
	CYBOZU_TEST_ASSERT(srs.loadPtau(path, 1 << 10));
	CYBOZU_TEST_EQUAL(srs.size(), size_t(1) << 10);
	CYBOZU_TEST_ASSERT(srs.isValid());
	// tauG1[0] is the generator (1, 2)
	CYBOZU_TEST_EQUAL(srs.tauG1[0], BnEngine::getBasePoint());
	// e(tauG1[i+1], H) = e(tauG1[i], tau H) for a few i
	for (size_t i = 0; i < 4; i++) {
		mcl::Fp12 e1, e2;
		mcl::pairing(e1, srs.tauG1[i + 1], srs.g2);
		mcl::pairing(e2, srs.tauG1[i], srs.tauG2);
		CYBOZU_TEST_EQUAL(e1, e2);
	}
	// e(tau^k G, H) = e(G, tau^k H)
	{
		mcl::Fp12 e1, e2;
		mcl::pairing(e1, srs.tauG1[2], srs.g2);
		mcl::pairing(e2, srs.tauG1[0], srs.tau2G2);
		CYBOZU_TEST_EQUAL(e1, e2);
		mcl::pairing(e1, srs.tauG1[3], srs.g2);
		mcl::pairing(e2, srs.tauG1[0], srs.tau3G2);
		CYBOZU_TEST_EQUAL(e1, e2);
	}
	printf("ptau ok : %s\n", path);
}

#include <mzkp/spartan/hyperkzg.hpp>
#include <mzkp/spartan/ipa.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>

// the default is the opening by one commitment
static_assert(std::is_same<HyperKZG<BnEngine>, HyperKZGc1<BnEngine> >::value, "HyperKZG must be HyperKZGc1");

inline mcl::G1& getW(HyperKZGc2<BnEngine>::Proof& proof, size_t k) { return proof.w[k]; }
inline mcl::G1& getW(HyperKZGc1<BnEngine>::Proof& proof, size_t) { return proof.w; }
inline mcl::G2& getLastG2(HyperKZGc2<BnEngine>::VerifierKey& vk) { return vk.tauH; }
inline mcl::G2& getLastG2(HyperKZGc1<BnEngine>::VerifierKey& vk) { return vk.tau3H; }

// numW : the number of the commitments of the opening
template<class HK>
void testHyperKZG(const char *name, size_t numW, size_t ell, bool timing)
{
	const size_t n = size_t(1) << ell;
	KZGSRS srs;
	srs.setupInsecure(n);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, n, "hk"));
	typename HK::ProverKey pk;
	typename HK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HK::setup(pk, vk, ck));
	CYBOZU_TEST_EQUAL(getLastG2(vk), numW == 2 ? srs.tauG2 : srs.tau3G2);
	std::vector<F> poly(n), point(ell);
	for (size_t i = 0; i < n; i++) setRand(poly[i]);
	for (size_t i = 0; i < ell; i++) setRand(point[i]);
	F zero;
	zero.clear();
	mcl::G1 comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, poly, zero));
	F eval = MultilinearPoly<F>(poly).evaluate(point);
	typename HK::Proof proof;
	cybozu::CpuClock clk;
	clk.begin();
	Transcript<F> tp("hk");
	CYBOZU_TEST_ASSERT(HK::prove(proof, ck, pk, tp, comm, poly, point, eval));
	clk.end();
	double tProve = clk.getClock() / 1e6;
	CYBOZU_TEST_EQUAL(proof.com.size(), ell - 1);
	CYBOZU_TEST_EQUAL(proof.v.size(), 3 * ell);
	clk.clear();
	clk.begin();
	Transcript<F> tv("hk");
	CYBOZU_TEST_ASSERT(HK::verify(vk, ck, tv, comm, point, eval, proof));
	clk.end();
	double tVerify = clk.getClock() / 1e6;
	local::Writer w(0, 0);
	proof.save(w);
	if (timing) {
		printf("%-9s ell=%zu prove %.1f msec verify %.2f msec proof %zu bytes\n", name, ell, tProve, tVerify, w.pos);
	}
	if (timing && numW == 2) {
		// IPA for comparison (Pedersen key of the same size)
		CommitmentKey<mcl::G1> ckp;
		ckp.setup("ipa", n);
		mcl::G1 c2;
		CYBOZU_TEST_ASSERT(ckp.commit(c2, poly, zero));
		IPA<mcl::G1>::Proof ip;
		IPA<mcl::G1>::ProverKey ipk;
		IPA<mcl::G1>::VerifierKey ivk;
		Transcript<F> t1("ipa"), t2("ipa");
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(IPA<mcl::G1>::prove(ip, ckp, ipk, t1, c2, poly, point, eval));
		clk.end();
		tProve = clk.getClock() / 1e6;
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(IPA<mcl::G1>::verify(ivk, ckp, t2, c2, point, eval, ip));
		clk.end();
		local::Writer w2(0, 0);
		ip.save(w2);
		printf("IPA      ell=%zu prove %.1f msec verify %.2f msec proof %zu bytes\n", ell, tProve, clk.getClock() / 1e6, w2.pos);
	}
	// wrong eval / point / comm / proof / key
	{
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t, comm, point, eval + 1, proof));
	}
	{
		std::vector<F> bad = point;
		bad[ell - 1] += 1;
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t, comm, bad, eval, proof));
	}
	{
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t, comm + ck.h, point, eval, proof));
	}
	{
		typename HK::Proof bad = proof;
		for (size_t k = 0; k < numW; k++) {
			bad = proof;
			getW(bad, k) += ck.h;
			Transcript<F> t("hk");
			CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t, comm, point, eval, bad));
		}
		for (size_t i = 0; i < proof.v.size(); i++) {
			bad = proof;
			bad.v[i] += 1;
			Transcript<F> ti("hk");
			CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, ti, comm, point, eval, bad));
		}
		bad = proof;
		bad.v[2] += 1;
		Transcript<F> t2("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t2, comm, point, eval, bad));
		if (ell > 1) {
			bad = proof;
			bad.com[0] += ck.h;
			Transcript<F> t3("hk");
			CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t3, comm, point, eval, bad));
		}
	}
	// (n <= 3 with one commitment : B = R and W = 0, so the pairing check does not depend on the key)
	if (numW == 2 || n > 3) {
		typename HK::VerifierKey badVk = vk;
		mcl::G2::dbl(getLastG2(badVk), getLastG2(badVk));
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(badVk, ck, t, comm, point, eval, proof));
	}
	// serialize
	{
		std::vector<uint8_t> buf(w.pos);
		local::Writer w2(buf.data(), buf.size());
		proof.save(w2);
		local::Reader r(buf.data(), buf.size());
		typename HK::Proof p2;
		p2.load(r);
		CYBOZU_TEST_ASSERT(r.ok);
		CYBOZU_TEST_ASSERT(p2 == proof);
	}
	// a Pedersen key is rejected
	{
		CommitmentKey<mcl::G1> ped;
		ped.setup("x", n);
		typename HK::ProverKey pk2;
		typename HK::VerifierKey vk2;
		CYBOZU_TEST_ASSERT(!HK::setup(pk2, vk2, ped));
	}
	// a key of the old form (H, tau H only) is accepted only by the opening by two commitments
	{
		CommitmentKey<mcl::G1> old = ck;
		old.kzgG2.resize(2 * mcl::G2::getSerializedByteSize());
		typename HK::ProverKey pk2;
		typename HK::VerifierKey vk2;
		CYBOZU_TEST_EQUAL(HK::setup(pk2, vk2, old), numW == 2);
		if (numW == 2) {
			Transcript<F> t("hk");
			CYBOZU_TEST_ASSERT(HK::verify(vk2, old, t, comm, point, eval, proof));
		}
	}
}

// the two openings make the same com and v, and the proof of one is not accepted as the other
CYBOZU_TEST_AUTO(hyperkzgCommon)
{
	typedef HyperKZGc2<BnEngine> HK2;
	typedef HyperKZGc1<BnEngine> HK1;
	const size_t ell = 5;
	const size_t n = size_t(1) << ell;
	KZGSRS srs;
	srs.setupInsecure(n);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, n, "hk"));
	HK2::ProverKey pk2;
	HK2::VerifierKey vk2;
	HK1::ProverKey pk1;
	HK1::VerifierKey vk1;
	CYBOZU_TEST_ASSERT(HK2::setup(pk2, vk2, ck));
	CYBOZU_TEST_ASSERT(HK1::setup(pk1, vk1, ck));
	mcl::G2 S;
	mcl::G2::add(S, srs.tauG2, srs.tau2G2);
	CYBOZU_TEST_EQUAL(vk1.S, S);
	for (int k = 0; k < 3; k++) CYBOZU_TEST_EQUAL(vk1.tauG[k], srs.tauG1[k]);
	std::vector<F> poly(n), point(ell);
	for (size_t i = 0; i < n; i++) setRand(poly[i]);
	for (size_t i = 0; i < ell; i++) setRand(point[i]);
	F zero;
	zero.clear();
	mcl::G1 comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, poly, zero));
	F eval = MultilinearPoly<F>(poly).evaluate(point);
	HK2::Proof p2;
	HK1::Proof p1;
	{
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(HK2::prove(p2, ck, pk2, t, comm, poly, point, eval));
	}
	{
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(HK1::prove(p1, ck, pk1, t, comm, poly, point, eval));
	}
	CYBOZU_TEST_ASSERT(p1.com == p2.com);
	CYBOZU_TEST_ASSERT(p1.v == p2.v);
	// w of HyperKZGc1 is w[0] of HyperKZGc2 (the commitment of (B - R) / Z)
	CYBOZU_TEST_EQUAL(p1.w, p2.w[0]);
	// the transcripts after the proofs differ
	{
		Transcript<F> ta("hk"), tb("hk");
		CYBOZU_TEST_ASSERT(HK2::verify(vk2, ck, ta, comm, point, eval, p2));
		CYBOZU_TEST_ASSERT(HK1::verify(vk1, ck, tb, comm, point, eval, p1));
		F a, b;
		ta.squeeze("x", a);
		tb.squeeze("x", b);
		CYBOZU_TEST_ASSERT(a != b);
	}
	// the polynomial with one more generator than the size (the key is larger than the polynomial)
	{
		const size_t ell2 = 3;
		std::vector<F> q(size_t(1) << ell2), pt(ell2);
		for (size_t i = 0; i < q.size(); i++) setRand(q[i]);
		for (size_t i = 0; i < ell2; i++) setRand(pt[i]);
		mcl::G1 c;
		CYBOZU_TEST_ASSERT(ck.commit(c, q, zero));
		F e = MultilinearPoly<F>(q).evaluate(pt);
		HK1::Proof p;
		Transcript<F> t("hk"), tv("hk");
		CYBOZU_TEST_ASSERT(HK1::prove(p, ck, pk1, t, c, q, pt, e));
		CYBOZU_TEST_ASSERT(HK1::verify(vk1, ck, tv, c, pt, e, p));
	}
}

// divideByLinear (in place, parallel) against the definition
CYBOZU_TEST_AUTO(divideByLinear)
{
	typedef HyperKZGc2<BnEngine> HK;
	const size_t tbl[] = { 0, 1, 2, 3, 5, 4096, 8191, 8192, 8193, 30000, 1 << 16 };
	const size_t saved = getNumThreads();
	for (size_t ti = 0; ti < CYBOZU_NUM_OF_ARRAY(tbl); ti++) {
		const size_t n = tbl[ti];
		std::vector<F> f(n);
		for (size_t i = 0; i < n; i++) setRand(f[i]);
		F u;
		setRand(u);
		// g[i] = f[i] + u g[i + 1]
		std::vector<F> g(n);
		F t;
		t.clear();
		for (size_t i = n; i > 0; ) {
			i--;
			t = t * u + f[i];
			g[i] = t;
		}
		const size_t threads[] = { 1, 2, 3, 7, saved };
		for (size_t k = 0; k < CYBOZU_NUM_OF_ARRAY(threads); k++) {
			setNumThreads(threads[k]);
			std::vector<F> h(f);
			HK::divideByLinear(h.data(), n, u);
			CYBOZU_TEST_ASSERT(h == g);
		}
		setNumThreads(saved);
		// f = (X - u) q + f(u) at a random point
		if (n > 0) {
			F x, q;
			setRand(x);
			q.clear();
			t.clear();
			for (size_t i = n; i > 0; ) {
				i--;
				t = t * x + f[i];
				if (i > 0) q = q * x + g[i];
			}
			CYBOZU_TEST_EQUAL(t, (x - u) * q + g[0]);
		}
	}
}

// an SRS whose generator of G1 is not the base point of the curve : tau^i (s G)
template<class HK>
void testOtherGenerator(size_t ell)
{
	const size_t n = size_t(1) << ell;
	KZGSRS srs;
	srs.setupInsecure(n);
	F s;
	setRand(s);
	for (size_t i = 0; i < n; i++) srs.tauG1[i] *= s;
	CYBOZU_TEST_ASSERT(srs.isValid());
	CYBOZU_TEST_ASSERT(srs.tauG1[0] != BnEngine::getBasePoint());
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, n, "hk"));
	typename HK::ProverKey pk;
	typename HK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HK::setup(pk, vk, ck));
	std::vector<F> poly(n), point(ell);
	for (size_t i = 0; i < n; i++) setRand(poly[i]);
	for (size_t i = 0; i < ell; i++) setRand(point[i]);
	F zero;
	zero.clear();
	mcl::G1 comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, poly, zero));
	F eval = MultilinearPoly<F>(poly).evaluate(point);
	typename HK::Proof proof;
	Transcript<F> tp("hk");
	CYBOZU_TEST_ASSERT(HK::prove(proof, ck, pk, tp, comm, poly, point, eval));
	{
		Transcript<F> tv("hk");
		CYBOZU_TEST_ASSERT(HK::verify(vk, ck, tv, comm, point, eval, proof));
	}
	{
		Transcript<F> tv("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, tv, comm, point, eval + F(1), proof));
	}
}

CYBOZU_TEST_AUTO(otherGenerator)
{
	for (size_t ell = 1; ell <= 4; ell++) {
		testOtherGenerator<HyperKZGc2<BnEngine> >(ell);
		testOtherGenerator<HyperKZGc1<BnEngine> >(ell);
	}
}

/*
	The statement (comm, point, eval) must be bound to the challenges of HyperKZG.
	If r does not depend on the point, then a prover commits to P_1 which is not the folding of P_0, gets r,
	and chooses the point and eval so that the consistency check of the foldings holds for the evaluations of P_0, P_1.
	All the openings are true, so the proof was accepted though eval is not the value of P_0 at the point.
	This test makes such a proof by the transcript which does not absorb the statement:
	it is that of the verifier (and the proof is accepted) if HyperKZG does not absorb the statement.
*/
CYBOZU_TEST_AUTO(statement)
{
	typedef HyperKZGc1<BnEngine> HK;
	typedef HK::Base Base;
	const size_t ell = 2;
	const size_t n = size_t(1) << ell;
	KZGSRS srs;
	srs.setupInsecure(n);
	std::vector<uint8_t> g2;
	srs.getG2Bytes(g2);
	CommitmentKey<mcl::G1> ck;
	CYBOZU_TEST_ASSERT(ck.setupFromSRS(srs.tauG1, g2, n, "hk"));
	HK::ProverKey pk;
	HK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(HK::setup(pk, vk, ck));
	std::vector<F> P0(n), P1(n / 2);
	for (size_t i = 0; i < n; i++) setRand(P0[i]);
	for (size_t i = 0; i < n / 2; i++) setRand(P1[i]);
	F zero;
	zero.clear();
	mcl::G1 comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, P0, zero));
	HK::Proof proof;
	proof.com.resize(1);
	CYBOZU_TEST_ASSERT(ck.commit(proof.com[0], P1, zero));
	Transcript<F> T("hk");
	T.absorbPoint("c", proof.com[0]);
	F r;
	T.squeeze("c", r);
	F u[3];
	CYBOZU_TEST_ASSERT(Base::setPoints(u, r));
	proof.v.resize(3 * ell);
	for (int k = 0; k < 3; k++) {
		proof.v[k] = Base::evalUni(P0, u[k]);
		proof.v[3 + k] = Base::evalUni(P1, u[k]);
	}
	// 2 r Y = r (1 - x)(ypos + yneg) + x (ypos - yneg)
	std::vector<F> point(ell);
	F eval;
	{
		// Y = P_1(r^2), x = point[1]
		const F s = proof.v[0] + proof.v[1];
		const F d = proof.v[0] - proof.v[1];
		point[1] = (r * proof.v[5] * 2 - r * s) / (d - r * s);
	}
	{
		// Y = eval, x = point[0]
		const F s = proof.v[3] + proof.v[4];
		const F d = proof.v[3] - proof.v[4];
		point[0] = 5;
		eval = (r * (F(1) - point[0]) * s + point[0] * d) / (r * 2);
	}
	// eval is not the value at the point
	CYBOZU_TEST_ASSERT(MultilinearPoly<F>(P0).evaluate(point) != eval);
	T.absorb("v", proof.v);
	F q;
	T.squeeze("r", q);
	// B = P_0 + q P_1
	std::vector<F> B = P0;
	for (size_t i = 0; i < n / 2; i++) B[i] += q * P1[i];
	F c[3];
	Base::divideByZ(c, B.data(), n, u);
	CYBOZU_TEST_ASSERT(ck.commit(proof.w, B.data() + 3, n - 3, zero));
	Transcript<F> tv("hk");
	CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, tv, comm, point, eval, proof));
}

CYBOZU_TEST_AUTO(hyperkzg)
{
	typedef HyperKZGc2<BnEngine> HK2;
	typedef HyperKZGc1<BnEngine> HK1;
	for (size_t ell = 1; ell <= 4; ell++) {
		testHyperKZG<HK2>("HyperKZGc2", 2, ell, false);
		testHyperKZG<HK1>("HyperKZGc1", 1, ell, false);
	}
	testHyperKZG<HK2>("HyperKZGc2", 2, 14, true);
	testHyperKZG<HK1>("HyperKZGc1", 1, 14, true);
}
