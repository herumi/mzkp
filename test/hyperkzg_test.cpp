#include <mnova/kzg.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>
#include <stdlib.h>

using namespace mnova;
typedef mcl::Fr F;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	bool b;
	init(&b);
	CYBOZU_TEST_ASSERT(b);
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
	// random tau
	KZGSRS srs2;
	srs2.setupInsecure(4);
	CYBOZU_TEST_ASSERT(srs2.isValid());
	CYBOZU_TEST_ASSERT(srs2.tauG1[1] != srs.tauG1[1]);
	// G2 bytes round trip
	std::vector<uint8_t> bytes;
	srs.getG2Bytes(bytes);
	mcl::G2 a, b;
	CYBOZU_TEST_ASSERT(KZGSRS::parseG2Bytes(a, b, bytes));
	CYBOZU_TEST_EQUAL(a, srs.g2);
	CYBOZU_TEST_EQUAL(b, srs.tauG2);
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
	const char *path = "/tmp/mnova_test_pot4.ptau";
	CYBOZU_TEST_ASSERT(srs.savePtau(path, power));
	KZGSRS srs2;
	CYBOZU_TEST_ASSERT(srs2.loadPtau(path, 1 << power));
	CYBOZU_TEST_EQUAL(srs2.size(), size_t(1) << power);
	for (size_t i = 0; i < srs2.size(); i++) CYBOZU_TEST_EQUAL(srs2.tauG1[i], srs.tauG1[i]);
	CYBOZU_TEST_EQUAL(srs2.g2, srs.g2);
	CYBOZU_TEST_EQUAL(srs2.tauG2, srs.tauG2);
	CYBOZU_TEST_ASSERT(srs2.isValid());
	// too many points requested
	CYBOZU_TEST_ASSERT(!srs2.loadPtau(path, 1 << (power + 1)));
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

// set MNOVA_PTAU=/path/to/powersOfTau28_hez_final_XX.ptau to test the loader with a real file
CYBOZU_TEST_AUTO(ptau)
{
	const char *path = getenv("MNOVA_PTAU");
	if (path == 0) {
		printf("skip ptau test (set MNOVA_PTAU)\n");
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
	printf("ptau ok : %s\n", path);
}

#include <mnova/spartan/hyperkzg.hpp>
#include <mnova/spartan/ipa.hpp>
#include <cybozu/benchmark.hpp>

void testHyperKZG(size_t ell, bool timing)
{
	typedef HyperKZG<BnEngine> HK;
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
	CYBOZU_TEST_EQUAL(vk.tauH, srs.tauG2);
	std::vector<F> poly(n), point(ell);
	for (size_t i = 0; i < n; i++) setRand(poly[i]);
	for (size_t i = 0; i < ell; i++) setRand(point[i]);
	F zero;
	zero.clear();
	mcl::G1 comm;
	CYBOZU_TEST_ASSERT(ck.commit(comm, poly, zero));
	F eval = MultilinearPoly<F>(poly).evaluate(point);
	HK::Proof proof;
	cybozu::CpuClock clk;
	clk.begin();
	Transcript<F> tp("hk");
	CYBOZU_TEST_ASSERT(HK::prove(proof, ck, pk, tp, comm, poly, point, eval));
	clk.end();
	double tProve = clk.getClock() / 3e6;
	CYBOZU_TEST_EQUAL(proof.com.size(), ell - 1);
	CYBOZU_TEST_EQUAL(proof.v.size(), 3 * ell);
	clk.clear();
	clk.begin();
	Transcript<F> tv("hk");
	CYBOZU_TEST_ASSERT(HK::verify(vk, ck, tv, comm, point, eval, proof));
	clk.end();
	double tVerify = clk.getClock() / 3e6;
	local::Writer w(0, 0);
	proof.save(w);
	if (timing) {
		printf("HyperKZG ell=%zu prove %.1f msec verify %.2f msec proof %zu bytes\n", ell, tProve, tVerify, w.pos);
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
		tProve = clk.getClock() / 3e6;
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(IPA<mcl::G1>::verify(ivk, ckp, t2, c2, point, eval, ip));
		clk.end();
		local::Writer w2(0, 0);
		ip.save(w2);
		printf("IPA      ell=%zu prove %.1f msec verify %.2f msec proof %zu bytes\n", ell, tProve, clk.getClock() / 3e6, w2.pos);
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
		HK::Proof bad = proof;
		bad.w[1] += ck.h;
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t, comm, point, eval, bad));
		bad = proof;
		bad.w[0] += ck.h;
		Transcript<F> t0("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(vk, ck, t0, comm, point, eval, bad));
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
	{
		HK::VerifierKey badVk = vk;
		mcl::G2::dbl(badVk.tauH, badVk.tauH);
		Transcript<F> t("hk");
		CYBOZU_TEST_ASSERT(!HK::verify(badVk, ck, t, comm, point, eval, proof));
	}
	// serialize
	{
		std::vector<uint8_t> buf(w.pos);
		local::Writer w2(buf.data(), buf.size());
		proof.save(w2);
		local::Reader r(buf.data(), buf.size());
		HK::Proof p2;
		p2.load(r);
		CYBOZU_TEST_ASSERT(r.ok);
		CYBOZU_TEST_ASSERT(p2 == proof);
	}
	// a Pedersen key is rejected
	{
		CommitmentKey<mcl::G1> ped;
		ped.setup("x", n);
		HK::ProverKey pk2;
		HK::VerifierKey vk2;
		CYBOZU_TEST_ASSERT(!HK::setup(pk2, vk2, ped));
	}
}

// divideByLinear (in place, parallel) against the definition
CYBOZU_TEST_AUTO(divideByLinear)
{
	typedef HyperKZG<BnEngine> HK;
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

CYBOZU_TEST_AUTO(hyperkzg)
{
	testHyperKZG(1, false);
	testHyperKZG(2, false);
	testHyperKZG(3, false);
	testHyperKZG(4, false);
	testHyperKZG(14, true);
}
