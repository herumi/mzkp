#include <mzkp/mzkp.hpp>
#include <mzkp/direct.hpp>
#include <mzkp/circom.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <stdio.h>
#include <stdlib.h>

using namespace mzkp;
typedef mcl::Fr Fr;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
}

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

// a writer of the binary format of iden3
struct BinWriter {
	std::vector<uint8_t> buf;
	void put(const void *p, size_t n)
	{
		const uint8_t *q = static_cast<const uint8_t*>(p);
		buf.insert(buf.end(), q, q + n);
	}
	void u32(uint32_t v)
	{
		uint8_t t[4];
		for (int i = 0; i < 4; i++) t[i] = uint8_t(v >> (8 * i));
		put(t, 4);
	}
	void u64(uint64_t v)
	{
		u32(uint32_t(v));
		u32(uint32_t(v >> 32));
	}
	void fr(const Fr& x)
	{
		uint8_t t[32];
		CYBOZU_TEST_EQUAL(x.serialize(t, 32), 32u);
		put(t, 32);
	}
	void prime()
	{
		// r = (-1) + 1
		uint8_t t[32];
		Fr m = -1;
		CYBOZU_TEST_EQUAL(m.serialize(t, 32), 32u);
		t[0]++; // r - 1 is even
		put(t, 32);
	}
	void section(uint32_t id, const BinWriter& body)
	{
		u32(id);
		u64(body.buf.size());
		put(body.buf.data(), body.buf.size());
	}
};

typedef std::vector<std::pair<uint32_t, Fr> > LC;

/*
	y = x^3 + x + c (y : public output, c : public input, x : private input)
	the wires : 0 = 1, 1 = y, 2 = c, 3 = x, 4 = x2, 5 = x3
	  x * x = x2
	  x2 * x = x3
	  (x3 + x + c) * 1 = y
*/
struct CubicFiles {
	std::vector<uint8_t> r1cs;
	std::vector<uint8_t> wtns;
	Fr x, c, y;
	static void putLC(BinWriter& w, const LC& lc)
	{
		w.u32(uint32_t(lc.size()));
		for (size_t i = 0; i < lc.size(); i++) {
			w.u32(lc[i].first);
			w.fr(lc[i].second);
		}
	}
	void make(const Fr& _x, const Fr& _c)
	{
		x = _x;
		c = _c;
		Fr x2 = x * x;
		Fr x3 = x2 * x;
		y = x3 + x + c;
		const Fr one = 1;
		{
			BinWriter header;
			header.u32(32);
			header.prime();
			header.u32(6); // nWires
			header.u32(1); // nPubOut
			header.u32(1); // nPubIn
			header.u32(1); // nPrvIn
			header.u64(6); // nLabels
			header.u32(3); // nConstraints
			BinWriter cons;
			putLC(cons, LC{ {3, one} });
			putLC(cons, LC{ {3, one} });
			putLC(cons, LC{ {4, one} });
			putLC(cons, LC{ {4, one} });
			putLC(cons, LC{ {3, one} });
			putLC(cons, LC{ {5, one} });
			putLC(cons, LC{ {2, one}, {3, one}, {5, one} });
			putLC(cons, LC{ {0, one} });
			putLC(cons, LC{ {1, one} });
			BinWriter map;
			for (uint64_t i = 0; i < 6; i++) map.u64(i);
			BinWriter w;
			w.put("r1cs", 4);
			w.u32(1);
			w.u32(3);
			// the constraints before the header (the order is free)
			w.section(2, cons);
			w.section(1, header);
			w.section(3, map);
			r1cs = w.buf;
		}
		makeWtns(wtns, y);
	}
	void makeWtns(std::vector<uint8_t>& out, const Fr& yv) const
	{
		Fr x2 = x * x;
		Fr x3 = x2 * x;
		BinWriter header;
		header.u32(32);
		header.prime();
		header.u32(6);
		BinWriter vals;
		vals.fr(1);
		vals.fr(yv);
		vals.fr(c);
		vals.fr(x);
		vals.fr(x2);
		vals.fr(x3);
		BinWriter w;
		w.put("wtns", 4);
		w.u32(2);
		w.u32(2);
		w.section(1, header);
		w.section(2, vals);
		out = w.buf;
	}
};

CYBOZU_TEST_AUTO(load)
{
	CubicFiles f;
	f.make(3, 5);
	CircomR1CS r1cs;
	CYBOZU_TEST_ASSERT(r1cs.load(f.r1cs.data(), f.r1cs.size()));
	CYBOZU_TEST_EQUAL(r1cs.numWires, 6u);
	CYBOZU_TEST_EQUAL(r1cs.numPubOut, 1u);
	CYBOZU_TEST_EQUAL(r1cs.numPubIn, 1u);
	CYBOZU_TEST_EQUAL(r1cs.numPrvIn, 1u);
	CYBOZU_TEST_EQUAL(r1cs.numPublic(), 2u);
	CYBOZU_TEST_EQUAL(r1cs.shape.numCons, 3u);
	CYBOZU_TEST_EQUAL(r1cs.shape.numVars, 3u);
	CYBOZU_TEST_EQUAL(r1cs.shape.numIO, 2u);
	CYBOZU_TEST_EQUAL(r1cs.shape.A.nnz(), 5u);
	CYBOZU_TEST_EQUAL(r1cs.shape.B.nnz(), 3u);
	CYBOZU_TEST_EQUAL(r1cs.shape.C.nnz(), 3u);
	std::vector<Fr> W, X;
	CYBOZU_TEST_ASSERT(r1cs.loadWitness(W, X, f.wtns.data(), f.wtns.size()));
	CYBOZU_TEST_EQUAL(W.size(), 3u);
	CYBOZU_TEST_EQUAL(X.size(), 2u);
	CYBOZU_TEST_EQUAL(X[0], f.y);
	CYBOZU_TEST_EQUAL(X[1], f.c);
	CYBOZU_TEST_EQUAL(W[0], f.x);
	CYBOZU_TEST_EQUAL(f.y, Fr(35));
	CYBOZU_TEST_ASSERT(r1cs.shape.isSatZ(W.data(), Fr(1), X.data(), 0));
	X[0] += 1;
	CYBOZU_TEST_ASSERT(!r1cs.shape.isSatZ(W.data(), Fr(1), X.data(), 0));
}

CYBOZU_TEST_AUTO(broken)
{
	CubicFiles f;
	f.make(3, 5);
	CircomR1CS r1cs;
	CYBOZU_TEST_ASSERT(r1cs.load(f.r1cs.data(), f.r1cs.size()));
	std::vector<Fr> W, X;
	// truncated
	for (size_t n = 0; n < f.r1cs.size(); n++) {
		CircomR1CS t;
		CYBOZU_TEST_ASSERT(!t.load(f.r1cs.data(), n));
	}
	for (size_t n = 0; n < f.wtns.size(); n++) {
		CYBOZU_TEST_ASSERT(!r1cs.loadWitness(W, X, f.wtns.data(), n));
	}
	// the magic, the version
	{
		std::vector<uint8_t> b = f.r1cs;
		b[0] ^= 1;
		CircomR1CS t;
		CYBOZU_TEST_ASSERT(!t.load(b.data(), b.size()));
		b = f.r1cs;
		b[4] = 2;
		CYBOZU_TEST_ASSERT(!t.load(b.data(), b.size()));
		// the other file
		CYBOZU_TEST_ASSERT(!t.load(f.wtns.data(), f.wtns.size()));
		CYBOZU_TEST_ASSERT(!r1cs.loadWitness(W, X, f.r1cs.data(), f.r1cs.size()));
	}
	// a flip of each byte never crashes
	for (size_t i = 0; i < f.r1cs.size(); i++) {
		std::vector<uint8_t> b = f.r1cs;
		b[i] ^= 0x80;
		CircomR1CS t;
		t.load(b.data(), b.size());
	}
	for (size_t i = 0; i < f.wtns.size(); i++) {
		std::vector<uint8_t> b = f.wtns;
		b[i] ^= 0x80;
		r1cs.loadWitness(W, X, b.data(), b.size());
	}
	// the prime of the other field
	{
		BinWriter header;
		header.u32(32);
		uint8_t p[32];
		mcl::Fp m = -1;
		CYBOZU_TEST_EQUAL(m.serialize(p, 32), 32u);
		p[0]++;
		header.put(p, 32);
		header.u32(6);
		BinWriter vals;
		for (int i = 0; i < 6; i++) vals.fr(1);
		BinWriter w;
		w.put("wtns", 4);
		w.u32(2);
		w.u32(2);
		w.section(1, header);
		w.section(2, vals);
		CYBOZU_TEST_ASSERT(!r1cs.loadWitness(W, X, w.buf.data(), w.buf.size()));
	}
	// a missing file
	{
		CircomR1CS t;
		CYBOZU_TEST_ASSERT(!t.load("no-such-file.r1cs"));
		CYBOZU_TEST_ASSERT(!r1cs.loadWitness(W, X, "no-such-file.wtns"));
		// a directory
		CYBOZU_TEST_ASSERT(!t.load("."));
		CYBOZU_TEST_ASSERT(!r1cs.loadWitness(W, X, "."));
	}
}

template<class DS>
void testDirect(const char *name, const DirectPublicParams& pp, const CubicFiles& f, const CircomR1CS& r1cs)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DS::setup(pk, vk, pp));
	std::vector<Fr> W, X;
	CYBOZU_TEST_ASSERT(r1cs.loadWitness(W, X, f.wtns.data(), f.wtns.size()));
	DS ds;
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, W, X));
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
	printf("%s : proof %zu bytes\n", name, ds.getSerializedByteSize());
	// the precomputed random pair
	{
		typename DS::Precomputed pre;
		CYBOZU_TEST_ASSERT(DS::precompute(pre, pp));
		DS d1;
		CYBOZU_TEST_ASSERT(d1.prove(pp, pk, W, X, &pre));
		CYBOZU_TEST_ASSERT(!pre.isReady());
		CYBOZU_TEST_ASSERT(d1.verify(vk, pp, X));
	}
	// the public values
	{
		std::vector<Fr> X2 = X;
		X2[0] += 1;
		CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
		X2 = X;
		X2[1] += 1;
		CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
		X2 = X;
		X2.pop_back();
		CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X2));
	}
	// a wrong witness
	{
		DS bad;
		std::vector<Fr> W2 = W;
		W2[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, W2, X));
		std::vector<Fr> X2 = X;
		X2[0] += 1;
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, W, X2));
		W2 = W;
		W2.pop_back();
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, W2, X));
		// a witness file of another output
		std::vector<uint8_t> wtns;
		f.makeWtns(wtns, f.y + Fr(1));
		CYBOZU_TEST_ASSERT(r1cs.loadWitness(W2, X2, wtns.data(), wtns.size()));
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, W2, X2));
	}
	// serialize
	{
		std::vector<uint8_t> buf(ds.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(ds.serialize(buf.data(), buf.size()), buf.size());
		DS ds2;
		CYBOZU_TEST_ASSERT(ds2.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(ds2 == ds);
		CYBOZU_TEST_ASSERT(ds2.verify(vk, pp, X));
	}
}

// a failure of load leaves the object empty, so loadWitness does not use numWires of the rejected file
CYBOZU_TEST_AUTO(loadFail)
{
	CubicFiles f;
	f.make(3, 5);
	const uint32_t N = 100000;
	// rejected after the header is read: numCons is larger than the section of the constraints
	std::vector<uint8_t> bad;
	{
		BinWriter header;
		header.u32(32);
		header.prime();
		header.u32(N); // nWires
		header.u32(1);
		header.u32(1);
		header.u32(1);
		header.u64(N);
		header.u32(0x7fffffff); // nConstraints
		BinWriter cons;
		cons.u32(0);
		BinWriter w;
		w.put("r1cs", 4);
		w.u32(1);
		w.u32(2);
		w.section(1, header);
		w.section(2, cons);
		bad = w.buf;
	}
	// the witness of N wires
	std::vector<uint8_t> wtns;
	{
		BinWriter header;
		header.u32(32);
		header.prime();
		header.u32(N);
		BinWriter vals;
		vals.buf.resize(size_t(N) * 32, 0);
		for (uint32_t i = 0; i < N; i++) vals.buf[size_t(i) * 32] = 1;
		BinWriter w;
		w.put("wtns", 4);
		w.u32(2);
		w.u32(2);
		w.section(1, header);
		w.section(2, vals);
		wtns = w.buf;
	}
	std::vector<Fr> W, X;
	for (int mode = 0; mode < 3; mode++) {
		CircomR1CS r;
		if (mode != 1) CYBOZU_TEST_ASSERT(r.load(f.r1cs.data(), f.r1cs.size()));
		if (mode == 2) {
			CYBOZU_TEST_ASSERT(!r.load("no-such-file.r1cs"));
		} else {
			CYBOZU_TEST_ASSERT(!r.load(bad.data(), bad.size()));
		}
		CYBOZU_TEST_EQUAL(r.numWires, 0u);
		CYBOZU_TEST_EQUAL(r.numPublic(), 0u);
		CYBOZU_TEST_EQUAL(r.numPrvIn, 0u);
		CYBOZU_TEST_ASSERT(r.shape == R1CSShape<Fr>());
		CYBOZU_TEST_ASSERT(!r.loadWitness(W, X, wtns.data(), wtns.size()));
		CYBOZU_TEST_ASSERT(!r.loadWitness(W, X, f.wtns.data(), f.wtns.size()));
		// the object is usable again
		CYBOZU_TEST_ASSERT(r.load(f.r1cs.data(), f.r1cs.size()));
		CYBOZU_TEST_EQUAL(r.numWires, 6u);
		CYBOZU_TEST_ASSERT(r.loadWitness(W, X, f.wtns.data(), f.wtns.size()));
	}
	// a byte after the last section, a section with a fraction of a value
	{
		CircomR1CS r;
		std::vector<uint8_t> t = f.r1cs;
		t.push_back(0);
		CYBOZU_TEST_ASSERT(!r.load(t.data(), t.size()));
		CYBOZU_TEST_ASSERT(r.load(f.r1cs.data(), f.r1cs.size()));
		t = f.wtns;
		t.push_back(0);
		CYBOZU_TEST_ASSERT(!r.loadWitness(W, X, t.data(), t.size()));
		for (int extra = 0; extra < 2; extra++) {
			BinWriter header;
			header.u32(32);
			header.prime();
			header.u32(6);
			BinWriter vals;
			vals.buf.resize(6 * 32 + extra, 0);
			vals.buf[0] = 1;
			BinWriter w;
			w.put("wtns", 4);
			w.u32(2);
			w.u32(2);
			w.section(1, header);
			w.section(2, vals);
			// the values do not satisfy the circuit, which is not checked
			CYBOZU_TEST_EQUAL(r.loadWitness(W, X, w.buf.data(), w.buf.size()), extra == 0);
		}
	}
	// numWires which does not match shape
	{
		CircomR1CS r;
		CYBOZU_TEST_ASSERT(r.load(f.r1cs.data(), f.r1cs.size()));
		r.numWires = N;
		CYBOZU_TEST_ASSERT(!r.loadWitness(W, X, wtns.data(), wtns.size()));
	}
}

CYBOZU_TEST_AUTO(direct)
{
	CubicFiles f;
	f.make(3, 5);
	CircomR1CS r1cs;
	CYBOZU_TEST_ASSERT(r1cs.load(f.r1cs.data(), f.r1cs.size()));
	{
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(r1cs.shape));
		CYBOZU_TEST_ASSERT(!pp.isKZG());
		CYBOZU_TEST_EQUAL(pp.numCons(), 3u);
		CYBOZU_TEST_EQUAL(pp.numIO(), 2u);
		testDirect<DirectSNARK>("IPA", pp, f, r1cs);
		// serialize
		std::vector<uint8_t> buf(pp.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(pp.serialize(buf.data(), buf.size()), buf.size());
		DirectPublicParams pp2;
		CYBOZU_TEST_ASSERT(pp2.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(pp2 == pp);
	}
	{
		DirectPublicParams pp0;
		CYBOZU_TEST_ASSERT(pp0.setup(r1cs.shape));
		KZGSRS srs;
		srs.setupInsecure(pp0.keySize(true));
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setupKZG(r1cs.shape, srs));
		CYBOZU_TEST_ASSERT(pp.isKZG());
		testDirect<DirectSNARKKZG>("HyperKZG", pp, f, r1cs);
		DirectPublicParams ppp;
		CYBOZU_TEST_ASSERT(ppp.setupKZG(r1cs.shape, srs, true));
		testDirect<DirectSNARKPP>("preprocessing", ppp, f, r1cs);
	}
	// an empty shape
	{
		R1CSShape<Fr> S;
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(!pp.setup(S));
	}
}

/*
	the files made by circom and snarkjs :
	MZKP_CIRCOM_R1CS=circuit.r1cs MZKP_CIRCOM_WTNS=witness.wtns bin/circom_test.exe
*/
CYBOZU_TEST_AUTO(file)
{
	const char *r1csPath = getenv("MZKP_CIRCOM_R1CS");
	const char *wtnsPath = getenv("MZKP_CIRCOM_WTNS");
	if (r1csPath == 0 || wtnsPath == 0) {
		printf("skip (MZKP_CIRCOM_R1CS and MZKP_CIRCOM_WTNS are not set)\n");
		return;
	}
	CircomR1CS r1cs;
	const bool loaded = r1cs.load(r1csPath);
	CYBOZU_TEST_ASSERT(loaded);
	if (!loaded) return;
	const R1CSShape<Fr>& S = r1cs.shape;
	printf("%s : numCons %u numVars %u numIO %u (pubOut %u pubIn %u prvIn %u) nnz %zu %zu %zu\n", r1csPath, S.numCons, S.numVars, S.numIO, r1cs.numPubOut, r1cs.numPubIn, r1cs.numPrvIn, S.A.nnz(), S.B.nnz(), S.C.nnz());
	std::vector<Fr> W, X;
	const bool loadedW = r1cs.loadWitness(W, X, wtnsPath);
	CYBOZU_TEST_ASSERT(loadedW);
	if (!loadedW) return;
	CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), Fr(1), X.data(), 0));
	DirectPublicParams pp;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(pp.setup(S));
	clk.end();
	const double setupMsec = msec(clk);
	DirectSNARK::ProverKey pk;
	DirectSNARK::VerifierKey vk;
	CYBOZU_TEST_ASSERT(DirectSNARK::setup(pk, vk, pp));
	DirectSNARK ds;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(ds.prove(pp, pk, W, X));
	clk.end();
	const double proveMsec = msec(clk);
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(ds.verify(vk, pp, X));
	clk.end();
	printf("IPA : setup %.1f msec prove %.1f msec verify %.2f msec proof %zu bytes\n", setupMsec, proveMsec, msec(clk), ds.getSerializedByteSize());
	if (!X.empty()) {
		X[0] += 1;
		CYBOZU_TEST_ASSERT(!ds.verify(vk, pp, X));
	}
}
