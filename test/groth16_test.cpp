#include <mzkp/mzkp.hpp>
#include <mzkp/groth16.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "groth16_test_data.hpp"

using namespace mzkp;
typedef mcl::Fr Fr;
typedef mcl::Fp Fp;
typedef mcl::Fp2 Fp2;
typedef mcl::G1 G1;
typedef mcl::G2 G2;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

static bool readFile(std::string& s, const char *path)
{
	FILE *fp = fopen(path, "rb");
	if (fp == 0) return false;
	s.clear();
	char buf[4096];
	size_t n;
	while ((n = fread(buf, 1, sizeof(buf), fp)) > 0) s.append(buf, n);
	fclose(fp);
	return true;
}

// the cubic circuit : y = x^3 + x + c, X = (y, c)
struct Cubic {
	Groth16VerifyingKey vk;
	Groth16Proof proof;
	std::vector<Fr> X;
	bool load()
	{
		if (!vk.loadZkey(g_cubicZkey, sizeof(g_cubicZkey))) return false;
		if (!proof.setJson(g_cubicProofJson, strlen(g_cubicProofJson))) return false;
		return groth16SetPublicJson(X, g_cubicPublicJson, strlen(g_cubicPublicJson));
	}
};

CYBOZU_TEST_AUTO(verify)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	const Groth16VerifyingKey& vk = c.vk;
	CYBOZU_TEST_EQUAL(vk.numPublic(), 2u);
	CYBOZU_TEST_EQUAL(c.X.size(), 2u);
	CYBOZU_TEST_EQUAL(c.X[0], 35);
	CYBOZU_TEST_EQUAL(c.X[1], 5);
	// the key has a contribution, so gamma2 != delta2
	CYBOZU_TEST_ASSERT(vk.gamma2 != vk.delta2);
	CYBOZU_TEST_ASSERT(vk.verify(c.proof, c.X));
	CYBOZU_TEST_ASSERT(vk.verify(c.proof, c.X.data(), c.X.size()));

	// wrong public signals
	{
		std::vector<Fr> X = c.X;
		X[0] += 1;
		CYBOZU_TEST_ASSERT(!vk.verify(c.proof, X));
		X = c.X;
		X[1] += 1;
		CYBOZU_TEST_ASSERT(!vk.verify(c.proof, X));
		X = c.X;
		std::swap(X[0], X[1]);
		CYBOZU_TEST_ASSERT(!vk.verify(c.proof, X));
		// the number of the signals
		CYBOZU_TEST_ASSERT(!vk.verify(c.proof, c.X.data(), 1));
		CYBOZU_TEST_ASSERT(!vk.verify(c.proof, c.X.data(), 0));
		X = c.X;
		X.push_back(0);
		CYBOZU_TEST_ASSERT(!vk.verify(c.proof, X));
	}
	// wrong proofs
	{
		Groth16Proof p = c.proof;
		G1::dbl(p.A, p.A);
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		p = c.proof;
		G2::dbl(p.B, p.B);
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		p = c.proof;
		G1::dbl(p.C, p.C);
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		p = c.proof;
		std::swap(p.A, p.C);
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		p = c.proof;
		G1::neg(p.A, p.A);
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		// (2A, B/2, C) is another valid proof (Groth16 is malleable)
		p = c.proof;
		G1::dbl(p.A, p.A);
		Fr half = 2;
		Fr::inv(half, half);
		G2::mul(p.B, p.B, half);
		CYBOZU_TEST_ASSERT(vk.verify(p, c.X));
		// zero
		p = c.proof;
		p.A.clear();
		CYBOZU_TEST_ASSERT(!p.isValid());
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		p = c.proof;
		p.B.clear();
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		p = c.proof;
		p.C.clear();
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
		CYBOZU_TEST_ASSERT(!vk.verify(Groth16Proof(), c.X));
	}
	// a point of the twist which is not in G2 (the order is not r)
	{
		G2 Q;
		Fp2 x(1, 0), y;
		for (;;) {
			Fp2 t;
			Fp2::sqr(t, x);
			t *= x;
			t += G2::b_;
			if (Fp2::squareRoot(y, t)) {
				bool b;
				const bool save = G2::verifyOrder_;
				mcl::verifyOrderG2(false);
				Q.set(&b, x, y);
				mcl::verifyOrderG2(save);
				CYBOZU_TEST_ASSERT(b);
				if (!Q.isValidOrder()) break;
			}
			x.a += 1;
		}
		Groth16Proof p = c.proof;
		p.B = Q;
		CYBOZU_TEST_ASSERT(!p.isValid());
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
	}
	// a key of another circuit / broken keys
	{
		Groth16VerifyingKey vk2 = vk;
		std::swap(vk2.gamma2, vk2.delta2);
		vk2.update();
		CYBOZU_TEST_ASSERT(!vk2.verify(c.proof, c.X));
		vk2 = vk;
		std::swap(vk2.IC[1], vk2.IC[2]);
		CYBOZU_TEST_ASSERT(!vk2.verify(c.proof, c.X));
		vk2 = vk;
		G1::dbl(vk2.alpha1, vk2.alpha1);
		vk2.update();
		CYBOZU_TEST_ASSERT(!vk2.verify(c.proof, c.X));
		Groth16VerifyingKey empty;
		CYBOZU_TEST_ASSERT(!empty.verify(c.proof, c.X));
		CYBOZU_TEST_ASSERT(!empty.verify(c.proof, c.X.data(), 0));
	}
}

CYBOZU_TEST_AUTO(serialize)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	// the proof
	{
		uint8_t buf[256];
		const size_t n = c.proof.serialize(buf, sizeof(buf));
		CYBOZU_TEST_EQUAL(n, Groth16Proof::getSerializedSize());
		CYBOZU_TEST_EQUAL(n, BASE_BYTE * 4);
		CYBOZU_TEST_EQUAL(c.proof.serialize(buf, n - 1), 0u);
		Groth16Proof p;
		CYBOZU_TEST_EQUAL(p.deserialize(buf, n), n);
		CYBOZU_TEST_ASSERT(p.A == c.proof.A && p.B == c.proof.B && p.C == c.proof.C);
		CYBOZU_TEST_ASSERT(c.vk.verify(p, c.X));
		for (size_t i = 0; i < n; i++) {
			CYBOZU_TEST_EQUAL(p.deserialize(buf, i), 0u);
		}
		// the zero points are rejected
		memset(buf, 0, sizeof(buf));
		CYBOZU_TEST_EQUAL(p.deserialize(buf, n), 0u);
	}
	// JSON
	{
		const std::string s = c.proof.getJson();
		CYBOZU_TEST_EQUAL(s + "\n", g_cubicProofJson); // the same text as snarkjs
		Groth16Proof p;
		CYBOZU_TEST_ASSERT(p.setJson(s));
		CYBOZU_TEST_ASSERT(p.A == c.proof.A && p.B == c.proof.B && p.C == c.proof.C);
		// a truncated text (the part after the value of pi_c is not read)
		const size_t last = s.rfind("\"1\"") + 3;
		for (size_t i = 0; i < last; i++) {
			CYBOZU_TEST_ASSERT(!p.setJson(s.c_str(), i));
		}
		CYBOZU_TEST_ASSERT(p.setJson(s.c_str(), last));
		CYBOZU_TEST_ASSERT(!p.setJson(""));
		CYBOZU_TEST_ASSERT(!p.setJson("{}"));
		// y of pi_a is changed
		std::string t = s;
		const size_t pos = t.find("\",\n  \"1\"");
		CYBOZU_TEST_ASSERT(pos != std::string::npos);
		t[pos - 1] = t[pos - 1] == '0' ? '1' : '0';
		CYBOZU_TEST_ASSERT(!p.setJson(t));
		// the order of the keys does not matter
		const char *swapped = "{\"pi_c\":[\"1\",\"2\",\"1\"],\"pi_b\":[],\"pi_a\":[]}";
		CYBOZU_TEST_ASSERT(!p.setJson(swapped, strlen(swapped)));
	}
	// the public signals
	{
		std::vector<Fr> X;
		const char *ok[] = { "[]", " [ ] ", "[\"0\"]", "[\"1\",\"2\",\"3\"]", "[\n \"35\",\n \"5\"\n]\n" };
		const size_t okN[] = { 0, 0, 1, 3, 2 };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(ok); i++) {
			CYBOZU_TEST_ASSERT(groth16SetPublicJson(X, ok[i], strlen(ok[i])));
			CYBOZU_TEST_EQUAL(X.size(), okN[i]);
		}
		CYBOZU_TEST_EQUAL(X[0], 35);
		CYBOZU_TEST_EQUAL(X[1], 5);
		const char *ng[] = {
			"", "\"1\"", "[\"1\"", "[\"1", "[\"abc\"]", "[\"1a\"]", "[\"\"]", "[\"-1\"]", "[\"0x10\"]",
			// r
			"[\"21888242871839275222246405745257275088548364400416034343698204186575808495617\"]",
		};
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(ng); i++) {
			CYBOZU_TEST_ASSERT(!groth16SetPublicJson(X, ng[i], strlen(ng[i])));
		}
		// r - 1
		const char *max = "[\"21888242871839275222246405745257275088548364400416034343698204186575808495616\"]";
		CYBOZU_TEST_ASSERT(groth16SetPublicJson(X, max, strlen(max)));
		CYBOZU_TEST_EQUAL(X[0], -1);
	}
	// the key
	{
		const Groth16VerifyingKey& vk = c.vk;
		std::vector<uint8_t> buf(vk.getSerializedSize());
		CYBOZU_TEST_EQUAL(buf.size(), BASE_BYTE * 7 + 8 + BASE_BYTE * 3);
		CYBOZU_TEST_EQUAL(vk.serialize(buf.data(), buf.size()), buf.size());
		CYBOZU_TEST_EQUAL(vk.serialize(buf.data(), buf.size() - 1), 0u);
		Groth16VerifyingKey vk2;
		CYBOZU_TEST_EQUAL(vk2.deserialize(buf.data(), buf.size()), buf.size());
		CYBOZU_TEST_ASSERT(vk2.alpha1 == vk.alpha1 && vk2.beta2 == vk.beta2 && vk2.gamma2 == vk.gamma2 && vk2.delta2 == vk.delta2);
		CYBOZU_TEST_ASSERT(vk2.IC == vk.IC);
		CYBOZU_TEST_ASSERT(vk2.alphaBeta == vk.alphaBeta);
		CYBOZU_TEST_ASSERT(vk2.verify(c.proof, c.X));
		for (size_t i = 0; i < buf.size(); i++) {
			Groth16VerifyingKey vk3;
			CYBOZU_TEST_EQUAL(vk3.deserialize(buf.data(), i), 0u);
		}
	}
}

CYBOZU_TEST_AUTO(zkey)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	const size_t n = sizeof(g_cubicZkey);
	{
		local::ZkeyHeader h;
		CYBOZU_TEST_ASSERT(h.parse(g_cubicZkey, n));
		CYBOZU_TEST_EQUAL(h.numVars, 6u);
		CYBOZU_TEST_EQUAL(h.numPublic, 2u);
		CYBOZU_TEST_EQUAL(h.domainSize, 8u); // 2 constraints + (numPublic + 1) rows
		CYBOZU_TEST_EQUAL(h.sec[5].size, 6u * 64);
		CYBOZU_TEST_EQUAL(h.sec[6].size, 6u * 64);
		CYBOZU_TEST_EQUAL(h.sec[7].size, 6u * 128);
		CYBOZU_TEST_EQUAL(h.sec[8].size, 3u * 64);
		CYBOZU_TEST_EQUAL(h.sec[9].size, 8u * 64);
		// beta1 = beta G, beta2 = beta H, delta1 = delta G, delta2 = delta H
		mcl::GT e1, e2;
		mcl::pairing(e1, h.beta1, h.delta2);
		mcl::pairing(e2, h.delta1, h.beta2);
		CYBOZU_TEST_EQUAL(e1, e2);
		CYBOZU_TEST_ASSERT(h.beta2 == c.vk.beta2 && h.delta2 == c.vk.delta2);
	}
	// a truncated file
	for (size_t i = 0; i < n; i++) {
		Groth16VerifyingKey vk;
		const bool b = vk.loadZkey(g_cubicZkey, i);
		// the sections after IC (the contributions at the end) are not read
		if (b) {
			CYBOZU_TEST_ASSERT(vk.verify(c.proof, c.X));
		}
	}
	{
		Groth16VerifyingKey vk;
		CYBOZU_TEST_ASSERT(!vk.loadZkey(g_cubicZkey, 0));
		CYBOZU_TEST_ASSERT(!vk.loadZkey(g_cubicZkey, 100));
		CYBOZU_TEST_ASSERT(!vk.loadZkey(g_cubicR1cs, sizeof(g_cubicR1cs)));
		CYBOZU_TEST_ASSERT(!vk.loadZkey("no-such-file.zkey"));
	}
	// a broken byte : the key is rejected or the proof is rejected, or the byte is not used by the verifying key
	{
		std::vector<uint8_t> buf(g_cubicZkey, g_cubicZkey + n);
		local::ZkeyHeader h;
		CYBOZU_TEST_ASSERT(h.parse(buf.data(), n));
		size_t accepted = 0;
		for (size_t i = 0; i < n; i++) {
			buf[i] ^= 1;
			Groth16VerifyingKey vk;
			if (vk.loadZkey(buf.data(), n) && vk.verify(c.proof, c.X)) {
				// the byte is in a part which the verifier does not use
				const bool inHeader2 = h.sec[2].pos <= i && i < h.sec[2].pos + h.sec[2].size;
				const bool inIC = h.sec[3].pos <= i && i < h.sec[3].pos + h.sec[3].size;
				if (inIC) {
					CYBOZU_TEST_ASSERT(false);
				}
				if (inHeader2) {
					// nVars, domainSize, beta1 and delta1 are not used by the verifier
					const size_t off = i - h.sec[2].pos;
					const size_t top = 4 + 32 + 4 + 32;
					const bool unused = (top <= off && off < top + 4) || (top + 8 <= off && off < top + 12)
						|| (top + 12 + 64 <= off && off < top + 12 + 128) || (top + 12 + 128 + 256 <= off && off < top + 12 + 128 + 256 + 64);
					CYBOZU_TEST_ASSERT(unused);
				}
				accepted++;
			}
			buf[i] ^= 1;
		}
		printf("broken bytes accepted (not used by the verifier) : %zu / %zu\n", accepted, n);
	}
}

CYBOZU_TEST_AUTO(prove)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	Groth16ProvingKey pk;
	CYBOZU_TEST_ASSERT(pk.loadZkey(g_cubicZkey, sizeof(g_cubicZkey)));
	CYBOZU_TEST_EQUAL(pk.numVars, 6u);
	CYBOZU_TEST_EQUAL(pk.numPublic, 2u);
	CYBOZU_TEST_EQUAL(pk.domainSize, 8u);
	CYBOZU_TEST_EQUAL(pk.ntt.getN(), 8u);
	CYBOZU_TEST_EQUAL(pk.pA.size(), 6u);
	CYBOZU_TEST_EQUAL(pk.pC.size(), 3u);
	CYBOZU_TEST_EQUAL(pk.pH.size(), 8u);
	CYBOZU_TEST_EQUAL(pk.pB1.size(), pk.bIdx.size());
	CYBOZU_TEST_EQUAL(pk.pB2.size(), pk.bIdx.size());
	CYBOZU_TEST_ASSERT(pk.A.isValid() && pk.B.isValid());
	// two constraints and the rows of the wires 0, 1, 2 (A only)
	CYBOZU_TEST_EQUAL(pk.A.nnz(), 2u + 3u);
	CYBOZU_TEST_EQUAL(pk.B.nnz(), 2u);
	{
		// inc^2 = w, inc^domainSize = -1
		Fr t;
		Fr::sqr(t, pk.inc);
		CYBOZU_TEST_EQUAL(t, pk.ntt.getW());
		Fr::pow(t, pk.inc, pk.domainSize);
		CYBOZU_TEST_EQUAL(t, -1);
	}
	std::vector<Fr> z;
	CYBOZU_TEST_ASSERT(groth16LoadWitness(z, g_cubicWtns, sizeof(g_cubicWtns)));
	CYBOZU_TEST_EQUAL(z.size(), 6u);
	CYBOZU_TEST_EQUAL(z[0], 1);
	CYBOZU_TEST_EQUAL(z[1], 35); // y
	CYBOZU_TEST_EQUAL(z[2], 5); // c
	CYBOZU_TEST_EQUAL(z[3], 3); // x
	CYBOZU_TEST_EQUAL(groth16GetPublicJson(z.data() + 1, pk.numPublic) + "\n", g_cubicPublicJson);
	CYBOZU_TEST_EQUAL(groth16GetPublicJson(z.data(), 0), "[]");
	for (size_t i = 0; i < sizeof(g_cubicWtns); i++) {
		std::vector<Fr> t;
		CYBOZU_TEST_ASSERT(!groth16LoadWitness(t, g_cubicWtns, i));
	}

	const std::vector<Fr> X(z.begin() + 1, z.begin() + 1 + pk.numPublic);
	Groth16Proof p0, p1, p2;
	// r = s = 0 : deterministic
	CYBOZU_TEST_ASSERT(p0.proveWithRandom(pk, z.data(), z.size(), 0, 0));
	CYBOZU_TEST_ASSERT(c.vk.verify(p0, X));
	CYBOZU_TEST_ASSERT(p1.proveWithRandom(pk, z.data(), z.size(), 0, 0));
	CYBOZU_TEST_ASSERT(p0.A == p1.A && p0.B == p1.B && p0.C == p1.C);
	// random r and s
	CYBOZU_TEST_ASSERT(p1.prove(pk, z));
	CYBOZU_TEST_ASSERT(p2.prove(pk, z));
	CYBOZU_TEST_ASSERT(c.vk.verify(p1, X));
	CYBOZU_TEST_ASSERT(c.vk.verify(p2, X));
	CYBOZU_TEST_ASSERT(p1.A != p2.A && p1.B != p2.B && p1.C != p2.C);
	CYBOZU_TEST_ASSERT(p1.A != p0.A && p1.B != p0.B && p1.C != p0.C);
	CYBOZU_TEST_ASSERT(p1.A != c.proof.A);
	for (int i = 0; i < 10; i++) {
		Fr r, s;
		r.setByCSPRNG();
		s.setByCSPRNG();
		if (i == 0) r = 0;
		if (i == 1) s = 0;
		CYBOZU_TEST_ASSERT(p1.proveWithRandom(pk, z.data(), z.size(), r, s));
		CYBOZU_TEST_ASSERT(c.vk.verify(p1, X));
		// A = A0 + r delta1, B = B0 + s delta2
		G1 T;
		G1::mul(T, pk.delta1, r);
		CYBOZU_TEST_EQUAL(p1.A, p0.A + T);
		G2 T2;
		G2::mul(T2, pk.delta2, s);
		CYBOZU_TEST_EQUAL(p1.B, p0.B + T2);
	}
	// the JSON and the serialization of a new proof
	{
		Groth16Proof q;
		CYBOZU_TEST_ASSERT(q.setJson(p2.getJson()));
		CYBOZU_TEST_ASSERT(c.vk.verify(q, X));
		uint8_t buf[256];
		const size_t n = p2.serialize(buf, sizeof(buf));
		CYBOZU_TEST_ASSERT(n > 0);
		Groth16Proof q2;
		CYBOZU_TEST_EQUAL(q2.deserialize(buf, n), n);
		CYBOZU_TEST_ASSERT(c.vk.verify(q2, X));
	}
	// another witness : x = 4, c = 7, y = 75
	{
		std::vector<Fr> z2 = z;
		z2[3] = 4;
		z2[2] = 7;
		z2[1] = 4 * 4 * 4 + 4 + 7;
		// the internal signals : find x2 = 9 and x3 = 27 of z
		size_t i2 = 0, i3 = 0;
		for (size_t i = 4; i < 6; i++) {
			if (z[i] == 9) i2 = i;
			if (z[i] == 27) i3 = i;
		}
		CYBOZU_TEST_ASSERT(i2 != 0 && i3 != 0);
		z2[i2] = 16;
		z2[i3] = 64;
		CYBOZU_TEST_ASSERT(p1.prove(pk, z2));
		const std::vector<Fr> X2(z2.begin() + 1, z2.begin() + 3);
		CYBOZU_TEST_ASSERT(c.vk.verify(p1, X2));
		CYBOZU_TEST_ASSERT(!c.vk.verify(p1, X));
		// a wrong witness : the proof is made but it is not valid
		for (size_t i = 1; i < 6; i++) {
			std::vector<Fr> z3 = z2;
			z3[i] += 1;
			CYBOZU_TEST_ASSERT(p1.prove(pk, z3));
			const std::vector<Fr> X3(z3.begin() + 1, z3.begin() + 3);
			CYBOZU_TEST_ASSERT(!c.vk.verify(p1, X3));
			CYBOZU_TEST_ASSERT(!c.vk.verify(p1, X2));
		}
	}
	// wrong arguments
	{
		CYBOZU_TEST_ASSERT(!p1.prove(pk, z.data(), z.size() - 1));
		std::vector<Fr> z2 = z;
		z2.push_back(0);
		CYBOZU_TEST_ASSERT(!p1.prove(pk, z2));
		z2 = z;
		z2[0] = 2;
		CYBOZU_TEST_ASSERT(!p1.prove(pk, z2));
		Groth16ProvingKey empty;
		CYBOZU_TEST_ASSERT(!p1.prove(empty, z));
	}
	// a truncated file : the contributions at the end are not read
	{
		local::ZkeyHeader h;
		CYBOZU_TEST_ASSERT(h.parse(g_cubicZkey, sizeof(g_cubicZkey)));
		size_t need = 0;
		for (uint32_t i = 1; i <= 9; i++) {
			if (h.sec[i].pos + h.sec[i].size > need) need = h.sec[i].pos + h.sec[i].size;
		}
		for (size_t i = 0; i < sizeof(g_cubicZkey); i++) {
			Groth16ProvingKey pk2;
			const bool b = pk2.loadZkey(g_cubicZkey, i);
			if (b) {
				// all the sections are in the file
				CYBOZU_TEST_ASSERT(i >= need);
				CYBOZU_TEST_ASSERT(p1.prove(pk2, z) && c.vk.verify(p1, X));
			} else {
				CYBOZU_TEST_EQUAL(pk2.numVars, 0u);
			}
		}
		CYBOZU_TEST_ASSERT(!pk.loadZkey(g_cubicR1cs, sizeof(g_cubicR1cs)));
		CYBOZU_TEST_EQUAL(pk.numVars, 0u);
		CYBOZU_TEST_ASSERT(pk.pA.empty());
	}
}

static bool writeFile(const std::string& path, const std::string& s)
{
	FILE *fp = fopen(path.c_str(), "wb");
	if (fp == 0) return false;
	const bool b = fwrite(s.data(), 1, s.size(), fp) == s.size();
	fclose(fp);
	return b;
}

/*
	prove the witness of snarkjs and verify the proof :
	MZKP_GROTH16_ZKEY=circuit.zkey MZKP_GROTH16_WTNS=witness.wtns bin/groth16_test.exe
	MZKP_GROTH16_OUT=prefix writes prefix_proof.json and prefix_public.json (for snarkjs groth16 verify)
*/
CYBOZU_TEST_AUTO(proveFile)
{
	const char *zkeyPath = getenv("MZKP_GROTH16_ZKEY");
	const char *wtnsPath = getenv("MZKP_GROTH16_WTNS");
	const char *out = getenv("MZKP_GROTH16_OUT");
	if (zkeyPath == 0 || wtnsPath == 0) {
		printf("skip (MZKP_GROTH16_ZKEY and MZKP_GROTH16_WTNS are not set)\n");
		return;
	}
	Groth16ProvingKey pk;
	Groth16VerifyingKey vk;
	cybozu::CpuClock clk;
	clk.begin();
	const bool loaded = pk.loadZkey(zkeyPath);
	clk.end();
	CYBOZU_TEST_ASSERT(loaded);
	if (!loaded) return;
	CYBOZU_TEST_ASSERT(vk.loadZkey(zkeyPath));
	printf("%s : numVars %u numPublic %u domainSize %u nnz A %zu B %zu, points of B %zu, loadZkey %.1f msec\n", zkeyPath, pk.numVars, pk.numPublic, pk.domainSize, pk.A.nnz(), pk.B.nnz(), pk.bIdx.size(), clk.getClock() / 1e6);
	std::vector<Fr> z;
	clk.clear();
	clk.begin();
	const bool loadedW = groth16LoadWitness(z, wtnsPath);
	clk.end();
	CYBOZU_TEST_ASSERT(loadedW);
	if (!loadedW) return;
	printf("%s : %zu wires, load %.1f msec, threads %zu\n", wtnsPath, z.size(), clk.getClock() / 1e6, getNumThreads());
	Groth16Proof proof;
	CYBOZU_TEST_ASSERT(proof.prove(pk, z));
	const std::vector<Fr> X(z.begin() + 1, z.begin() + 1 + pk.numPublic);
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
	if (out) {
		CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_proof.json", proof.getJson()));
		CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_public.json", groth16GetPublicJson(X.data(), X.size())));
	}
	const int C = pk.domainSize <= (1u << 18) ? 7 : 1;
	CYBOZU_BENCH_C("prove", C, proof.prove, pk, z);
	CYBOZU_BENCH_C("verify", 20, vk.verify, proof, X);
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
}

/*
	the files made by snarkjs / rapidsnark :
	MZKP_GROTH16_ZKEY=circuit.zkey MZKP_GROTH16_PROOF=proof.json MZKP_GROTH16_PUBLIC=public.json bin/groth16_test.exe
*/
CYBOZU_TEST_AUTO(file)
{
	const char *zkeyPath = getenv("MZKP_GROTH16_ZKEY");
	const char *proofPath = getenv("MZKP_GROTH16_PROOF");
	const char *publicPath = getenv("MZKP_GROTH16_PUBLIC");
	if (zkeyPath == 0 || proofPath == 0 || publicPath == 0) {
		printf("skip (MZKP_GROTH16_ZKEY, MZKP_GROTH16_PROOF and MZKP_GROTH16_PUBLIC are not set)\n");
		return;
	}
	Groth16VerifyingKey vk;
	cybozu::CpuClock clk;
	clk.begin();
	const bool loaded = vk.loadZkey(zkeyPath);
	clk.end();
	CYBOZU_TEST_ASSERT(loaded);
	if (!loaded) return;
	printf("%s : numPublic %zu, loadZkey %.2f msec\n", zkeyPath, vk.numPublic(), clk.getClock() / 1e6);
	std::string proofStr, publicStr;
	CYBOZU_TEST_ASSERT(readFile(proofStr, proofPath));
	CYBOZU_TEST_ASSERT(readFile(publicStr, publicPath));
	Groth16Proof proof;
	CYBOZU_TEST_ASSERT(proof.setJson(proofStr));
	std::vector<Fr> X;
	CYBOZU_TEST_ASSERT(groth16SetPublicJson(X, publicStr.c_str(), publicStr.size()));
	CYBOZU_TEST_EQUAL(X.size(), vk.numPublic());
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
	if (!X.empty()) {
		X[0] += 1;
		CYBOZU_TEST_ASSERT(!vk.verify(proof, X));
		X[0] -= 1;
	}
#ifdef NDEBUG
	CYBOZU_BENCH_C("verify", 100, vk.verify, proof, X);
#endif
}

#ifdef NDEBUG
CYBOZU_TEST_AUTO(bench)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	Groth16VerifyingKey vk;
	Groth16Proof p;
	std::vector<Fr> X;
	CYBOZU_BENCH_C("loadZkey", 100, vk.loadZkey, g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_BENCH_C("setJson", 100, p.setJson, g_cubicProofJson, strlen(g_cubicProofJson));
	CYBOZU_BENCH_C("isValid", 100, c.proof.isValid);
	CYBOZU_BENCH_C("verify", 100, c.vk.verify, c.proof, c.X);
}
#endif
