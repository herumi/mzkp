#include <mzkp/mzkp.hpp>
#include <mzkp/groth16.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if MZKP_CURVE == 3
#include "groth16_test_data_bls.hpp"
// r of BLS12-381
#define R_STR "52435875175126190479447740508185965837690552500527637822603658699938581184513"
#define R_MINUS1_STR "52435875175126190479447740508185965837690552500527637822603658699938581184512"
#else
#include "groth16_test_data.hpp"
// r of BN254
#define R_STR "21888242871839275222246405745257275088548364400416034343698204186575808495617"
#define R_MINUS1_STR "21888242871839275222246405745257275088548364400416034343698204186575808495616"
#endif
#include "groth16_test_data_ark.hpp"
static const size_t G1_BYTE = mzkp::BASE_BYTE * 2; // a point of G1 of .zkey
static const size_t G2_BYTE = mzkp::BASE_BYTE * 4;

using namespace mzkp;
typedef mcl::Fr Fr;
typedef mcl::Fp Fp;
typedef mcl::Fp2 Fp2;
typedef mcl::G1 G1;
typedef mcl::G2 G2;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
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
	groth16::VerifyingKey vk;
	groth16::Proof proof;
	std::vector<Fr> X;
	bool load()
	{
		if (!vk.loadZkey(g_cubicZkey, sizeof(g_cubicZkey))) return false;
		if (!proof.setJson(g_cubicProofJson)) return false;
		return groth16::setPublicJson(X, g_cubicPublicJson);
	}
};

CYBOZU_TEST_AUTO(verify)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	const groth16::VerifyingKey& vk = c.vk;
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
		groth16::Proof p = c.proof;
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
		CYBOZU_TEST_ASSERT(!vk.verify(groth16::Proof(), c.X));
	}
	// a key whose update() is not called, or whose coefficients are broken
	{
		groth16::VerifyingKey bad;
		bad.alpha1 = vk.alpha1;
		bad.beta2 = vk.beta2;
		bad.gamma2 = vk.gamma2;
		bad.delta2 = vk.delta2;
		bad.IC = vk.IC;
		CYBOZU_TEST_ASSERT(!bad.verify(c.proof, c.X));
		bad.update();
		CYBOZU_TEST_ASSERT(bad.verify(c.proof, c.X));
		bad.gammaCoeff.pop_back();
		CYBOZU_TEST_ASSERT(!bad.verify(c.proof, c.X));
		bad.update();
		bad.deltaCoeff.clear();
		CYBOZU_TEST_ASSERT(!bad.verify(c.proof, c.X));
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
		groth16::Proof p = c.proof;
		p.B = Q;
		CYBOZU_TEST_ASSERT(!p.isValid());
		CYBOZU_TEST_ASSERT(!vk.verify(p, c.X));
	}
	// a key of another circuit / broken keys
	{
		groth16::VerifyingKey vk2 = vk;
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
		groth16::VerifyingKey empty;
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
		CYBOZU_TEST_EQUAL(n, groth16::Proof::getSerializedSize());
		CYBOZU_TEST_EQUAL(n, BASE_BYTE * 4);
		CYBOZU_TEST_EQUAL(c.proof.serialize(buf, n - 1), 0u);
		groth16::Proof p;
		CYBOZU_TEST_ASSERT(p.deserialize(buf, n));
		CYBOZU_TEST_ASSERT(p.A == c.proof.A && p.B == c.proof.B && p.C == c.proof.C);
		CYBOZU_TEST_ASSERT(c.vk.verify(p, c.X));
		for (size_t i = 0; i < n; i++) {
			CYBOZU_TEST_ASSERT(!p.deserialize(buf, i));
		}
		CYBOZU_TEST_ASSERT(!p.deserialize(buf, n + 1));
		// the zero points are rejected
		memset(buf, 0, sizeof(buf));
		CYBOZU_TEST_ASSERT(!p.deserialize(buf, n));
	}
	// JSON
	{
		const std::string s = c.proof.getJson();
		CYBOZU_TEST_EQUAL(s + "\n", g_cubicProofJson); // the same text as snarkjs
		groth16::Proof p;
		CYBOZU_TEST_ASSERT(p.setJson(s));
		CYBOZU_TEST_ASSERT(p.A == c.proof.A && p.B == c.proof.B && p.C == c.proof.C);
		// a truncated text (the part after the value of pi_c is not read)
		const size_t last = s.rfind("\"1\"") + 3;
		for (size_t i = 0; i < last; i++) {
			CYBOZU_TEST_ASSERT(!p.setJson(std::string_view(s).substr(0, i)));
		}
		CYBOZU_TEST_ASSERT(p.setJson(std::string_view(s).substr(0, last)));
		// string_view which is not terminated by 0
		CYBOZU_TEST_ASSERT(p.setJson(std::string_view(s).substr(0, last)));
		CYBOZU_TEST_ASSERT(!p.setJson(std::string_view(s).substr(0, last - 1)));
		CYBOZU_TEST_ASSERT(!p.setJson(std::string_view()));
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
		CYBOZU_TEST_ASSERT(!p.setJson(swapped));
		// a key appears twice (before or after the true one)
		const char *dupKeys[] = { "pi_a", "pi_b", "pi_c" };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(dupKeys); i++) {
			const std::string kv = std::string("\"") + dupKeys[i] + "\": [\"1\"]";
			CYBOZU_TEST_ASSERT(!p.setJson("{" + kv + "," + s.substr(1)));
			CYBOZU_TEST_ASSERT(!p.setJson(s.substr(0, s.rfind('}')) + "," + kv + "}"));
		}
		CYBOZU_TEST_ASSERT(p.setJson("{\"x\": [\"1\"]," + s.substr(1))); // another key is ignored
	}
	// the public signals
	{
		std::vector<Fr> X;
		const char *ok[] = { "[]", " [ ] ", "[\"0\"]", "[\"1\",\"2\",\"3\"]", "[\n \"35\",\n \"5\"\n]\n" };
		const size_t okN[] = { 0, 0, 1, 3, 2 };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(ok); i++) {
			CYBOZU_TEST_ASSERT(groth16::setPublicJson(X, ok[i]));
			CYBOZU_TEST_EQUAL(X.size(), okN[i]);
		}
		CYBOZU_TEST_EQUAL(X[0], 35);
		CYBOZU_TEST_EQUAL(X[1], 5);
		const char *ng[] = {
			"", "\"1\"", "[\"1\"", "[\"1", "[\"abc\"]", "[\"1a\"]", "[\"\"]", "[\"-1\"]", "[\"0x10\"]",
			// not the strict form
			"[35, \"35\", 5, \"5\"]", "[\"035\",\"05\"]", "[\"00\"]", "[\"35\" \"5\"]", "[\"35\",\"5\"] x", "[\"35\",\"5\"]]", "{\"a\": [\"35\",\"5\"]}",
			"[\"35\",\"5\",]", "[,\"35\"]", "[true,null,\"35\",1e9,\"5\"]", "x[\"35\"]", "[[\"35\"]]", "[\"35\",\"5\",\"\"]", "[\"3 5\"]", "[\" 35\"]",
			// r
			"[\"" R_STR "\"]",
		};
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(ng); i++) {
			CYBOZU_TEST_ASSERT(!groth16::setPublicJson(X, ng[i]));
			CYBOZU_TEST_ASSERT(X.empty()); // no partial values
		}
		// r - 1
		const char *max = "[\"" R_MINUS1_STR "\"]";
		CYBOZU_TEST_ASSERT(groth16::setPublicJson(X, max));
		CYBOZU_TEST_EQUAL(X[0], -1);
		// std::string, a literal and string_view
		const std::string s = "[\"35\",\"5\"]";
		CYBOZU_TEST_ASSERT(groth16::setPublicJson(X, s));
		CYBOZU_TEST_EQUAL(X.size(), 2u);
		CYBOZU_TEST_ASSERT(groth16::setPublicJson(X, "[\"7\"]"));
		CYBOZU_TEST_EQUAL(X.size(), 1u);
		CYBOZU_TEST_EQUAL(X[0], 7);
		const std::string_view sv = s;
		CYBOZU_TEST_ASSERT(groth16::setPublicJson(X, sv));
		CYBOZU_TEST_EQUAL(X.size(), 2u);
		CYBOZU_TEST_EQUAL(X[0], 35);
		CYBOZU_TEST_EQUAL(X[1], 5);
		CYBOZU_TEST_ASSERT(!groth16::setPublicJson(X, sv.substr(0, sv.size() - 1))); // without the last ]
		CYBOZU_TEST_ASSERT(!groth16::setPublicJson(X, std::string_view()));
	}
	// the key
	{
		const groth16::VerifyingKey& vk = c.vk;
		std::vector<uint8_t> buf(vk.getSerializedSize());
		CYBOZU_TEST_EQUAL(buf.size(), BASE_BYTE * 7 + 8 + BASE_BYTE * 3);
		CYBOZU_TEST_EQUAL(vk.serialize(buf.data(), buf.size()), buf.size());
		CYBOZU_TEST_EQUAL(vk.serialize(buf.data(), buf.size() - 1), 0u);
		groth16::VerifyingKey vk2;
		CYBOZU_TEST_ASSERT(vk2.deserialize(buf.data(), buf.size()));
		CYBOZU_TEST_ASSERT(vk2.alpha1 == vk.alpha1 && vk2.beta2 == vk.beta2 && vk2.gamma2 == vk.gamma2 && vk2.delta2 == vk.delta2);
		CYBOZU_TEST_ASSERT(vk2.IC == vk.IC);
		CYBOZU_TEST_ASSERT(vk2.alphaBeta == vk.alphaBeta);
		CYBOZU_TEST_ASSERT(vk2.verify(c.proof, c.X));
		for (size_t i = 0; i < buf.size(); i++) {
			groth16::VerifyingKey vk3;
			CYBOZU_TEST_ASSERT(!vk3.deserialize(buf.data(), i));
		}
		buf.push_back(0);
		CYBOZU_TEST_ASSERT(!vk2.deserialize(buf.data(), buf.size()));
		buf.pop_back();
	}
}

static std::string replaceStr(const std::string& s, const std::string& from, const std::string& to)
{
	const size_t pos = s.find(from);
	if (pos == std::string::npos) return s;
	return s.substr(0, pos) + to + s.substr(pos + from.size());
}

static bool sameKey(const groth16::VerifyingKey& a, const groth16::VerifyingKey& b)
{
	return a.alpha1 == b.alpha1 && a.beta2 == b.beta2 && a.gamma2 == b.gamma2 && a.delta2 == b.delta2 && a.IC == b.IC && a.alphaBeta == b.alphaBeta;
}

// verification_key.json of snarkjs
CYBOZU_TEST_AUTO(vkJson)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	const std::string json = g_cubicVkJson;
	groth16::VerifyingKey vk;
	CYBOZU_TEST_ASSERT(vk.setJson(json));
	CYBOZU_TEST_ASSERT(sameKey(vk, c.vk));
	CYBOZU_TEST_ASSERT(vk.verify(c.proof, c.X));
	CYBOZU_TEST_ASSERT(vk.setJson(std::string_view(json)));
	CYBOZU_TEST_ASSERT(sameKey(vk, c.vk));
	// the same text as snarkjs (the file has the last LF)
	CYBOZU_TEST_EQUAL(c.vk.getJson() + "\n", json);
	// without the spaces
	{
		std::string t;
		for (size_t i = 0; i < json.size(); i++) {
			if (json[i] != ' ' && json[i] != '\n') t += json[i];
		}
		groth16::VerifyingKey v;
		CYBOZU_TEST_ASSERT(v.setJson(t));
		CYBOZU_TEST_ASSERT(sameKey(v, c.vk));
	}
	// a broken text does not change the key
	{
		const char *curve = MZKP_CURVE == 3 ? "bls12381" : "bn128";
		const char *other = MZKP_CURVE == 3 ? "bn128" : "bls12381";
		const std::string q = "\"";
		const std::string tbl[] = {
			"",
			"{}",
			g_cubicProofJson,
			g_cubicPublicJson,
			replaceStr(json, q + curve + q, q + other + q),
			replaceStr(json, "\"curve\"", "\"Curve\""),
			replaceStr(json, "\"groth16\"", "\"plonk\""),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 1"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 3"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 4294967295"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 99999999999"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": \"2\""),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 2.0"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 2e1"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 2x"),
			replaceStr(json, "\"nPublic\": 2", "\"nPublic\": 02"),
			replaceStr(json, "\"1\"", "\"01\""),
			replaceStr(json, "\"vk_alpha_1\"", "\"vk_alpha\""),
			replaceStr(json, "\"vk_beta_2\"", "\"vk_beta\""),
			replaceStr(json, "\"vk_gamma_2\"", "\"vk_gamma\""),
			replaceStr(json, "\"vk_delta_2\"", "\"vk_delta\""),
			replaceStr(json, "\"IC\"", "\"ic\""),
			// z of alpha1 is not 1
			replaceStr(json, "  \"1\"\n ],\n \"vk_beta_2\"", "  \"2\"\n ],\n \"vk_beta_2\""),
			// alpha1 is zero
			replaceStr(json, json.substr(json.find("\"vk_alpha_1\""), json.find("\"vk_beta_2\"") - json.find("\"vk_alpha_1\"")), "\"vk_alpha_1\": [\"0\", \"1\", \"0\"],\n "),
			// a value is not less than p
			replaceStr(json, "\"vk_alpha_1\": [\n  \"", "\"vk_alpha_1\": [\n  \"9999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999999"),
		};
		groth16::VerifyingKey v = c.vk;
		for (size_t i = 0; i < sizeof(tbl) / sizeof(tbl[0]); i++) {
			CYBOZU_TEST_ASSERT(tbl[i] != json);
			CYBOZU_TEST_ASSERT(!v.setJson(tbl[i]));
			CYBOZU_TEST_ASSERT(sameKey(v, c.vk));
		}
		// a digit of each point is changed: the point is not on the curve
		const char *keys[] = { "\"vk_alpha_1\"", "\"vk_beta_2\"", "\"vk_gamma_2\"", "\"vk_delta_2\"", "\"IC\"" };
		for (size_t i = 0; i < sizeof(keys) / sizeof(keys[0]); i++) {
			std::string t = json;
			size_t pos = t.find(keys[i]);
			pos = t.find_first_of("0123456789", pos + strlen(keys[i]));
			CYBOZU_TEST_ASSERT(pos != std::string::npos);
			// keep the first digit (the value stays less than p)
			pos += 5;
			t[pos] = t[pos] == '7' ? '8' : '7';
			CYBOZU_TEST_ASSERT(!v.setJson(t));
			CYBOZU_TEST_ASSERT(sameKey(v, c.vk));
		}
		// a key appears twice (before or after the true one)
		const char *dupKeys[] = { "protocol", "curve", "nPublic", "vk_alpha_1", "vk_beta_2", "vk_gamma_2", "vk_delta_2", "IC" };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(dupKeys); i++) {
			const std::string kv = std::string("\"") + dupKeys[i] + "\": [\"1\"]";
			CYBOZU_TEST_ASSERT(!v.setJson("{" + kv + "," + json.substr(1)));
			CYBOZU_TEST_ASSERT(!v.setJson(json.substr(0, json.rfind('}')) + "," + kv + "}"));
			CYBOZU_TEST_ASSERT(sameKey(v, c.vk));
		}
		CYBOZU_TEST_ASSERT(v.setJson("{\"x\": [\"1\"]," + json.substr(1))); // another key is ignored
		CYBOZU_TEST_ASSERT(sameKey(v, c.vk));
		// truncated
		for (size_t n = 0; n + 3 < json.size(); n++) {
			CYBOZU_TEST_ASSERT(!v.setJson(std::string_view(json).substr(0, n)));
		}
		CYBOZU_TEST_ASSERT(sameKey(v, c.vk));
	}
	// the last point of IC is zero
	{
		const size_t pos = json.rfind("  [\n");
		CYBOZU_TEST_ASSERT(pos != std::string::npos);
		const std::string t = json.substr(0, pos) + "  [\n   \"0\",\n   \"1\",\n   \"0\"\n  ]\n ]\n}\n";
		groth16::VerifyingKey v;
		CYBOZU_TEST_ASSERT(v.setJson(t));
		CYBOZU_TEST_EQUAL(v.IC.size(), 3u);
		CYBOZU_TEST_ASSERT(v.IC[2].isZero());
		CYBOZU_TEST_EQUAL(v.getJson() + "\n", t);
		groth16::VerifyingKey w;
		CYBOZU_TEST_ASSERT(w.setJson(v.getJson()));
		CYBOZU_TEST_ASSERT(sameKey(v, w));
	}
	// the key of groth16::setup
	{
		CircomR1CS r1cs;
		CYBOZU_TEST_ASSERT(r1cs.load(g_cubicR1cs, sizeof(g_cubicR1cs)));
		groth16::ProvingKey pk;
		groth16::VerifyingKey v, w;
		CYBOZU_TEST_ASSERT(groth16::setup(pk, v, r1cs.shape));
		CYBOZU_TEST_ASSERT(w.setJson(v.getJson()));
		CYBOZU_TEST_ASSERT(sameKey(v, w));
		CYBOZU_TEST_ASSERT(!sameKey(v, c.vk));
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
		CYBOZU_TEST_EQUAL(h.sec[5].size, 6u * G1_BYTE);
		CYBOZU_TEST_EQUAL(h.sec[6].size, 6u * G1_BYTE);
		CYBOZU_TEST_EQUAL(h.sec[7].size, 6u * G2_BYTE);
		CYBOZU_TEST_EQUAL(h.sec[8].size, 3u * G1_BYTE);
		CYBOZU_TEST_EQUAL(h.sec[9].size, 8u * G1_BYTE);
		// beta1 = beta G, beta2 = beta H, delta1 = delta G, delta2 = delta H
		mcl::GT e1, e2;
		mcl::pairing(e1, h.beta1, h.delta2);
		mcl::pairing(e2, h.delta1, h.beta2);
		CYBOZU_TEST_EQUAL(e1, e2);
		CYBOZU_TEST_ASSERT(h.beta2 == c.vk.beta2 && h.delta2 == c.vk.delta2);
	}
	// a truncated file
	for (size_t i = 0; i < n; i++) {
		groth16::VerifyingKey vk;
		const bool b = vk.loadZkey(g_cubicZkey, i);
		// the sections after IC (the contributions at the end) are not read
		if (b) {
			CYBOZU_TEST_ASSERT(vk.verify(c.proof, c.X));
		}
	}
	{
		groth16::VerifyingKey vk;
		CYBOZU_TEST_ASSERT(!vk.loadZkey(g_cubicZkey, 0));
		CYBOZU_TEST_ASSERT(!vk.loadZkey(g_cubicZkey, 100));
		CYBOZU_TEST_ASSERT(!vk.loadZkey(g_cubicR1cs, sizeof(g_cubicR1cs)));
		CYBOZU_TEST_ASSERT(!vk.loadZkey("no-such-file.zkey"));
		// a byte after the last section
		std::vector<uint8_t> t(g_cubicZkey, g_cubicZkey + sizeof(g_cubicZkey));
		t.push_back(0);
		CYBOZU_TEST_ASSERT(!vk.loadZkey(t.data(), t.size()));
		groth16::ProvingKey pk;
		CYBOZU_TEST_ASSERT(!pk.loadZkey(t.data(), t.size()));
	}
	// a broken byte : the key is rejected or the proof is rejected, or the byte is not used by the verifying key
	{
		std::vector<uint8_t> buf(g_cubicZkey, g_cubicZkey + n);
		local::ZkeyHeader h;
		CYBOZU_TEST_ASSERT(h.parse(buf.data(), n));
		size_t accepted = 0;
		for (size_t i = 0; i < n; i++) {
			buf[i] ^= 1;
			groth16::VerifyingKey vk;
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
					const size_t top = 4 + BASE_BYTE + 4 + FIELD_BYTE;
					const size_t pts = top + 12; // alpha1, beta1, beta2, gamma2, delta1, delta2
					const size_t delta1 = pts + G1_BYTE * 2 + G2_BYTE * 2;
					const bool unused = (top <= off && off < top + 4) || (top + 8 <= off && off < top + 12)
						|| (pts + G1_BYTE <= off && off < pts + G1_BYTE * 2) || (delta1 <= off && off < delta1 + G1_BYTE);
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
	groth16::ProvingKey pk;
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
	CYBOZU_TEST_ASSERT(groth16::loadWitness(z, g_cubicWtns, sizeof(g_cubicWtns)));
	CYBOZU_TEST_EQUAL(z.size(), 6u);
	CYBOZU_TEST_EQUAL(z[0], 1);
	CYBOZU_TEST_EQUAL(z[1], 35); // y
	CYBOZU_TEST_EQUAL(z[2], 5); // c
	CYBOZU_TEST_EQUAL(z[3], 3); // x
	CYBOZU_TEST_EQUAL(groth16::getPublicJson(z.data() + 1, pk.numPublic) + "\n", g_cubicPublicJson);
	CYBOZU_TEST_EQUAL(groth16::getPublicJson(z.data(), 0), "[]");
	for (size_t i = 0; i < sizeof(g_cubicWtns); i++) {
		std::vector<Fr> t;
		CYBOZU_TEST_ASSERT(!groth16::loadWitness(t, g_cubicWtns, i));
	}
	{
		// a byte after the last section
		std::vector<uint8_t> b(g_cubicWtns, g_cubicWtns + sizeof(g_cubicWtns));
		b.push_back(0);
		std::vector<Fr> t;
		CYBOZU_TEST_ASSERT(!groth16::loadWitness(t, b.data(), b.size()));
		// the byte is in the section of the values: the size is not a multiple of that of a value
		// the header (12 bytes), the section 1 (12 + 40 bytes), then the id (u32) and the size (u64) of the section 2 at 64
		CYBOZU_TEST_EQUAL(b[64], 2);
		CYBOZU_TEST_EQUAL(b[68], 6 * 32);
		b[68]++;
		CYBOZU_TEST_ASSERT(!groth16::loadWitness(t, b.data(), b.size()));
	}

	const std::vector<Fr> X(z.begin() + 1, z.begin() + 1 + pk.numPublic);
	groth16::Proof p0, p1, p2;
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
		groth16::Proof q;
		CYBOZU_TEST_ASSERT(q.setJson(p2.getJson()));
		CYBOZU_TEST_ASSERT(c.vk.verify(q, X));
		uint8_t buf[256];
		const size_t n = p2.serialize(buf, sizeof(buf));
		CYBOZU_TEST_ASSERT(n > 0);
		groth16::Proof q2;
		CYBOZU_TEST_ASSERT(q2.deserialize(buf, n));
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
		groth16::ProvingKey empty;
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
			groth16::ProvingKey pk2;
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

template<class G>
static void arkPointTest(const G& P)
{
	for (int compressed = 0; compressed < 2; compressed++) {
		uint8_t buf[BASE_BYTE * 4];
		const size_t n = local::ark::pointSize(&P, compressed != 0);
		local::ark::putPoint(buf, P, compressed != 0);
		G Q;
		CYBOZU_TEST_ASSERT(local::ark::getPoint(Q, buf, compressed != 0));
		CYBOZU_TEST_EQUAL(P, Q);
		if (compressed) {
#if MZKP_CURVE == 3
			// the same as the serialization of mcl (the form of Zcash)
			uint8_t buf2[BASE_BYTE * 2];
			CYBOZU_TEST_EQUAL(P.serialize(buf2, sizeof(buf2)), n);
			CYBOZU_TEST_EQUAL_ARRAY(buf, buf2, n);
#else
			// the other flag is -P
			if (!P.isZero()) {
				buf[n - 1] ^= 0x80;
				CYBOZU_TEST_ASSERT(local::ark::getPoint(Q, buf, true));
				CYBOZU_TEST_EQUAL(-P, Q);
				buf[n - 1] |= 0xc0;
				CYBOZU_TEST_ASSERT(!local::ark::getPoint(Q, buf, true));
			}
#endif
		}
	}
}

/*
	the form of arkworks. the data are made by misc/ark_groth16 (ark-groth16 0.5) for the cubic circuit: X = (35, 5)
	MZKP_GROTH16_ARK_OUT=prefix writes a proof made by mzkp and the key of snarkjs to prefix_vk.bin, prefix_proof.bin, prefix_public.bin
	and prefix_vk_u.bin, prefix_proof_u.bin (uncompressed) for verify of misc/ark_groth16
*/
CYBOZU_TEST_AUTO(ark)
{
	std::vector<Fr> X;
	CYBOZU_TEST_ASSERT(groth16::ark::deserializePublic(X, g_arkPublic, sizeof(g_arkPublic)));
	CYBOZU_TEST_EQUAL(X.size(), 2u);
	CYBOZU_TEST_EQUAL(X[0], 35);
	CYBOZU_TEST_EQUAL(X[1], 5);
	{
		uint8_t buf[sizeof(g_arkPublic) + 1];
		CYBOZU_TEST_EQUAL(sizeof(g_arkPublic), 8 + FIELD_BYTE * 2);
		CYBOZU_TEST_EQUAL(groth16::ark::serializePublic(0, 0, X.data(), X.size()), sizeof(g_arkPublic));
		CYBOZU_TEST_EQUAL(groth16::ark::serializePublic(buf, sizeof(g_arkPublic) - 1, X.data(), X.size()), 0u);
		CYBOZU_TEST_EQUAL(groth16::ark::serializePublic(buf, sizeof(buf), X.data(), X.size()), sizeof(g_arkPublic));
		CYBOZU_TEST_EQUAL_ARRAY(buf, g_arkPublic, sizeof(g_arkPublic));
		std::vector<Fr> Y;
		CYBOZU_TEST_ASSERT(!groth16::ark::deserializePublic(Y, buf, sizeof(g_arkPublic) - 1));
		CYBOZU_TEST_ASSERT(!groth16::ark::deserializePublic(Y, buf, sizeof(g_arkPublic) + 1));
		CYBOZU_TEST_ASSERT(!groth16::ark::deserializePublic(Y, buf, 7));
		// r - 1 is the largest value
		Fr t = -1;
		local::ark::putInt(buf + 8, t);
		CYBOZU_TEST_ASSERT(groth16::ark::deserializePublic(Y, buf, sizeof(g_arkPublic)));
		CYBOZU_TEST_EQUAL(Y[0], t);
		buf[8]++; // r
		CYBOZU_TEST_ASSERT(!groth16::ark::deserializePublic(Y, buf, sizeof(g_arkPublic)));
		// no value
		memset(buf, 0, 8);
		CYBOZU_TEST_ASSERT(groth16::ark::deserializePublic(Y, buf, 8));
		CYBOZU_TEST_ASSERT(Y.empty());
		buf[7] = 0x80; // a large number
		CYBOZU_TEST_ASSERT(!groth16::ark::deserializePublic(Y, buf, sizeof(g_arkPublic)));
	}
	const struct {
		bool compressed;
		const uint8_t *vk;
		size_t vkSize;
		const uint8_t *proof;
		size_t proofSize;
		const uint8_t *zero1;
		size_t zero1Size;
		const uint8_t *zero2;
		size_t zero2Size;
	} tbl[] = {
		{ true, g_arkVk, sizeof(g_arkVk), g_arkProof, sizeof(g_arkProof), g_arkZeroG1, sizeof(g_arkZeroG1), g_arkZeroG2, sizeof(g_arkZeroG2) },
		{ false, g_arkVkUncompressed, sizeof(g_arkVkUncompressed), g_arkProofUncompressed, sizeof(g_arkProofUncompressed),
			g_arkZeroG1Uncompressed, sizeof(g_arkZeroG1Uncompressed), g_arkZeroG2Uncompressed, sizeof(g_arkZeroG2Uncompressed) },
	};
	groth16::VerifyingKey vks[2];
	groth16::Proof proofs[2];
	for (size_t i = 0; i < 2; i++) {
		const bool compressed = tbl[i].compressed;
		groth16::VerifyingKey& vk = vks[i];
		groth16::Proof& proof = proofs[i];
		const size_t vkSize = tbl[i].vkSize;
		const size_t proofSize = tbl[i].proofSize;
		// the proof of arkworks is valid
		CYBOZU_TEST_ASSERT(groth16::ark::deserialize(vk, tbl[i].vk, vkSize, compressed));
		CYBOZU_TEST_EQUAL(vk.numPublic(), 2u);
		CYBOZU_TEST_ASSERT(groth16::ark::deserialize(proof, tbl[i].proof, proofSize, compressed));
		CYBOZU_TEST_ASSERT(vk.verify(proof, X));
		{
			std::vector<Fr> Y = X;
			Y[0] += 1;
			CYBOZU_TEST_ASSERT(!vk.verify(proof, Y));
		}
		// the same bytes as arkworks
		std::vector<uint8_t> buf(vkSize + 1);
		CYBOZU_TEST_EQUAL(groth16::ark::getSerializedSize(vk, compressed), vkSize);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(0, 0, vk, compressed), vkSize);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(buf.data(), vkSize - 1, vk, compressed), 0u);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(buf.data(), buf.size(), vk, compressed), vkSize);
		CYBOZU_TEST_EQUAL_ARRAY(buf.data(), tbl[i].vk, vkSize);
		CYBOZU_TEST_EQUAL(groth16::ark::getSerializedSize(groth16::Proof(), compressed), proofSize);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(buf.data(), proofSize - 1, proof, compressed), 0u);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(buf.data(), buf.size(), proof, compressed), proofSize);
		CYBOZU_TEST_EQUAL_ARRAY(buf.data(), tbl[i].proof, proofSize);
		// bad sizes and the other mode
		groth16::VerifyingKey vk2;
		groth16::Proof proof2;
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(vk2, tbl[i].vk, vkSize - 1, compressed));
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(vk2, tbl[i].vk, vkSize, !compressed));
		CYBOZU_TEST_ASSERT(vk2.IC.empty());
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(proof2, tbl[i].proof, proofSize - 1, compressed));
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(proof2, tbl[i].proof, proofSize, !compressed));
		memcpy(buf.data(), tbl[i].vk, vkSize);
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(vk2, buf.data(), vkSize + 1, compressed));
		memcpy(buf.data(), tbl[i].proof, proofSize);
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(proof2, buf.data(), proofSize + 1, compressed));
		// a broken byte: the proof is rejected or is not valid
		for (size_t j = 0; j < proofSize; j++) {
			buf[j] ^= 1;
			CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(proof2, buf.data(), proofSize, compressed) || !vk.verify(proof2, X));
			buf[j] ^= 1;
		}
		// the zero points of the proof are rejected
		memcpy(buf.data(), tbl[i].zero1, tbl[i].zero1Size);
		CYBOZU_TEST_ASSERT(!groth16::ark::deserialize(proof2, buf.data(), proofSize, compressed));
		// the point at infinity
		G1 P;
		G2 Q;
		uint8_t pb[BASE_BYTE * 4];
		P.clear();
		Q.clear();
		CYBOZU_TEST_EQUAL(local::ark::pointSize(&P, compressed), tbl[i].zero1Size);
		CYBOZU_TEST_EQUAL(local::ark::pointSize(&Q, compressed), tbl[i].zero2Size);
		local::ark::putPoint(pb, P, compressed);
		CYBOZU_TEST_EQUAL_ARRAY(pb, tbl[i].zero1, tbl[i].zero1Size);
		local::ark::putPoint(pb, Q, compressed);
		CYBOZU_TEST_EQUAL_ARRAY(pb, tbl[i].zero2, tbl[i].zero2Size);
		mcl::hashAndMapToG2(Q, "abc", 3);
		CYBOZU_TEST_ASSERT(local::ark::getPoint(Q, tbl[i].zero2, compressed));
		CYBOZU_TEST_ASSERT(Q.isZero());
		// the other bytes of the point at infinity must be zero
		pb[1] = 1;
		CYBOZU_TEST_ASSERT(!local::ark::getPoint(Q, pb, compressed));
	}
	// IC which is not normalized (and a zero point in it)
	for (int compressed = 0; compressed < 2; compressed++) {
		groth16::VerifyingKey vk = vks[0];
		vk.IC.push_back(vk.IC[0]);
		vk.IC.back().clear();
		std::string expected(groth16::ark::getSerializedSize(vk, compressed != 0), 0);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(&expected[0], expected.size(), vk, compressed != 0), expected.size());
		for (size_t i = 0; i < vk.IC.size(); i++) {
			G1 P;
			G1::dbl(P, vk.IC[i]);
			vk.IC[i] += P;
			vk.IC[i] -= P;
		}
		CYBOZU_TEST_ASSERT(!vk.IC[0].isNormalized());
		std::string str(expected.size(), 0);
		CYBOZU_TEST_EQUAL(groth16::ark::serialize(&str[0], str.size(), vk, compressed != 0), str.size());
		CYBOZU_TEST_ASSERT(str == expected);
		groth16::VerifyingKey vk2;
		CYBOZU_TEST_ASSERT(groth16::ark::deserialize(vk2, str.data(), str.size(), compressed != 0));
		CYBOZU_TEST_ASSERT(sameKey(vk, vk2));
	}
	// the two modes are the same key and the same proof
	CYBOZU_TEST_ASSERT(sameKey(vks[0], vks[1]));
	CYBOZU_TEST_ASSERT(proofs[0].A == proofs[1].A && proofs[0].B == proofs[1].B && proofs[0].C == proofs[1].C);
	// points
	{
		G1 P;
		G2 Q;
		P.clear();
		Q.clear();
		arkPointTest(P);
		arkPointTest(Q);
		for (int i = 0; i < 50; i++) {
			mcl::hashAndMapToG1(P, &i, sizeof(i));
			mcl::hashAndMapToG2(Q, &i, sizeof(i));
			arkPointTest(P);
			arkPointTest(Q);
		}
		// x >= p
		uint8_t buf[BASE_BYTE * 4];
		memset(buf, 0xff, sizeof(buf));
#if MZKP_CURVE == 3
		buf[0] = 0x9f;
#else
		buf[BASE_BYTE - 1] = 0x3f;
#endif
		CYBOZU_TEST_ASSERT(!local::ark::getPoint(P, buf, true));
		{
			// uncompressed: x >= p, y >= p
			mcl::hashAndMapToG1(P, "abc", 3);
			local::ark::putPoint(buf, P, false);
			G1 R;
			CYBOZU_TEST_ASSERT(local::ark::getPoint(R, buf, false));
			uint8_t save[BASE_BYTE * 2];
			memcpy(save, buf, sizeof(save));
			for (int i = 0; i < 2; i++) {
				memcpy(buf, save, sizeof(save));
				memset(buf + BASE_BYTE * i, 0xff, BASE_BYTE);
#if MZKP_CURVE == 3
				buf[BASE_BYTE * i] = 0x1f;
#else
				buf[BASE_BYTE * (i + 1) - 1] = 0x3f;
#endif
				CYBOZU_TEST_ASSERT(!local::ark::getPoint(R, buf, false));
			}
			// (x, y + 1) is not on the curve
			memcpy(buf, save, sizeof(save));
#if MZKP_CURVE == 3
			buf[BASE_BYTE * 2 - 1] ^= 1;
#else
			buf[BASE_BYTE] ^= 1;
#endif
			CYBOZU_TEST_ASSERT(!local::ark::getPoint(R, buf, false));
		}
		// a point of the curve of G2 which is not in the group of the order r
		int num = 0;
		for (int i = 0; i < 20; i++) {
			Fp2 x(i, 1), y, t;
			Fp2::sqr(t, x);
			t *= x;
			t += G2::b_;
			if (!Fp2::squareRoot(y, t)) continue;
			bool b;
			Q.set(&b, x, y, false);
			CYBOZU_TEST_ASSERT(Q.isValid() || !Q.isValidOrder());
			if (Q.isValidOrder()) continue;
			num++;
			for (int compressed = 0; compressed < 2; compressed++) {
				local::ark::putPoint(buf, Q, compressed != 0);
				G2 R;
				CYBOZU_TEST_ASSERT(!local::ark::getPoint(R, buf, compressed != 0));
			}
			// x of no point
			Fp2 x2(i, 2);
			Fp2::sqr(t, x2);
			t *= x2;
			t += G2::b_;
			if (Fp2::squareRoot(y, t)) continue;
			Q.x = x2;
			local::ark::putPoint(buf, Q, true);
			G2 R;
			CYBOZU_TEST_ASSERT(!local::ark::getPoint(R, buf, true));
		}
		CYBOZU_TEST_ASSERT(num > 0);
	}
	// a proof of mzkp and the key of snarkjs in the form of arkworks
	{
		Cubic c;
		CYBOZU_TEST_ASSERT(c.load());
		groth16::ProvingKey pk;
		CYBOZU_TEST_ASSERT(pk.loadZkey(g_cubicZkey, sizeof(g_cubicZkey)));
		std::vector<Fr> z;
		CYBOZU_TEST_ASSERT(groth16::loadWitness(z, g_cubicWtns, sizeof(g_cubicWtns)));
		groth16::Proof proof;
		CYBOZU_TEST_ASSERT(proof.prove(pk, z));
		const char *out = getenv("MZKP_GROTH16_ARK_OUT");
		for (int compressed = 1; compressed >= 0; compressed--) {
			std::string vkStr(groth16::ark::getSerializedSize(c.vk, compressed != 0), 0);
			std::string proofStr(groth16::ark::getSerializedSize(groth16::Proof(), compressed != 0), 0);
			CYBOZU_TEST_EQUAL(groth16::ark::serialize(&vkStr[0], vkStr.size(), c.vk, compressed != 0), vkStr.size());
			CYBOZU_TEST_EQUAL(groth16::ark::serialize(&proofStr[0], proofStr.size(), proof, compressed != 0), proofStr.size());
			groth16::VerifyingKey vk;
			groth16::Proof p;
			CYBOZU_TEST_ASSERT(groth16::ark::deserialize(vk, vkStr.data(), vkStr.size(), compressed != 0));
			CYBOZU_TEST_ASSERT(sameKey(vk, c.vk));
			CYBOZU_TEST_ASSERT(groth16::ark::deserialize(p, proofStr.data(), proofStr.size(), compressed != 0));
			CYBOZU_TEST_ASSERT(vk.verify(p, c.X));
			if (out) {
				const std::string suf = compressed ? ".bin" : "_u.bin";
				CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_vk" + suf, vkStr));
				CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_proof" + suf, proofStr));
			}
		}
		if (out) {
			std::string s(groth16::ark::serializePublic(0, 0, c.X.data(), c.X.size()), 0);
			CYBOZU_TEST_EQUAL(groth16::ark::serializePublic(&s[0], s.size(), c.X.data(), c.X.size()), s.size());
			CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_public.bin", s));
		}
	}
}

#if MZKP_CURVE == 1
// the same text as snarkjs zkey export soliditycalldata
CYBOZU_TEST_AUTO(solidityCalldata)
{
	Cubic c;
	CYBOZU_TEST_ASSERT(c.load());
	CYBOZU_TEST_EQUAL(c.proof.getSolidityCalldata(c.X) + "\n", g_cubicSolidityCalldata);
	CYBOZU_TEST_EQUAL(c.proof.getSolidityCalldata(c.X.data(), c.X.size()) + "\n", g_cubicSolidityCalldata);
	// no public signal
	const std::string s = c.proof.getSolidityCalldata(0, 0);
	const std::string all = g_cubicSolidityCalldata;
	const size_t pos = all.rfind('[');
	CYBOZU_TEST_EQUAL(s, all.substr(0, pos) + "[]");
	// r - 1
	const Fr t = -1;
	const std::string s1 = c.proof.getSolidityCalldata(&t, 1);
	CYBOZU_TEST_EQUAL(s1, all.substr(0, pos) + "[\"0x30644e72e131a029b85045b68181585d2833e84879b9709143e1f593f0000000\"]");
}
#endif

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
	groth16::ProvingKey pk;
	groth16::VerifyingKey vk;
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
	const bool loadedW = groth16::loadWitness(z, wtnsPath);
	clk.end();
	CYBOZU_TEST_ASSERT(loadedW);
	if (!loadedW) return;
	printf("%s : %zu wires, load %.1f msec, threads %zu\n", wtnsPath, z.size(), clk.getClock() / 1e6, getNumThreads());
	groth16::Proof proof;
	CYBOZU_TEST_ASSERT(proof.prove(pk, z));
	const std::vector<Fr> X(z.begin() + 1, z.begin() + 1 + pk.numPublic);
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
	if (out) {
		CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_proof.json", proof.getJson()));
		CYBOZU_TEST_ASSERT(writeFile(std::string(out) + "_public.json", groth16::getPublicJson(X.data(), X.size())));
	}
	const int C = pk.domainSize <= (1u << 18) ? 7 : 1;
	CYBOZU_BENCH_C("prove", C, proof.prove, pk, z);
	CYBOZU_BENCH_C("verify", 20, vk.verify, proof, X);
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
}

// the same key : the points and the matrices
static bool isSameKey(const groth16::ProvingKey& a, const groth16::ProvingKey& b)
{
	return a.numVars == b.numVars && a.numPublic == b.numPublic && a.domainSize == b.domainSize
		&& a.alpha1 == b.alpha1 && a.beta1 == b.beta1 && a.delta1 == b.delta1 && a.beta2 == b.beta2 && a.delta2 == b.delta2
		&& a.A == b.A && a.B == b.B && a.pA == b.pA && a.bIdx == b.bIdx && a.pB1 == b.pB1 && a.pB2 == b.pB2 && a.pC == b.pC && a.pH == b.pH;
}

static std::string getTmpPath(const char *name)
{
	const char *dir = getenv("TMPDIR");
	return std::string(dir ? dir : "/tmp") + "/" + name;
}

// setup, save, load, prove and verify. z : the wires
static void setupTest(const R1CSShape<Fr>& shape, const std::vector<Fr>& z, bool reduceB, const char *tmpName)
{
	groth16::ProvingKey pk;
	groth16::VerifyingKey vk;
	CYBOZU_TEST_ASSERT(groth16::setup(pk, vk, shape, reduceB));
	CYBOZU_TEST_EQUAL(pk.numVars, z.size());
	CYBOZU_TEST_EQUAL(pk.numPublic, shape.numIO);
	CYBOZU_TEST_ASSERT(pk.domainSize >= shape.numCons + shape.numIO + 1 && pk.domainSize < 2 * (shape.numCons + shape.numIO + 1));
	CYBOZU_TEST_ASSERT(pk.A.isValid() && pk.B.isValid());
	CYBOZU_TEST_EQUAL(pk.A.nnz() + pk.B.nnz(), shape.A.nnz() + shape.B.nnz() + shape.numIO + 1);
	const std::vector<Fr> X(z.begin() + 1, z.begin() + 1 + pk.numPublic);
	groth16::Proof proof;
	CYBOZU_TEST_ASSERT(proof.prove(pk, z));
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
	{
		groth16::Proof p2;
		CYBOZU_TEST_ASSERT(p2.proveWithRandom(pk, z.data(), z.size(), 0, 0));
		CYBOZU_TEST_ASSERT(vk.verify(p2, X));
		// a wrong witness
		std::vector<Fr> z2 = z;
		z2.back() += 1;
		CYBOZU_TEST_ASSERT(p2.prove(pk, z2));
		CYBOZU_TEST_ASSERT(!vk.verify(p2, X));
		// a wrong public value
		if (!X.empty()) {
			std::vector<Fr> X2 = X;
			X2[0] += 1;
			CYBOZU_TEST_ASSERT(!vk.verify(proof, X2));
		}
	}
	// the .zkey file
	const std::string path = getTmpPath(tmpName);
	CYBOZU_TEST_ASSERT(groth16::saveZkey(path, pk, vk));
	groth16::ProvingKey pk2;
	groth16::VerifyingKey vk2;
	CYBOZU_TEST_ASSERT(pk2.loadZkey(path));
	CYBOZU_TEST_ASSERT(vk2.loadZkey(path));
	remove(path.c_str());
	CYBOZU_TEST_ASSERT(isSameKey(pk, pk2));
	CYBOZU_TEST_ASSERT(vk.alpha1 == vk2.alpha1 && vk.beta2 == vk2.beta2 && vk.gamma2 == vk2.gamma2 && vk.delta2 == vk2.delta2 && vk.IC == vk2.IC);
	groth16::Proof proof2;
	CYBOZU_TEST_ASSERT(proof2.prove(pk2, z));
	CYBOZU_TEST_ASSERT(vk.verify(proof2, X));
	CYBOZU_TEST_ASSERT(vk2.verify(proof, X));
}

CYBOZU_TEST_AUTO(setup)
{
	CircomR1CS r1cs;
	CYBOZU_TEST_ASSERT(r1cs.load(g_cubicR1cs, sizeof(g_cubicR1cs)));
	const R1CSShape<Fr>& shape = r1cs.shape;
	std::vector<Fr> z;
	CYBOZU_TEST_ASSERT(groth16::loadWitness(z, g_cubicWtns, sizeof(g_cubicWtns)));
	{
		// the order of the wires
		std::vector<Fr> W, X, z2;
		CYBOZU_TEST_ASSERT(r1cs.loadWitness(W, X, g_cubicWtns, sizeof(g_cubicWtns)));
		groth16::makeWires(z2, shape, W.data(), X.data());
		CYBOZU_TEST_ASSERT(z == z2);
	}
	setupTest(shape, z, false, "mzkp_groth16_test0.zkey");
	setupTest(shape, z, true, "mzkp_groth16_test1.zkey");
	groth16::Toxic tx;
	CYBOZU_TEST_ASSERT(tx.setByCSPRNG());
	groth16::ProvingKey pk;
	groth16::VerifyingKey vk;
	CYBOZU_TEST_ASSERT(groth16::setup(pk, vk, shape, tx, false));
	// the same form as the key of snarkjs
	{
		groth16::ProvingKey sj;
		CYBOZU_TEST_ASSERT(sj.loadZkey(g_cubicZkey, sizeof(g_cubicZkey)));
		CYBOZU_TEST_EQUAL(pk.numVars, sj.numVars);
		CYBOZU_TEST_EQUAL(pk.numPublic, sj.numPublic);
		CYBOZU_TEST_EQUAL(pk.domainSize, sj.domainSize);
		CYBOZU_TEST_ASSERT(pk.A == sj.A);
		CYBOZU_TEST_ASSERT(pk.B == sj.B);
		CYBOZU_TEST_ASSERT(pk.bIdx == sj.bIdx);
		CYBOZU_TEST_EQUAL(pk.pC.size(), sj.pC.size());
		CYBOZU_TEST_ASSERT(pk.inc == sj.inc);
		for (size_t i = 0; i < pk.pA.size(); i++) {
			CYBOZU_TEST_EQUAL(pk.pA[i].isZero(), sj.pA[i].isZero());
		}
	}
	// the points by the definition : L_j(tau) = prod_{k != j} (tau - w^k) / (w^j - w^k)
	{
		const size_t N = pk.domainSize;
		const size_t n = pk.numVars;
		const Fr w = pk.ntt.getW();
		std::vector<Fr> L(N), Lc(N);
		for (size_t j = 0; j < N; j++) {
			Fr wj, cj;
			Fr::pow(wj, w, j);
			cj = wj * pk.inc;
			Fr num = 1, den = 1, numC = 1, denC = 1;
			for (size_t k = 0; k < N; k++) {
				if (k == j) continue;
				Fr wk;
				Fr::pow(wk, w, k);
				num *= tx.tau - wk;
				den *= wj - wk;
				numC *= tx.tau - wk * pk.inc;
				denC *= cj - wk * pk.inc;
			}
			L[j] = num / den;
			Lc[j] = numC / denC;
		}
		std::vector<Fr> At(n), Bt(n), Ct(n);
		for (size_t i = 0; i < n; i++) {
			At[i].clear();
			Bt[i].clear();
			Ct[i].clear();
		}
		for (size_t j = 0; j < N; j++) {
			for (uint32_t k = pk.A.rowPtr[j]; k < pk.A.rowPtr[j + 1]; k++) At[pk.A.colIdx[k]] += pk.A.val[k] * L[j];
			for (uint32_t k = pk.B.rowPtr[j]; k < pk.B.rowPtr[j + 1]; k++) Bt[pk.B.colIdx[k]] += pk.B.val[k] * L[j];
		}
		const uint32_t numPrv = shape.numVars;
		for (size_t j = 0; j < shape.numCons; j++) {
			for (uint32_t k = shape.C.rowPtr[j]; k < shape.C.rowPtr[j + 1]; k++) {
				const uint32_t col = shape.C.colIdx[k];
				const size_t wire = col < numPrv ? col + shape.numIO + 1 : col - numPrv;
				Ct[wire] += shape.C.val[k] * L[j];
			}
		}
		const G1 P = pk.alpha1 * (1 / tx.alpha);
		const G2 Q = pk.beta2 * (1 / tx.beta);
		CYBOZU_TEST_ASSERT(!P.isZero() && !Q.isZero());
		CYBOZU_TEST_EQUAL(pk.beta1, P * tx.beta);
		CYBOZU_TEST_EQUAL(pk.delta1, P * tx.delta);
		CYBOZU_TEST_EQUAL(pk.delta2, Q * tx.delta);
		CYBOZU_TEST_EQUAL(vk.gamma2, Q * tx.gamma);
		size_t pos = 0;
		for (size_t i = 0; i < n; i++) {
			CYBOZU_TEST_EQUAL(pk.pA[i], P * At[i]);
			if (!Bt[i].isZero()) {
				CYBOZU_TEST_ASSERT(pos < pk.bIdx.size());
				CYBOZU_TEST_EQUAL(pk.bIdx[pos], i);
				CYBOZU_TEST_EQUAL(pk.pB1[pos], P * Bt[i]);
				CYBOZU_TEST_EQUAL(pk.pB2[pos], Q * Bt[i]);
				pos++;
			}
			const Fr K = tx.beta * At[i] + tx.alpha * Bt[i] + Ct[i];
			if (i <= pk.numPublic) {
				CYBOZU_TEST_EQUAL(vk.IC[i], P * (K / tx.gamma));
			} else {
				CYBOZU_TEST_EQUAL(pk.pC[i - pk.numPublic - 1], P * (K / tx.delta));
			}
		}
		CYBOZU_TEST_EQUAL(pos, pk.bIdx.size());
		Fr Z;
		Fr::pow(Z, tx.tau, N);
		Z -= 1;
		for (size_t i = 0; i < N; i++) {
			CYBOZU_TEST_EQUAL(pk.pH[i], P * (Lc[i] * Z / (tx.delta * -2)));
		}
	}
	// the values which are not usable
	{
		groth16::ProvingKey pk2;
		groth16::VerifyingKey vk2;
		groth16::Toxic t = tx;
		t.delta = 0;
		CYBOZU_TEST_ASSERT(!groth16::setup(pk2, vk2, shape, t));
		t = tx;
		t.tau = pk.ntt.getW(); // in the domain
		CYBOZU_TEST_ASSERT(!groth16::setup(pk2, vk2, shape, t));
		t.tau = pk.inc; // in the coset
		CYBOZU_TEST_ASSERT(!groth16::setup(pk2, vk2, shape, t));
		CYBOZU_TEST_EQUAL(pk2.numVars, 0u);
		R1CSShape<Fr> empty;
		CYBOZU_TEST_ASSERT(!groth16::setup(pk2, vk2, empty, tx));
		CYBOZU_TEST_ASSERT(!groth16::saveZkey(getTmpPath("mzkp_groth16_test2.zkey"), pk2, vk2));
	}
}

/*
	a random R1CS : the wire of the constraint j is (A_j z)(B_j z) where A_j and B_j are random sums of the wires before it
	the first numIO constraints make the public values
*/
static void makeRandomR1CS(R1CSShape<Fr>& shape, std::vector<Fr>& z, uint32_t numCons, uint32_t numIO, uint32_t numIn)
{
	std::vector<uint32_t> row[3], col[3];
	std::vector<Fr> val[3];
	const uint32_t numPrv = numIn + numCons - numIO;
	// the columns of the shape are (W, 1, X). the wires are (1, X, W)
	auto colOf = [&](uint32_t wire) { return wire <= numIO ? numPrv + wire : wire - numIO - 1; };
	z.resize(1 + numIO + numPrv);
	z[0] = 1;
	for (uint32_t i = 0; i < numIn; i++) z[1 + numIO + i].setByCSPRNG();
	uint32_t seed = 12345;
	auto rnd = [&]() {
		seed = seed * 1103515245 + 12345;
		return (seed >> 8) & 0xffffff;
	};
	// the wires which have a value : the constant, the inputs and the outputs of the constraints before
	std::vector<uint32_t> known;
	known.push_back(0);
	for (uint32_t i = 0; i < numIn; i++) known.push_back(1 + numIO + i);
	for (uint32_t j = 0; j < numCons; j++) {
		Fr v[2];
		for (int m = 0; m < 2; m++) {
			v[m].clear();
			const uint32_t n = 1 + rnd() % 4;
			for (uint32_t k = 0; k < n; k++) {
				// the recent wires and the others
				const size_t idx = (rnd() & 1) ? known.size() - 1 - rnd() % (std::min<size_t>)(known.size(), 8) : rnd() % known.size();
				const uint32_t wire = known[idx];
				const uint32_t r = rnd() % 4;
				Fr c;
				if (r == 0) {
					c = 1;
				} else if (r == 1) {
					c = -1;
				} else {
					c.setByCSPRNG();
				}
				row[m].push_back(j);
				col[m].push_back(colOf(wire));
				val[m].push_back(c);
				v[m] += c * z[wire];
			}
		}
		const uint32_t out = j < numIO ? 1 + j : 1 + numIO + numIn + (j - numIO);
		z[out] = v[0] * v[1];
		row[2].push_back(j);
		col[2].push_back(colOf(out));
		val[2].push_back(1);
		known.push_back(out);
	}
	CYBOZU_TEST_ASSERT(shape.set(numCons, numPrv, numIO,
		row[0].data(), col[0].data(), val[0].data(), val[0].size(),
		row[1].data(), col[1].data(), val[1].data(), val[1].size(),
		row[2].data(), col[2].data(), val[2].data(), val[2].size()));
}

CYBOZU_TEST_AUTO(setupRandom)
{
	const struct {
		uint32_t numCons, numIO, numIn;
	} tbl[] = {
		{ 1, 0, 1 },
		{ 3, 1, 1 },
		{ 4, 3, 2 }, // 4 + 3 + 1 = 8 rows
		{ 5, 3, 2 }, // 9 rows
		{ 100, 5, 7 },
#ifdef NDEBUG
		{ 5000, 17, 300 },
#endif
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		R1CSShape<Fr> shape;
		std::vector<Fr> z;
		makeRandomR1CS(shape, z, tbl[i].numCons, tbl[i].numIO, tbl[i].numIn);
		std::vector<uint8_t> swp;
		const size_t nb = local::groth16ChooseB(swp, shape);
		size_t numSwp = 0;
		for (size_t j = 0; j < swp.size(); j++) numSwp += swp[j];
		setupTest(shape, z, false, "mzkp_groth16_test3.zkey");
		setupTest(shape, z, true, "mzkp_groth16_test4.zkey");
		groth16::ProvingKey pk0, pk1;
		groth16::VerifyingKey vk;
		CYBOZU_TEST_ASSERT(groth16::setup(pk0, vk, shape, false));
		CYBOZU_TEST_ASSERT(groth16::setup(pk1, vk, shape, true));
		printf("numCons %u numIO %u : wires of B %zu -> %zu (%zu constraints exchanged)\n", tbl[i].numCons, tbl[i].numIO, pk0.bIdx.size(), pk1.bIdx.size(), numSwp);
		CYBOZU_TEST_ASSERT(pk1.bIdx.size() <= pk0.bIdx.size());
		// bIdx may have the constant
		CYBOZU_TEST_ASSERT(pk1.bIdx.size() == nb || pk1.bIdx.size() == nb + 1);
	}
}

/*
	setup of the R1CS of Circom, prove the witness of snarkjs and verify the proof :
	MZKP_GROTH16_R1CS=circuit.r1cs MZKP_GROTH16_WTNS=witness.wtns bin/groth16_test.exe
	MZKP_GROTH16_OUT_ZKEY=out.zkey writes the key (for snarkjs / rapidsnark), MZKP_GROTH16_REDUCE_B=0 keeps A and B
*/
CYBOZU_TEST_AUTO(setupFile)
{
	const char *r1csPath = getenv("MZKP_GROTH16_R1CS");
	const char *wtnsPath = getenv("MZKP_GROTH16_WTNS");
	const char *outZkey = getenv("MZKP_GROTH16_OUT_ZKEY");
	const char *reduceStr = getenv("MZKP_GROTH16_REDUCE_B");
	const bool reduceB = reduceStr == 0 || atoi(reduceStr) != 0;
	if (r1csPath == 0 || wtnsPath == 0) {
		printf("skip (MZKP_GROTH16_R1CS and MZKP_GROTH16_WTNS are not set)\n");
		return;
	}
	CircomR1CS r1cs;
	CYBOZU_TEST_ASSERT(r1cs.load(r1csPath));
	std::vector<Fr> z;
	CYBOZU_TEST_ASSERT(groth16::loadWitness(z, wtnsPath));
	const R1CSShape<Fr>& shape = r1cs.shape;
	if (z.size() != shape.numCols()) {
		CYBOZU_TEST_ASSERT(false);
		return;
	}
	groth16::ProvingKey pk;
	groth16::VerifyingKey vk;
	cybozu::CpuClock clk;
	clk.begin();
	const bool b = groth16::setup(pk, vk, shape, reduceB);
	clk.end();
	CYBOZU_TEST_ASSERT(b);
	if (!b) return;
	printf("%s : numCons %u numVars %u numPublic %u domainSize %u reduceB %d, points of B %zu, setup %.1f msec, threads %zu\n", r1csPath, shape.numCons, pk.numVars, pk.numPublic, pk.domainSize, reduceB, pk.bIdx.size(), clk.getClock() / 1e6, getNumThreads());
	if (outZkey) {
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(groth16::saveZkey(outZkey, pk, vk));
		clk.end();
		printf("%s : save %.1f msec\n", outZkey, clk.getClock() / 1e6);
	}
	groth16::Proof proof;
	CYBOZU_TEST_ASSERT(proof.prove(pk, z));
	const std::vector<Fr> X(z.begin() + 1, z.begin() + 1 + pk.numPublic);
	CYBOZU_TEST_ASSERT(vk.verify(proof, X));
	const int C = pk.domainSize <= (1u << 18) ? 7 : 1;
	CYBOZU_BENCH_C("prove", C, proof.prove, pk, z);
	CYBOZU_BENCH_C("verify", 20, vk.verify, proof, X);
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
	groth16::VerifyingKey vk;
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
	groth16::Proof proof;
	CYBOZU_TEST_ASSERT(proof.setJson(proofStr));
	std::vector<Fr> X;
	CYBOZU_TEST_ASSERT(groth16::setPublicJson(X, publicStr));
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
	groth16::VerifyingKey vk;
	groth16::Proof p;
	std::vector<Fr> X;
	CYBOZU_BENCH_C("loadZkey", 100, vk.loadZkey, g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_BENCH_C("setJson", 100, p.setJson, g_cubicProofJson);
	CYBOZU_BENCH_C("isValid", 100, c.proof.isValid);
	CYBOZU_BENCH_C("verify", 100, c.vk.verify, c.proof, c.X);
}
#endif
