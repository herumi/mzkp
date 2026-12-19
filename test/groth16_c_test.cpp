/*
	test of the C API of Groth16 (this file uses only mzkp/groth16.h)
*/
#include <mzkp/groth16.h>
#include <cybozu/test.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
#if defined(MCL_FP_BIT) && MCL_FP_BIT == 384
#include "groth16_test_data_bls.hpp"
#else
#include "groth16_test_data.hpp"
#endif
#include "groth16_test_data_ark.hpp"

// the cubic circuit: y = x^3 + x + c, the public signals are (y, c) = (35, 5)
static const mclSize NUM_WIRES = 6;
static const mclSize NUM_PUBLIC = 2;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_EQUAL(mzkpGroth16Init(MCLBN_COMPILED_TIME_VAR), 1);
}

#if defined(MCL_FP_BIT) && MCL_FP_BIT == 384
// BLS12-381: the serialization and the hash-to-curve of Ethereum
CYBOZU_TEST_AUTO(ethMode)
{
	CYBOZU_TEST_EQUAL(mclBn_getETHserialization(), 1);
	// the generator of G1 and its compressed form (x with the flag 0x80)
	const char *gStr = "1 17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb 08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1";
	const uint8_t expected[] = {
		0x97, 0xf1, 0xd3, 0xa7, 0x31, 0x97, 0xd7, 0x94, 0x26, 0x95, 0x63, 0x8c, 0x4f, 0xa9, 0xac, 0x0f,
		0xc3, 0x68, 0x8c, 0x4f, 0x97, 0x74, 0xb9, 0x05, 0xa1, 0x4e, 0x3a, 0x3f, 0x17, 0x1b, 0xac, 0x58,
		0x6c, 0x55, 0xe8, 0x3f, 0xf9, 0x7a, 0x1a, 0xef, 0xfb, 0x3a, 0xf0, 0x0a, 0xdb, 0x22, 0xc6, 0xbb,
	};
	mclBnG1 g;
	CYBOZU_TEST_EQUAL(mclBnG1_setStr(&g, gStr, strlen(gStr), 16), 0);
	uint8_t buf[sizeof(expected)];
	CYBOZU_TEST_EQUAL(mclBnG1_serialize(buf, sizeof(buf), &g), sizeof(expected));
	CYBOZU_TEST_EQUAL_ARRAY(buf, expected, sizeof(expected));
	mclBnFr x;
	mclBnFr_setInt(&x, 1);
	CYBOZU_TEST_EQUAL(mclBnFr_serialize(buf, sizeof(buf), &x), 32u);
	CYBOZU_TEST_EQUAL(buf[0], 0);
	CYBOZU_TEST_EQUAL(buf[31], 1);
	// hash_to_curve with the DST BLS_SIG_BLS12381G1_XMD:SHA-256_SSWU_RO_POP_ (test/mapto_wb19_test.cpp of mcl)
	const char *hStr = "1 a72df17570d0eb81260042edbea415ad49bdb94a1bc1ce9d1bf147d0d48268170764bb513a3b994d662e1faba137106 122b77eca1ed58795b7cd456576362f4f7bd7a572a29334b4817898a42414d31e9c0267f2dc481a4daf8bcf4a460322";
	mclBnG1 h, P;
	CYBOZU_TEST_EQUAL(mclBnG1_setStr(&h, hStr, strlen(hStr), 16), 0);
	CYBOZU_TEST_EQUAL(mclBnG1_hashAndMapTo(&P, "asdf", 4), 0);
	CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&P, &h));
}
#endif

CYBOZU_TEST_AUTO(keys)
{
	mzkpGroth16Pk *pk = mzkpGroth16LoadPkFromZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(pk != 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumWires(pk), NUM_WIRES);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumPublicSignals(pk), NUM_PUBLIC);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkDomainSize(pk), 8u);
	mzkpGroth16DestroyPk(pk);
	mzkpGroth16DestroyPk(0);
	mzkpGroth16DestroyVk(0);

	mzkpGroth16Vk *vk = mzkpGroth16LoadVkFromZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(vk != 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetVkNumPublicSignals(vk), NUM_PUBLIC);
	mzkpGroth16DestroyVk(vk);

	// broken data, missing files
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadPkFromZkeyBuf(0, 0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadVkFromZkeyBuf(0, 0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadPkFromZkey(0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadVkFromZkey(0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadPkFromZkey("no-such-file.zkey") == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadVkFromZkey("no-such-file.zkey") == 0);
	for (size_t n = 0; n < sizeof(g_cubicZkey); n += 7) {
		CYBOZU_TEST_ASSERT(mzkpGroth16LoadPkFromZkeyBuf(g_cubicZkey, n) == 0);
		CYBOZU_TEST_ASSERT(mzkpGroth16LoadVkFromZkeyBuf(g_cubicZkey, n) == 0);
	}
	// a .wtns file is not a .zkey file
	CYBOZU_TEST_ASSERT(mzkpGroth16LoadPkFromZkeyBuf(g_cubicWtns, sizeof(g_cubicWtns)) == 0);
}

// null handles and pointers are rejected
CYBOZU_TEST_AUTO(null)
{
	mzkpGroth16Proof proof;
	memset(&proof, 0, sizeof(proof));
	mclBnFr X[1];
	mclBnFr_setInt(&X[0], 1);
	char buf[16];
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumWires(0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumPublicSignals(0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkDomainSize(0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetVkNumPublicSignals(0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetVkJson(0, 0, 0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetVkSerializedByteSize(0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVk(buf, sizeof(buf), 0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVkArk(buf, sizeof(buf), 0, 1), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, 0, X, 1), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(0, &proof, X, 1), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProof(buf, sizeof(buf), 0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProofArk(buf, sizeof(buf), 0, 1), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProof(0, buf, sizeof(buf)), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProof(&proof, 0, 0), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProofArk(0, buf, sizeof(buf), 1), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetProofJson(buf, sizeof(buf), 0), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(0, "{}", 2), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&proof, 0, 2), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPublicJson(buf, sizeof(buf), 0, 1), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(0, 1, "[\"1\"]", 5), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(X, 1, 0, 5), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetSolidityCalldata(buf, sizeof(buf), 0, X, 1), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializePublicArk(buf, sizeof(buf), 0, 1), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializePublicArk(0, 1, buf, sizeof(buf)), 0);
}

CYBOZU_TEST_AUTO(wtns)
{
	mclBnFr z[NUM_WIRES + 1];
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES, g_cubicWtns, sizeof(g_cubicWtns)), NUM_WIRES);
	CYBOZU_TEST_ASSERT(mclBnFr_isOne(&z[0]));
	mclBnFr x;
	mclBnFr_setInt(&x, 35);
	CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z[1], &x));
	mclBnFr_setInt(&x, 5);
	CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&z[2], &x));
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES + 1, g_cubicWtns, sizeof(g_cubicWtns)), NUM_WIRES);
	// a small buffer, broken data
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES - 1, g_cubicWtns, sizeof(g_cubicWtns)), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, 0, g_cubicWtns, sizeof(g_cubicWtns)), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(0, NUM_WIRES, g_cubicWtns, sizeof(g_cubicWtns)), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES, 0, 0), 0u);
	for (size_t n = 0; n < sizeof(g_cubicWtns); n++) {
		CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES, g_cubicWtns, n), 0u);
	}
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES, g_cubicZkey, sizeof(g_cubicZkey)), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtns(z, NUM_WIRES, "no-such-file.wtns"), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtns(z, NUM_WIRES, 0), 0u);
}

// the proof and the public signals of snarkjs
CYBOZU_TEST_AUTO(snarkjs)
{
	mzkpGroth16Vk *vk = mzkpGroth16LoadVkFromZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(vk != 0);
	mzkpGroth16Proof proof;
	CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&proof, g_cubicProofJson, strlen(g_cubicProofJson)), 1);
	mclBnFr X[NUM_PUBLIC];
	CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(X, NUM_PUBLIC, g_cubicPublicJson, strlen(g_cubicPublicJson)), 1);
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, X, NUM_PUBLIC), 1);
	// the number of the values of public.json
	{
		mclBnFr Y[NUM_PUBLIC + 1];
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, NUM_PUBLIC - 1, g_cubicPublicJson, strlen(g_cubicPublicJson)), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, NUM_PUBLIC + 1, g_cubicPublicJson, strlen(g_cubicPublicJson)), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, 0, "[]", 2), 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, 1, "[]", 2), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, 1, "[\"7\"]", 5), 1);
		CYBOZU_TEST_EQUAL(mclBnFr_isEqual(&Y[0], &X[0]), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, 1, "[\"7\"", 4), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, 1, "[\"x\"]", 5), 0);
	}
	// wrong public signals, a wrong number of them
	{
		mclBnFr Y[NUM_PUBLIC] = { X[1], X[0] };
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, Y, NUM_PUBLIC), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, X, NUM_PUBLIC - 1), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, X, 0), 0);
	}
	// wrong proofs
	{
		mzkpGroth16Proof p = proof;
		mclBnG1_dbl(&p.A, &p.A);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 0);
		p = proof;
		mclBnG2_dbl(&p.B, &p.B);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 0);
		p = proof;
		p.C = p.A;
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 0);
		p = proof;
		mclBnG1_clear(&p.C);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 0);
	}
	// proof.json: the text is the same as that of snarkjs
	{
		const mclSize len = mzkpGroth16GetProofJson(0, 0, &proof);
		CYBOZU_TEST_ASSERT(len > 0);
		std::vector<char> buf(len + 2, 'x');
		CYBOZU_TEST_EQUAL(mzkpGroth16GetProofJson(buf.data(), len, &proof), 0u); // no room for NUL
		CYBOZU_TEST_EQUAL(buf[0], 'x');
		CYBOZU_TEST_EQUAL(mzkpGroth16GetProofJson(buf.data(), len + 1, &proof), len);
		CYBOZU_TEST_EQUAL(buf[len], '\0');
		CYBOZU_TEST_EQUAL(buf[len + 1], 'x');
		CYBOZU_TEST_EQUAL(strlen(buf.data()), len);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&p, buf.data(), len), 1);
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&p.A, &proof.A));
		CYBOZU_TEST_ASSERT(mclBnG2_isEqual(&p.B, &proof.B));
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&p.C, &proof.C));
		// broken text: p is not changed
		mclBnG1_dbl(&p.A, &p.A);
		const mzkpGroth16Proof saved = p;
		CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&p, buf.data(), len / 2), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&p, "{}", 2), 0);
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&p.A, &saved.A));
	}
	// public.json
	{
		const mclSize len = mzkpGroth16GetPublicJson(0, 0, X, NUM_PUBLIC);
		CYBOZU_TEST_ASSERT(len > 0);
		std::vector<char> buf(len + 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetPublicJson(buf.data(), len, X, NUM_PUBLIC), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetPublicJson(buf.data(), len + 1, X, NUM_PUBLIC), len);
		CYBOZU_TEST_EQUAL(std::string(buf.data()), "[\n \"35\",\n \"5\"\n]");
		mclBnFr Y[NUM_PUBLIC];
		CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(Y, NUM_PUBLIC, buf.data(), len), 1);
		for (mclSize i = 0; i < NUM_PUBLIC; i++) CYBOZU_TEST_ASSERT(mclBnFr_isEqual(&X[i], &Y[i]));
		CYBOZU_TEST_EQUAL(mzkpGroth16GetPublicJson(buf.data(), len + 1, X, 0), 2u);
		CYBOZU_TEST_EQUAL(std::string(buf.data()), "[]");
	}
	// the serialization of the proof
	{
		const mclSize size = mzkpGroth16GetProofSerializedByteSize();
		CYBOZU_TEST_EQUAL(size, sizeof(mclBnFp) * 4);
		std::vector<uint8_t> buf(size + 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProof(buf.data(), size - 1, &proof), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProof(buf.data(), size, &proof), size);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProof(&p, buf.data(), size + 1), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProof(&p, buf.data(), size), 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 1);
		for (mclSize n = 0; n < size; n++) {
			CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProof(&p, buf.data(), n), 0);
		}
		// all zero is not a valid proof (the point at infinity for BN254, no flag of the compressed form for BLS12-381)
		memset(buf.data(), 0, size);
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProof(&p, buf.data(), size), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 1); // p is not changed
	}
	// the serialization of the verifying key
	{
		const mclSize size = mzkpGroth16GetVkSerializedByteSize(vk);
		CYBOZU_TEST_ASSERT(size > 0);
		std::vector<uint8_t> buf(size);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVk(buf.data(), size - 1, vk), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVk(buf.data(), size, vk), size);
		mzkpGroth16Vk *vk2 = mzkpGroth16DeserializeVk(buf.data(), size);
		CYBOZU_TEST_ASSERT(vk2 != 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetVkNumPublicSignals(vk2), NUM_PUBLIC);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk2, &proof, X, NUM_PUBLIC), 1);
		mzkpGroth16DestroyVk(vk2);
		for (mclSize n = 0; n < size; n++) {
			CYBOZU_TEST_ASSERT(mzkpGroth16DeserializeVk(buf.data(), n) == 0);
		}
		buf.push_back(0);
		CYBOZU_TEST_ASSERT(mzkpGroth16DeserializeVk(buf.data(), buf.size()) == 0);
		CYBOZU_TEST_ASSERT(mzkpGroth16DeserializeVk(0, 0) == 0);
	}
	// verification_key.json of snarkjs
	{
		const mclSize jsonLen = strlen(g_cubicVkJson);
		mzkpGroth16Vk *vk2 = mzkpGroth16CreateVkFromJson(g_cubicVkJson, jsonLen);
		CYBOZU_TEST_ASSERT(vk2 != 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetVkNumPublicSignals(vk2), NUM_PUBLIC);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk2, &proof, X, NUM_PUBLIC), 1);
		mzkpGroth16DestroyVk(vk2);
		// the text of the key of .zkey is the same as that of snarkjs (g_cubicVkJson has the last LF)
		const mclSize len = mzkpGroth16GetVkJson(0, 0, vk);
		CYBOZU_TEST_EQUAL(len + 1, jsonLen);
		std::vector<char> buf(len + 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetVkJson(buf.data(), len, vk), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetVkJson(buf.data(), len + 1, vk), len);
		CYBOZU_TEST_EQUAL(std::string(buf.data()) + "\n", g_cubicVkJson);
		CYBOZU_TEST_ASSERT(mzkpGroth16CreateVkFromJson(0, 0) == 0);
		CYBOZU_TEST_ASSERT(mzkpGroth16CreateVkFromJson("{}", 2) == 0);
		for (mclSize n = 0; n < jsonLen - 3; n += 5) {
			CYBOZU_TEST_ASSERT(mzkpGroth16CreateVkFromJson(g_cubicVkJson, n) == 0);
		}
		// proof.json is not a key
		CYBOZU_TEST_ASSERT(mzkpGroth16CreateVkFromJson(g_cubicProofJson, strlen(g_cubicProofJson)) == 0);
	}
	mzkpGroth16DestroyVk(vk);
}

CYBOZU_TEST_AUTO(prove)
{
	mzkpGroth16Pk *pk = mzkpGroth16LoadPkFromZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	mzkpGroth16Vk *vk = mzkpGroth16LoadVkFromZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(pk != 0 && vk != 0);
	mclBnFr z[NUM_WIRES];
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES, g_cubicWtns, sizeof(g_cubicWtns)), NUM_WIRES);
	mzkpGroth16Proof proof, proof2;
	CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, z, NUM_WIRES), 1);
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, z + 1, NUM_PUBLIC), 1);
	// the proof is randomized
	CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof2, pk, z, NUM_WIRES), 1);
	CYBOZU_TEST_ASSERT(!mclBnG1_isEqual(&proof.A, &proof2.A));
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof2, z + 1, NUM_PUBLIC), 1);
	// mzkp/common.h: the number of threads and the kept buffers (available without the IVC)
	{
		const uint32_t tbl[] = { 1, 3, 0 };
		for (size_t i = 0; i < sizeof(tbl) / sizeof(tbl[0]); i++) {
			mzkpSetNumThreads(tbl[i]);
			CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof2, pk, z, NUM_WIRES), 1);
			CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof2, z + 1, NUM_PUBLIC), 1);
		}
		mzkpFreeBuffers();
		CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof2, pk, z, NUM_WIRES), 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof2, z + 1, NUM_PUBLIC), 1);
	}
	// the JSON of the proof of mzkp
	{
		char buf[4096];
		const mclSize len = mzkpGroth16GetProofJson(buf, sizeof(buf), &proof);
		CYBOZU_TEST_ASSERT(len > 0);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&p, buf, len), 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, z + 1, NUM_PUBLIC), 1);
	}
	// a wrong number of the wires, z[0] != 1: the proof is not changed
	{
		const mzkpGroth16Proof saved = proof;
		CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, z, NUM_WIRES - 1), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, z, 0), 0);
		mclBnFr w[NUM_WIRES];
		for (mclSize i = 0; i < NUM_WIRES; i++) w[i] = z[i];
		mclBnFr_setInt(&w[0], 2);
		CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, w, NUM_WIRES), 0);
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&proof.A, &saved.A));
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&proof.C, &saved.C));
	}
	// wires which do not satisfy the R1CS: prove succeeds but the proof is not valid
	{
		mclBnFr w[NUM_WIRES];
		for (mclSize i = 0; i < NUM_WIRES; i++) w[i] = z[i];
		mclBnFr_add(&w[NUM_WIRES - 1], &w[NUM_WIRES - 1], &w[0]);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&p, pk, w, NUM_WIRES), 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, w + 1, NUM_PUBLIC), 0);
	}
	mzkpGroth16DestroyPk(pk);
	mzkpGroth16DestroyVk(vk);
}

// the form of arkworks (the data of misc/ark_groth16)
CYBOZU_TEST_AUTO(ark)
{
	mclBnFr X[NUM_PUBLIC];
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializePublicArk(X, NUM_PUBLIC, g_arkPublic, sizeof(g_arkPublic)), 1);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializePublicArk(X, NUM_PUBLIC + 1, g_arkPublic, sizeof(g_arkPublic)), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializePublicArk(X, NUM_PUBLIC, g_arkPublic, sizeof(g_arkPublic) - 1), 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16DeserializePublicArk(X, NUM_PUBLIC, 0, sizeof(g_arkPublic)), 0);
	uint8_t buf[2048];
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializePublicArk(0, 0, X, NUM_PUBLIC), sizeof(g_arkPublic));
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializePublicArk(buf, sizeof(g_arkPublic) - 1, X, NUM_PUBLIC), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16SerializePublicArk(buf, sizeof(buf), X, NUM_PUBLIC), sizeof(g_arkPublic));
	CYBOZU_TEST_EQUAL_ARRAY(buf, g_arkPublic, sizeof(g_arkPublic));
	const struct {
		int compressed;
		const uint8_t *vk;
		mclSize vkSize;
		const uint8_t *proof;
		mclSize proofSize;
	} tbl[] = {
		{ 1, g_arkVk, sizeof(g_arkVk), g_arkProof, sizeof(g_arkProof) },
		{ 0, g_arkVkUncompressed, sizeof(g_arkVkUncompressed), g_arkProofUncompressed, sizeof(g_arkProofUncompressed) },
	};
	for (size_t i = 0; i < 2; i++) {
		const int compressed = tbl[i].compressed;
		const mclSize vkSize = tbl[i].vkSize;
		const mclSize proofSize = tbl[i].proofSize;
		CYBOZU_TEST_ASSERT(vkSize < sizeof(buf));
		mzkpGroth16Vk *vk = mzkpGroth16DeserializeVkArk(tbl[i].vk, vkSize, compressed);
		CYBOZU_TEST_ASSERT(vk != 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16GetVkNumPublicSignals(vk), NUM_PUBLIC);
		mzkpGroth16Proof proof;
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProofArk(&proof, tbl[i].proof, proofSize, compressed), 1);
		// the proof of arkworks is valid
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, X, NUM_PUBLIC), 1);
		// the same bytes as arkworks
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVkArk(0, 0, vk, compressed), vkSize);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVkArk(buf, vkSize - 1, vk, compressed), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeVkArk(buf, sizeof(buf), vk, compressed), vkSize);
		CYBOZU_TEST_EQUAL_ARRAY(buf, tbl[i].vk, vkSize);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProofArk(0, 0, &proof, compressed), proofSize);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProofArk(buf, proofSize - 1, &proof, compressed), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16SerializeProofArk(buf, sizeof(buf), &proof, compressed), proofSize);
		CYBOZU_TEST_EQUAL_ARRAY(buf, tbl[i].proof, proofSize);
		// errors: the proof is not changed
		const mzkpGroth16Proof saved = proof;
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProofArk(&proof, tbl[i].proof, proofSize - 1, compressed), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProofArk(&proof, tbl[i].proof, proofSize, !compressed), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16DeserializeProofArk(&proof, 0, proofSize, compressed), 0);
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&proof.A, &saved.A) && mclBnG2_isEqual(&proof.B, &saved.B) && mclBnG1_isEqual(&proof.C, &saved.C));
		CYBOZU_TEST_ASSERT(mzkpGroth16DeserializeVkArk(tbl[i].vk, vkSize - 1, compressed) == 0);
		CYBOZU_TEST_ASSERT(mzkpGroth16DeserializeVkArk(tbl[i].vk, vkSize, !compressed) == 0);
		CYBOZU_TEST_ASSERT(mzkpGroth16DeserializeVkArk(0, vkSize, compressed) == 0);
		mzkpGroth16DestroyVk(vk);
	}
}

// the same text as snarkjs zkey export soliditycalldata (BN254 only)
CYBOZU_TEST_AUTO(solidityCalldata)
{
	mzkpGroth16Proof proof;
	CYBOZU_TEST_EQUAL(mzkpGroth16SetProofJson(&proof, g_cubicProofJson, strlen(g_cubicProofJson)), 1);
	mclBnFr X[NUM_PUBLIC];
	CYBOZU_TEST_EQUAL(mzkpGroth16SetPublicJson(X, NUM_PUBLIC, g_cubicPublicJson, strlen(g_cubicPublicJson)), 1);
	char buf[2048];
#if defined(MCL_FP_BIT) && MCL_FP_BIT == 384
	CYBOZU_TEST_EQUAL(mzkpGroth16GetSolidityCalldata(buf, sizeof(buf), &proof, X, NUM_PUBLIC), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetSolidityCalldata(0, 0, &proof, X, NUM_PUBLIC), 0u);
#else
	const mclSize len = strlen(g_cubicSolidityCalldata) - 1; // without the last LF
	CYBOZU_TEST_EQUAL(mzkpGroth16GetSolidityCalldata(0, 0, &proof, X, NUM_PUBLIC), len);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetSolidityCalldata(buf, len, &proof, X, NUM_PUBLIC), 0u);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetSolidityCalldata(buf, len + 1, &proof, X, NUM_PUBLIC), len);
	CYBOZU_TEST_EQUAL(std::string(buf), std::string(g_cubicSolidityCalldata, len));
#endif
}

CYBOZU_TEST_AUTO(setup)
{
	mzkpGroth16Pk *pk = 0;
	mzkpGroth16Vk *vk = 0;
	CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1csBuf(&pk, &vk, g_cubicR1cs, sizeof(g_cubicR1cs)), 1);
	CYBOZU_TEST_ASSERT(pk != 0 && vk != 0);
	if (pk == 0 || vk == 0) return;
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumWires(pk), NUM_WIRES);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumPublicSignals(pk), NUM_PUBLIC);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetVkNumPublicSignals(vk), NUM_PUBLIC);
	mclBnFr z[NUM_WIRES];
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtnsBuf(z, NUM_WIRES, g_cubicWtns, sizeof(g_cubicWtns)), NUM_WIRES);
	mzkpGroth16Proof proof;
	CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, z, NUM_WIRES), 1);
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, z + 1, NUM_PUBLIC), 1);
	// the keys are new: the key of the zkey of snarkjs rejects the proof
	{
		mzkpGroth16Vk *vk0 = mzkpGroth16LoadVkFromZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
		CYBOZU_TEST_ASSERT(vk0 != 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk0, &proof, z + 1, NUM_PUBLIC), 0);
		mzkpGroth16DestroyVk(vk0);
	}
	// save and load
	{
		const char *dir = getenv("TMPDIR");
		const std::string path = std::string(dir ? dir : "/tmp") + "/mzkp_groth16_c_test.zkey";
		CYBOZU_TEST_EQUAL(mzkpGroth16SaveZkey(path.c_str(), pk, vk), 1);
		mzkpGroth16Pk *pk2 = mzkpGroth16LoadPkFromZkey(path.c_str());
		mzkpGroth16Vk *vk2 = mzkpGroth16LoadVkFromZkey(path.c_str());
		CYBOZU_TEST_ASSERT(pk2 != 0 && vk2 != 0);
		if (pk2 && vk2) {
			mzkpGroth16Proof p;
			CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&p, pk2, z, NUM_WIRES), 1);
			CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk2, &p, z + 1, NUM_PUBLIC), 1);
			CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, z + 1, NUM_PUBLIC), 1);
			CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk2, &proof, z + 1, NUM_PUBLIC), 1);
		}
		mzkpGroth16DestroyPk(pk2);
		mzkpGroth16DestroyVk(vk2);
		// the same file by the path
		{
			const std::string r1csPath = std::string(dir ? dir : "/tmp") + "/mzkp_groth16_c_test.r1cs";
			FILE *fp = fopen(r1csPath.c_str(), "wb");
			CYBOZU_TEST_ASSERT(fp != 0);
			if (fp) {
				CYBOZU_TEST_EQUAL(fwrite(g_cubicR1cs, 1, sizeof(g_cubicR1cs), fp), sizeof(g_cubicR1cs));
				fclose(fp);
				mzkpGroth16Pk *pk3 = 0;
				mzkpGroth16Vk *vk3 = 0;
				CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1cs(&pk3, &vk3, r1csPath.c_str()), 1);
				CYBOZU_TEST_ASSERT(pk3 != 0 && vk3 != 0);
				if (pk3 && vk3) {
					mzkpGroth16Proof p;
					CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&p, pk3, z, NUM_WIRES), 1);
					CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk3, &p, z + 1, NUM_PUBLIC), 1);
					CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, z + 1, NUM_PUBLIC), 0);
				}
				mzkpGroth16DestroyPk(pk3);
				mzkpGroth16DestroyVk(vk3);
				remove(r1csPath.c_str());
			}
		}
		CYBOZU_TEST_EQUAL(mzkpGroth16SaveZkey(0, pk, vk), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SaveZkey(path.c_str(), 0, vk), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SaveZkey(path.c_str(), pk, 0), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SaveZkey("/no-such-dir/a.zkey", pk, vk), 0);
		remove(path.c_str());
	}
	mzkpGroth16DestroyPk(pk);
	mzkpGroth16DestroyVk(vk);
	// broken data, missing files: the pointers are not changed
	{
		mzkpGroth16Pk *p = 0;
		mzkpGroth16Vk *v = 0;
		CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1csBuf(&p, &v, 0, 0), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1csBuf(0, &v, g_cubicR1cs, sizeof(g_cubicR1cs)), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1csBuf(&p, 0, g_cubicR1cs, sizeof(g_cubicR1cs)), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1cs(&p, &v, 0), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1cs(&p, &v, "no-such-file.r1cs"), 0);
		for (size_t n = 0; n < sizeof(g_cubicR1cs); n++) {
			CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1csBuf(&p, &v, g_cubicR1cs, n), 0);
		}
		// a .wtns file is not a .r1cs file
		CYBOZU_TEST_EQUAL(mzkpGroth16SetupFromR1csBuf(&p, &v, g_cubicWtns, sizeof(g_cubicWtns)), 0);
		CYBOZU_TEST_ASSERT(p == 0 && v == 0);
	}
}

/*
	files of snarkjs given by the environment variables (the same as groth16_test.cpp):
	MZKP_GROTH16_ZKEY and MZKP_GROTH16_WTNS
*/
CYBOZU_TEST_AUTO(file)
{
	const char *zkey = getenv("MZKP_GROTH16_ZKEY");
	const char *wtns = getenv("MZKP_GROTH16_WTNS");
	if (zkey == 0 || wtns == 0) return;
	mzkpGroth16Pk *pk = mzkpGroth16LoadPkFromZkey(zkey);
	mzkpGroth16Vk *vk = mzkpGroth16LoadVkFromZkey(zkey);
	CYBOZU_TEST_ASSERT(pk != 0 && vk != 0);
	if (pk == 0 || vk == 0) return;
	const mclSize n = mzkpGroth16GetPkNumWires(pk);
	const mclSize numPublic = mzkpGroth16GetVkNumPublicSignals(vk);
	CYBOZU_TEST_EQUAL(mzkpGroth16GetPkNumPublicSignals(pk), numPublic);
	std::vector<mclBnFr> z(n);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtns(z.data(), n, wtns), n);
	mzkpGroth16Proof proof;
	CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, z.data(), n), 1);
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, z.data() + 1, numPublic), 1);
	printf("file: %u wires, %u public signals, domainSize %u\n", (unsigned)n, (unsigned)numPublic, mzkpGroth16GetPkDomainSize(pk));
	mzkpGroth16DestroyPk(pk);
	mzkpGroth16DestroyVk(vk);
}
