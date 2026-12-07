/*
	test of the C API of Groth16 (this file uses only mzkp/groth16.h)
*/
#include <mzkp/groth16.h>
#include <cybozu/test.hpp>
#include <stdio.h>
#include <string.h>
#include <string>
#include <vector>
#if defined(MCL_FP_BIT) && MCL_FP_BIT == 384
#include "groth16_test_data_bls.hpp"
#else
#include "groth16_test_data.hpp"
#endif

// the cubic circuit: y = x^3 + x + c, the public signals are (y, c) = (35, 5)
static const mclSize NUM_WIRES = 6;
static const mclSize NUM_PUBLIC = 2;

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_EQUAL(mzkpGroth16Init(MCLBN_COMPILED_TIME_VAR), 1);
}

CYBOZU_TEST_AUTO(keys)
{
	mzkpGroth16ProvingKey *pk = mzkpGroth16ProvingKeyLoadZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(pk != 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16ProvingKeyGetNumWires(pk), NUM_WIRES);
	CYBOZU_TEST_EQUAL(mzkpGroth16ProvingKeyGetNumPublic(pk), NUM_PUBLIC);
	CYBOZU_TEST_EQUAL(mzkpGroth16ProvingKeyGetDomainSize(pk), 8u);
	mzkpGroth16ProvingKeyDestroy(pk);
	mzkpGroth16ProvingKeyDestroy(0);
	mzkpGroth16VerifyingKeyDestroy(0);

	mzkpGroth16VerifyingKey *vk = mzkpGroth16VerifyingKeyLoadZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(vk != 0);
	CYBOZU_TEST_EQUAL(mzkpGroth16VerifyingKeyGetNumPublic(vk), NUM_PUBLIC);
	mzkpGroth16VerifyingKeyDestroy(vk);

	// broken data, missing files
	CYBOZU_TEST_ASSERT(mzkpGroth16ProvingKeyLoadZkeyBuf(0, 0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16VerifyingKeyLoadZkeyBuf(0, 0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16ProvingKeyLoadZkey(0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16VerifyingKeyLoadZkey(0) == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16ProvingKeyLoadZkey("no-such-file.zkey") == 0);
	CYBOZU_TEST_ASSERT(mzkpGroth16VerifyingKeyLoadZkey("no-such-file.zkey") == 0);
	for (size_t n = 0; n < sizeof(g_cubicZkey); n += 7) {
		CYBOZU_TEST_ASSERT(mzkpGroth16ProvingKeyLoadZkeyBuf(g_cubicZkey, n) == 0);
		CYBOZU_TEST_ASSERT(mzkpGroth16VerifyingKeyLoadZkeyBuf(g_cubicZkey, n) == 0);
	}
	// a .wtns file is not a .zkey file
	CYBOZU_TEST_ASSERT(mzkpGroth16ProvingKeyLoadZkeyBuf(g_cubicWtns, sizeof(g_cubicWtns)) == 0);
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
	mzkpGroth16VerifyingKey *vk = mzkpGroth16VerifyingKeyLoadZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	CYBOZU_TEST_ASSERT(vk != 0);
	mzkpGroth16Proof proof;
	CYBOZU_TEST_EQUAL(mzkpGroth16ProofSetJson(&proof, g_cubicProofJson, strlen(g_cubicProofJson)), 1);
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
		const mclSize len = mzkpGroth16ProofGetJson(0, 0, &proof);
		CYBOZU_TEST_ASSERT(len > 0);
		std::vector<char> buf(len + 2, 'x');
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofGetJson(buf.data(), len, &proof), 0u); // no room for NUL
		CYBOZU_TEST_EQUAL(buf[0], 'x');
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofGetJson(buf.data(), len + 1, &proof), len);
		CYBOZU_TEST_EQUAL(buf[len], '\0');
		CYBOZU_TEST_EQUAL(buf[len + 1], 'x');
		CYBOZU_TEST_EQUAL(strlen(buf.data()), len);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofSetJson(&p, buf.data(), len), 1);
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&p.A, &proof.A));
		CYBOZU_TEST_ASSERT(mclBnG2_isEqual(&p.B, &proof.B));
		CYBOZU_TEST_ASSERT(mclBnG1_isEqual(&p.C, &proof.C));
		// broken text: p is not changed
		mclBnG1_dbl(&p.A, &p.A);
		const mzkpGroth16Proof saved = p;
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofSetJson(&p, buf.data(), len / 2), 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofSetJson(&p, "{}", 2), 0);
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
		const mclSize size = mzkpGroth16ProofGetSerializedByteSize();
		CYBOZU_TEST_EQUAL(size, sizeof(mclBnFp) * 4);
		std::vector<uint8_t> buf(size + 1);
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofSerialize(buf.data(), size - 1, &proof), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofSerialize(buf.data(), size, &proof), size);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofDeserialize(&p, buf.data(), size + 1), size);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 1);
		for (mclSize n = 0; n < size; n++) {
			CYBOZU_TEST_EQUAL(mzkpGroth16ProofDeserialize(&p, buf.data(), n), 0u);
		}
		// all zero is the point at infinity
		memset(buf.data(), 0, size);
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofDeserialize(&p, buf.data(), size), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &p, X, NUM_PUBLIC), 1); // p is not changed
	}
	// the serialization of the verifying key
	{
		const mclSize size = mzkpGroth16VerifyingKeyGetSerializedByteSize(vk);
		CYBOZU_TEST_ASSERT(size > 0);
		std::vector<uint8_t> buf(size);
		CYBOZU_TEST_EQUAL(mzkpGroth16VerifyingKeySerialize(buf.data(), size - 1, vk), 0u);
		CYBOZU_TEST_EQUAL(mzkpGroth16VerifyingKeySerialize(buf.data(), size, vk), size);
		mzkpGroth16VerifyingKey *vk2 = mzkpGroth16VerifyingKeyDeserialize(buf.data(), size);
		CYBOZU_TEST_ASSERT(vk2 != 0);
		CYBOZU_TEST_EQUAL(mzkpGroth16VerifyingKeyGetNumPublic(vk2), NUM_PUBLIC);
		CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk2, &proof, X, NUM_PUBLIC), 1);
		mzkpGroth16VerifyingKeyDestroy(vk2);
		for (mclSize n = 0; n < size; n++) {
			CYBOZU_TEST_ASSERT(mzkpGroth16VerifyingKeyDeserialize(buf.data(), n) == 0);
		}
		CYBOZU_TEST_ASSERT(mzkpGroth16VerifyingKeyDeserialize(0, 0) == 0);
	}
	mzkpGroth16VerifyingKeyDestroy(vk);
}

CYBOZU_TEST_AUTO(prove)
{
	mzkpGroth16ProvingKey *pk = mzkpGroth16ProvingKeyLoadZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
	mzkpGroth16VerifyingKey *vk = mzkpGroth16VerifyingKeyLoadZkeyBuf(g_cubicZkey, sizeof(g_cubicZkey));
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
	// the JSON of the proof of mzkp
	{
		char buf[4096];
		const mclSize len = mzkpGroth16ProofGetJson(buf, sizeof(buf), &proof);
		CYBOZU_TEST_ASSERT(len > 0);
		mzkpGroth16Proof p;
		CYBOZU_TEST_EQUAL(mzkpGroth16ProofSetJson(&p, buf, len), 1);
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
	mzkpGroth16ProvingKeyDestroy(pk);
	mzkpGroth16VerifyingKeyDestroy(vk);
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
	mzkpGroth16ProvingKey *pk = mzkpGroth16ProvingKeyLoadZkey(zkey);
	mzkpGroth16VerifyingKey *vk = mzkpGroth16VerifyingKeyLoadZkey(zkey);
	CYBOZU_TEST_ASSERT(pk != 0 && vk != 0);
	if (pk == 0 || vk == 0) return;
	const mclSize n = mzkpGroth16ProvingKeyGetNumWires(pk);
	const mclSize numPublic = mzkpGroth16VerifyingKeyGetNumPublic(vk);
	CYBOZU_TEST_EQUAL(mzkpGroth16ProvingKeyGetNumPublic(pk), numPublic);
	std::vector<mclBnFr> z(n);
	CYBOZU_TEST_EQUAL(mzkpGroth16LoadWtns(z.data(), n, wtns), n);
	mzkpGroth16Proof proof;
	CYBOZU_TEST_EQUAL(mzkpGroth16Prove(&proof, pk, z.data(), n), 1);
	CYBOZU_TEST_EQUAL(mzkpGroth16Verify(vk, &proof, z.data() + 1, numPublic), 1);
	printf("file: %u wires, %u public signals, domainSize %u\n", (unsigned)n, (unsigned)numPublic, mzkpGroth16ProvingKeyGetDomainSize(pk));
	mzkpGroth16ProvingKeyDestroy(pk);
	mzkpGroth16VerifyingKeyDestroy(vk);
}
