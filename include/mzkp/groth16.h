#pragma once
/**
	@file
	@brief C API of Groth16 of mzkp (mzkp/groth16.hpp): the prover and the verifier for the files of snarkjs / rapidsnark
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	See "Groth16 (C API)" of api.md for the details of the functions.
*/
#if defined(MCL_FR_BIT) && MCL_FR_BIT == 384
	#error "Groth16 of mzkp does not support bn382"
#endif
#if defined(MCL_FP_BIT) && MCL_FP_BIT == 384
#include <mcl/bn_c384_256.h>
#else
#include <mcl/bn_c256.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

// opaque handles of the keys
struct mzkpGroth16Pk;
struct mzkpGroth16Vk;
#ifndef __cplusplus
typedef struct mzkpGroth16Pk mzkpGroth16Pk;
typedef struct mzkpGroth16Vk mzkpGroth16Vk;
#endif

// a proof (pi_a, pi_b, pi_c of snarkjs)
typedef struct {
	mclBnG1 A;
	mclBnG2 B;
	mclBnG1 C;
} mzkpGroth16Proof;

// compiledTimeVar: MCLBN_COMPILED_TIME_VAR. return 1 if success
// BLS12-381: the serialization is set to the standard format of Zcash / Ethereum (mclBn_setETHserialization(1))
// and mclBnG1_hashAndMapTo / mclBnG2_hashAndMapTo to hash_to_curve of RFC 9380 (mclBn_setMapToMode(MCL_MAP_TO_MODE_HASH_TO_CURVE))
MCL_DLL_API int mzkpGroth16Init(int compiledTimeVar);

// the proving key (NULL if error)
MCL_DLL_API mzkpGroth16Pk *mzkpGroth16LoadPkFromZkey(const char *path);
MCL_DLL_API mzkpGroth16Pk *mzkpGroth16LoadPkFromZkeyBuf(const void *buf, mclSize bufSize);
MCL_DLL_API void mzkpGroth16DestroyPk(mzkpGroth16Pk *pk);
MCL_DLL_API uint32_t mzkpGroth16GetPkNumWires(const mzkpGroth16Pk *pk);
MCL_DLL_API uint32_t mzkpGroth16GetPkNumPublicSignals(const mzkpGroth16Pk *pk);
MCL_DLL_API uint32_t mzkpGroth16GetPkDomainSize(const mzkpGroth16Pk *pk);

// the verifying key (NULL if error)
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16LoadVkFromZkey(const char *path);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16LoadVkFromZkeyBuf(const void *buf, mclSize bufSize);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16CreateVkFromJson(const char *str, mclSize size);
MCL_DLL_API mclSize mzkpGroth16GetVkJson(char *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk);
MCL_DLL_API void mzkpGroth16DestroyVk(mzkpGroth16Vk *vk);
MCL_DLL_API uint32_t mzkpGroth16GetVkNumPublicSignals(const mzkpGroth16Vk *vk);
MCL_DLL_API mclSize mzkpGroth16GetVkSerializedByteSize(const mzkpGroth16Vk *vk);
MCL_DLL_API mclSize mzkpGroth16SerializeVk(void *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16DeserializeVk(const void *buf, mclSize bufSize);

// setup with a random trapdoor (no MPC ceremony). return 1 if success
MCL_DLL_API int mzkpGroth16SetupFromR1cs(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const char *path);
MCL_DLL_API int mzkpGroth16SetupFromR1csBuf(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const void *buf, mclSize bufSize);
MCL_DLL_API int mzkpGroth16SaveZkey(const char *path, const mzkpGroth16Pk *pk, const mzkpGroth16Vk *vk);

// read the wires of a .wtns file to z. return the number of the wires, 0 if error
MCL_DLL_API mclSize mzkpGroth16LoadWtns(mclBnFr *z, mclSize maxN, const char *path);
MCL_DLL_API mclSize mzkpGroth16LoadWtnsBuf(mclBnFr *z, mclSize maxN, const void *buf, mclSize bufSize);

// return 1 if success / valid
MCL_DLL_API int mzkpGroth16Prove(mzkpGroth16Proof *proof, const mzkpGroth16Pk *pk, const mclBnFr *z, mclSize n);
MCL_DLL_API int mzkpGroth16Verify(const mzkpGroth16Vk *vk, const mzkpGroth16Proof *proof, const mclBnFr *X, mclSize n);

// A, B, C by the serialization of mcl (BLS12-381: the standard format of Zcash / Ethereum)
// serialize: return the written size if success else 0
// deserialize: return 1 if success else 0 (bufSize must be the size of the proof)
MCL_DLL_API mclSize mzkpGroth16GetProofSerializedByteSize(void);
MCL_DLL_API mclSize mzkpGroth16SerializeProof(void *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof);
MCL_DLL_API int mzkpGroth16DeserializeProof(mzkpGroth16Proof *proof, const void *buf, mclSize bufSize);

// proof.json and public.json of snarkjs. Get: return the length if success else 0. Set: return 1 if success
MCL_DLL_API mclSize mzkpGroth16GetProofJson(char *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof);
MCL_DLL_API int mzkpGroth16SetProofJson(mzkpGroth16Proof *proof, const char *str, mclSize size);
MCL_DLL_API mclSize mzkpGroth16GetPublicJson(char *buf, mclSize maxBufSize, const mclBnFr *X, mclSize n);
MCL_DLL_API int mzkpGroth16SetPublicJson(mclBnFr *X, mclSize n, const char *str, mclSize size);

// the arguments of verifyProof of the Solidity verifier of snarkjs (the same text as snarkjs zkey export soliditycalldata)
// return the length if success else 0 (the rule of mzkpGroth16GetProofJson). BN254 only (always 0 for BLS12-381)
MCL_DLL_API mclSize mzkpGroth16GetSolidityCalldata(char *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof, const mclBnFr *X, mclSize n);

// the form of arkworks (ark-groth16 with ark-serialize 0.5)
// compressed: 1 for serialize_compressed, 0 for serialize_uncompressed
// serialize: return the written size if success else 0. If buf is NULL, it only returns the size.
// deserialize: return 1 (or the key) if success else 0 (NULL). bufSize must be the size of the data
// Proof: ark_groth16::Proof (4 or 8 times the size of Fp)
MCL_DLL_API mclSize mzkpGroth16SerializeProofArk(void *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof, int compressed);
MCL_DLL_API int mzkpGroth16DeserializeProofArk(mzkpGroth16Proof *proof, const void *buf, mclSize bufSize, int compressed);
// Vk: ark_groth16::VerifyingKey
MCL_DLL_API mclSize mzkpGroth16SerializeVkArk(void *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk, int compressed);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16DeserializeVkArk(const void *buf, mclSize bufSize, int compressed);
// Public: Vec<Fr> (8 + 32 n bytes. the two modes are the same). deserialize: the data must have n values
MCL_DLL_API mclSize mzkpGroth16SerializePublicArk(void *buf, mclSize maxBufSize, const mclBnFr *X, mclSize n);
MCL_DLL_API int mzkpGroth16DeserializePublicArk(mclBnFr *X, mclSize n, const void *buf, mclSize bufSize);

#ifdef __cplusplus
} // extern "C"
#endif
