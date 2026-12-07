#pragma once
/**
	@file
	@brief C API of Groth16 of mzkp (mzkp/groth16.hpp): the prover and the verifier for the files of snarkjs / rapidsnark
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	See "C API" of api.md.
*/
#if defined(MCL_FR_BIT) && MCL_FR_BIT == 384
	#error "Groth16 of mzkp does not support BN382"
#endif
#if defined(MCL_FP_BIT) && MCL_FP_BIT == 384
#include <mcl/bn_c384_256.h>
#else
#include <mcl/bn_c256.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
	opaque handles of the keys
	They are created by the Load / Create / Deserialize functions and destroyed by the Destroy functions (NULL is ignored).
*/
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

/*
	initialize the library: mclBn_init of the curve of the build (MCL_BN_SNARK1 or MCL_BLS12_381) with compiledTimeVar
	compiledTimeVar: MCLBN_COMPILED_TIME_VAR
	return 1 if success
	In the build of the 2-cycle (BN254 and Grumpkin) this function calls mzkpInit, so the IVC of mzkp/mzkp.h can be used after it.
	This function is not thread safe. Do not call it while other functions are running.
*/
MCL_DLL_API int mzkpGroth16Init(int compiledTimeVar);

/*
	the proving key of a .zkey file of snarkjs (version 1, groth16)
	FromZkey maps the file (it is not kept after the function returns), FromZkeyBuf reads the data of the file in a buffer.
	return NULL if the file can not be read, is not a .zkey of the curve of the build or has an invalid point
*/
MCL_DLL_API mzkpGroth16Pk *mzkpGroth16LoadPkFromZkey(const char *path);
MCL_DLL_API mzkpGroth16Pk *mzkpGroth16LoadPkFromZkeyBuf(const void *buf, mclSize bufSize);
MCL_DLL_API void mzkpGroth16DestroyPk(mzkpGroth16Pk *pk);
// the number of the wires (including the wire 0 = 1): the size of z of mzkpGroth16Prove
MCL_DLL_API uint32_t mzkpGroth16GetPkNumWires(const mzkpGroth16Pk *pk);
// the number of the public signals (the wires 1 .. numPublic)
MCL_DLL_API uint32_t mzkpGroth16GetPkNumPublicSignals(const mzkpGroth16Pk *pk);
// a power of two
MCL_DLL_API uint32_t mzkpGroth16GetPkDomainSize(const mzkpGroth16Pk *pk);

/*
	the verifying key
	FromZkey / FromZkeyBuf read only the header and the points of the public signals of a .zkey file.
	CreateVkFromJson reads the text str[0 .. size) of verification_key.json of snarkjs (snarkjs zkey export verificationkey).
	GetVkJson writes the same text as snarkjs by the rule of mzkpGroth16GetProofJson.
	Serialize / Deserialize use the serialization of mcl (alpha1, beta2, gamma2, delta2, the number of IC, IC), which is not a format of snarkjs.
	Serialize: return the written size if success else 0
	Load / Create / Deserialize: return NULL if the data is broken
*/
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16LoadVkFromZkey(const char *path);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16LoadVkFromZkeyBuf(const void *buf, mclSize bufSize);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16CreateVkFromJson(const char *str, mclSize size);
MCL_DLL_API mclSize mzkpGroth16GetVkJson(char *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk);
MCL_DLL_API void mzkpGroth16DestroyVk(mzkpGroth16Vk *vk);
MCL_DLL_API uint32_t mzkpGroth16GetVkNumPublicSignals(const mzkpGroth16Vk *vk);
MCL_DLL_API mclSize mzkpGroth16GetVkSerializedByteSize(const mzkpGroth16Vk *vk);
MCL_DLL_API mclSize mzkpGroth16SerializeVk(void *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk);
MCL_DLL_API mzkpGroth16Vk *mzkpGroth16DeserializeVk(const void *buf, mclSize bufSize);

/*
	read the wires of a .wtns file of snarkjs (version 2) to z[0 .. n) where n is the number of the wires of the file (z[0] = 1)
	return n if success, 0 if the file is not a .wtns of the scalar field of the build or n > maxN
*/
MCL_DLL_API mclSize mzkpGroth16LoadWtns(mclBnFr *z, mclSize maxN, const char *path);
MCL_DLL_API mclSize mzkpGroth16LoadWtnsBuf(mclBnFr *z, mclSize maxN, const void *buf, mclSize bufSize);

/*
	make the proof of the wires z[n] (n = mzkpGroth16GetPkNumWires(pk), z[0] = 1, the order of the .wtns file)
	return 1 if success, 0 if n or z[0] is wrong or the random source of the OS fails
	The R1CS is not checked: the proof is not valid if z does not satisfy it.
*/
MCL_DLL_API int mzkpGroth16Prove(mzkpGroth16Proof *proof, const mzkpGroth16Pk *pk, const mclBnFr *z, mclSize n);

/*
	verify the proof for the public signals X[n] (n = mzkpGroth16GetVkNumPublicSignals(vk))
	return 1 if valid
*/
MCL_DLL_API int mzkpGroth16Verify(const mzkpGroth16Vk *vk, const mzkpGroth16Proof *proof, const mclBnFr *X, mclSize n);

/*
	A, B, C by the serialization of mcl: 128 bytes for BN254 (32 + 64 + 32), 192 bytes for BLS12-381 (48 + 96 + 48)
	Serialize: return the written size if success else 0
	Deserialize: return the read size if success else 0 (the points are valid and not zero if it succeeds)
*/
MCL_DLL_API mclSize mzkpGroth16GetProofSerializedByteSize(void);
MCL_DLL_API mclSize mzkpGroth16SerializeProof(void *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof);
MCL_DLL_API mclSize mzkpGroth16DeserializeProof(mzkpGroth16Proof *proof, const void *buf, mclSize bufSize);

/*
	proof.json of snarkjs / rapidsnark
	GetJson: write the text with the terminating NUL and return its length (without the NUL).
	  return 0 if maxBufSize <= the length. buf = NULL: only return the length.
	SetJson: return 1 if success, 0 if str[0 .. size) is not the form of proof.json or a point is not valid
*/
MCL_DLL_API mclSize mzkpGroth16GetProofJson(char *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof);
MCL_DLL_API int mzkpGroth16SetProofJson(mzkpGroth16Proof *proof, const char *str, mclSize size);

/*
	public.json of snarkjs: an array of the decimal strings of the public signals such as ["35", "5"]
	GetPublicJson: the same rule as mzkpGroth16GetProofJson
	SetPublicJson: read the n values to X. return 1 if success, 0 if the text is not such an array of n values
*/
MCL_DLL_API mclSize mzkpGroth16GetPublicJson(char *buf, mclSize maxBufSize, const mclBnFr *X, mclSize n);
MCL_DLL_API int mzkpGroth16SetPublicJson(mclBnFr *X, mclSize n, const char *str, mclSize size);

#ifdef __cplusplus
} // extern "C"
#endif
