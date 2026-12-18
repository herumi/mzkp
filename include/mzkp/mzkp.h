#pragma once
/**
	@file
	@brief C API of mzkp : Nova IVC on the bn254 / Grumpkin cycle (or the bn382 / Grumpkin382 cycle if MCL_USE_GRUMPKIN=2)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#if defined(MCL_USE_GRUMPKIN) && MCL_USE_GRUMPKIN == 2
#include <mcl/bn_c384.h>
#else
#include <mcl/bn_c256.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
	opaque handles
	The public parameters and the IVC proof have variable sizes, so they are created and destroyed by the functions below.
*/
struct mzkpStepCircuit;
struct mzkpPublicParams;
struct mzkpRecursiveSNARK;
struct mzkpCompressedSNARK;
#ifndef __cplusplus
typedef struct mzkpStepCircuit mzkpStepCircuit;
typedef struct mzkpPublicParams mzkpPublicParams;
typedef struct mzkpRecursiveSNARK mzkpRecursiveSNARK;
typedef struct mzkpCompressedSNARK mzkpCompressedSNARK;
#endif

/*
	a step circuit z_{i+1} = F(z_i) as R1CS matrices and a witness generator
	The variables are 0 .. numVars : the column 0 is the constant 1 and the columns 1 .. numVars are the variables.
	A, B, C : COO triples (row, col, val) with (A z) o (B z) = C z for z = (1, var_1, ..., var_numVars)
	zInIdx[k] / zOutIdx[k] (k < arity, in [1, numVars]) : the variables of the input / output z
	witness(W, zIn, userData) : fills W[v - 1] for the variables v = 1 .. numVars given zIn[0 .. arity). W[zInIdx[k] - 1] is set to zIn[k] before the call. return nonzero if success.
	The arrays are copied by mzkpStepCircuitCreate. witness and userData are kept and called at each step.
*/
typedef struct {
	const uint32_t *Arow; const uint32_t *Acol; const mclBnFr *Aval;
	const uint32_t *Brow; const uint32_t *Bcol; const mclBnFr *Bval;
	const uint32_t *Crow; const uint32_t *Ccol; const mclBnFr *Cval;
	const uint32_t *zInIdx;
	const uint32_t *zOutIdx;
	int (*witness)(mclBnFr *W, const mclBnFr *zIn, void *userData);
	void *userData;
	uint32_t numCons;
	uint32_t numVars;
	uint32_t arity;
	uint32_t Annz;
	uint32_t Bnnz;
	uint32_t Cnnz;
} mzkpStepCircuitR1CS;

/*
	initialize the library : mclBn_init(MCL_BN_SNARK1, compiledTimeVar), Grumpkin and the Poseidon parameters
	compiledTimeVar : MCLBN_COMPILED_TIME_VAR
	return 1 if success
	This function is not thread safe. Do not call it while other functions are running.
*/
MCL_DLL_API int mzkpInit(int compiledTimeVar);

/*
	set the number of threads used by the prover and the verifier (the thread pool of mcl, which the MSM of mcl also uses)
	n = 0 : the default (the environment variable MZKP_NUM_THREADS if it is set, otherwise the hardware concurrency)
	The results do not depend on the number of threads.
	This function is not thread safe. Do not call it while other functions are running.
*/
MCL_DLL_API void mzkpSetNumThreads(uint32_t n);
/*
	free the buffers kept for the reuse across the proofs (the pool of the work vectors of mzkp and the slots of the MSM of mcl).
	The next proof allocates them again. This function is not thread safe as mzkpSetNumThreads.
*/
MCL_DLL_API void mzkpFreeBuffers(void);

// return NULL if the circuit is invalid (an index out of range)
MCL_DLL_API mzkpStepCircuit *mzkpStepCircuitCreate(const mzkpStepCircuitR1CS *c);
MCL_DLL_API void mzkpStepCircuitDestroy(mzkpStepCircuit *c);
MCL_DLL_API uint32_t mzkpStepCircuitGetArity(const mzkpStepCircuit *c);

/*
	public parameters from the step circuit (the shapes of the augmented circuits, the commitment keys and the digest)
	return NULL if the synthesis fails
*/
MCL_DLL_API mzkpPublicParams *mzkpPublicParamsCreate(const mzkpStepCircuit *c);
/*
	public parameters whose bn254 commitment key is the KZG SRS (powers of tau), so that the compressed SNARK uses HyperKZG on the bn254 side
	ptauFile : a snarkjs .ptau file (e.g. powersOfTau28_hez_final_XX.ptau with 2^XX >= the padded size of the primary circuit)
	           NULL : an INSECURE random SRS generated here (for tests only ; the prover knows tau)
	return NULL if it fails
*/
MCL_DLL_API mzkpPublicParams *mzkpPublicParamsCreateKZG(const mzkpStepCircuit *c, const char *ptauFile);
/*
	the same with preprocessing = 1 : the bn254 key has sparkSize (about 2^18 for a small step circuit) generators and the compressed SNARK
	is the preprocessing one (MicroSpartan + HyperKZG ; the verifier does not touch the R1CS matrices). The ptau must have 2^XX >= sparkSize.
*/
MCL_DLL_API mzkpPublicParams *mzkpPublicParamsCreateKZGEx(const mzkpStepCircuit *c, const char *ptauFile, int preprocessing);
/*
	choose the opening of HyperKZG of the KZG parameters : numCommitments = 1 (default) or 2
	1 : the proof has one commitment (32 bytes shorter), the prover has one MSM of the size of the circuit less,
	    and the verifier computes three pairings (about 0.1 msec more). It needs parameters with tau^2 H, tau^3 H
	    (those made by this version ; the serialized parameters of the older versions have only tau H, and 2 is their default).
	2 : the proof has two commitments and the verifier computes two pairings
	The prover and the verifier must choose the same one (a proof of the other kind is rejected).
	The keys are converted in place (cheap, the preprocessing is not done again).
	return 1 if success, 0 if pp is not a KZG one or numCommitments is invalid or the parameters do not support it (pp is unchanged)
*/
MCL_DLL_API int mzkpPublicParamsSetKZGOpening(mzkpPublicParams *pp, int numCommitments);
// 1 or 2 (0 if pp is not a KZG one)
MCL_DLL_API int mzkpPublicParamsGetKZGOpening(const mzkpPublicParams *pp);
// 1 if the parameters use the KZG key (the compressed SNARK is the HyperKZG one)
MCL_DLL_API int mzkpPublicParamsIsKZG(const mzkpPublicParams *pp);
// 1 if the parameters are for the preprocessing SNARK
MCL_DLL_API int mzkpPublicParamsIsPreprocessing(const mzkpPublicParams *pp);
MCL_DLL_API void mzkpPublicParamsDestroy(mzkpPublicParams *pp);
MCL_DLL_API uint32_t mzkpPublicParamsGetArity(const mzkpPublicParams *pp);
// the number of constraints of the primary (bn254 side, primary = 1) or the EC (Grumpkin side, primary = 0) circuit
MCL_DLL_API uint32_t mzkpPublicParamsGetNumCons(const mzkpPublicParams *pp, int primary);
MCL_DLL_API uint32_t mzkpPublicParamsGetNumVars(const mzkpPublicParams *pp, int primary);
// the digest (253 bits) as an element of Fr
MCL_DLL_API void mzkpPublicParamsGetDigest(mclBnFr *digest, const mzkpPublicParams *pp);
/*
	serialize : return the written size if success else 0
	deserialize : return NULL if the data is broken or longer than the parameters (the digest is recomputed and compared)
*/
MCL_DLL_API mclSize mzkpPublicParamsGetSerializedByteSize(const mzkpPublicParams *pp);
MCL_DLL_API mclSize mzkpPublicParamsSerialize(void *buf, mclSize maxBufSize, const mzkpPublicParams *pp);
MCL_DLL_API mzkpPublicParams *mzkpPublicParamsDeserialize(const void *buf, mclSize bufSize);

/*
	create the IVC proof of the base step (i = 0) from z0[0 .. arity)
	The circuit c must be the one of pp.
	return NULL if it fails
*/
MCL_DLL_API mzkpRecursiveSNARK *mzkpRecursiveSNARKCreate(const mzkpPublicParams *pp, const mzkpStepCircuit *c, const mclBnFr *z0);
MCL_DLL_API void mzkpRecursiveSNARKDestroy(mzkpRecursiveSNARK *s);
/*
	prove one more step (the first call only sets the number of steps to 1 as in microsoft/Nova)
	return 1 if success
*/
MCL_DLL_API int mzkpProveStep(mzkpRecursiveSNARK *s, const mzkpPublicParams *pp, const mzkpStepCircuit *c);
/*
	verify the proof of numSteps steps from z0 and write z_numSteps to zOut[0 .. arity)
	return 1 if valid
*/
MCL_DLL_API int mzkpVerify(mclBnFr *zOut, const mzkpRecursiveSNARK *s, const mzkpPublicParams *pp, uint64_t numSteps, const mclBnFr *z0);
MCL_DLL_API uint64_t mzkpGetNumSteps(const mzkpRecursiveSNARK *s);
// the arity of the proof (the number of the elements which mzkpGetOutputs writes). It is that of the serialized data for a deserialized proof.
MCL_DLL_API uint32_t mzkpRecursiveSNARKGetArity(const mzkpRecursiveSNARK *s);
// the current z_i (arity elements, not verified)
MCL_DLL_API void mzkpGetOutputs(mclBnFr *zi, const mzkpRecursiveSNARK *s);
/*
	serialize the IVC proof (the whole state : it can be deserialized and continued by mzkpProveStep)
	serialize : return the written size if success else 0
	deserialize : return NULL if the data is broken or longer than the proof. The proof is not verified ; call mzkpVerify.
*/
MCL_DLL_API mclSize mzkpRecursiveSNARKGetSerializedByteSize(const mzkpRecursiveSNARK *s);
MCL_DLL_API mclSize mzkpRecursiveSNARKSerialize(void *buf, mclSize maxBufSize, const mzkpRecursiveSNARK *s);
MCL_DLL_API mzkpRecursiveSNARK *mzkpRecursiveSNARKDeserialize(const void *buf, mclSize bufSize);

/*
	compressed SNARK : a succinct zero-knowledge proof made from an IVC proof (Spartan + IPA on both curves,
	Spartan + HyperKZG on the bn254 side if pp is a KZG one, or the preprocessing SNARK + HyperKZG if pp is a preprocessing one).
	The kind is decided by pp and recorded in the first byte of the serialized proof
	(0 : IPA, 3 : HyperKZG, 4 : preprocessing + HyperKZG, 1 and 2 : 3 and 4 with mzkpPublicParamsSetKZGOpening(pp, 2)).
	The prover / verifier keys are derived from pp deterministically (kept in the pp handle).
	Prove : return NULL if it fails (e.g. the IVC proof has no step)
	Verify : return 1 if valid and write z_numSteps to zOut[0 .. arity)
*/
MCL_DLL_API mzkpCompressedSNARK *mzkpCompressedSNARKProve(const mzkpPublicParams *pp, const mzkpRecursiveSNARK *s);
MCL_DLL_API void mzkpCompressedSNARKDestroy(mzkpCompressedSNARK *c);
MCL_DLL_API int mzkpCompressedSNARKVerify(mclBnFr *zOut, const mzkpCompressedSNARK *c, const mzkpPublicParams *pp, uint64_t numSteps, const mclBnFr *z0);
MCL_DLL_API mclSize mzkpCompressedSNARKGetSerializedByteSize(const mzkpCompressedSNARK *c);
MCL_DLL_API mclSize mzkpCompressedSNARKSerialize(void *buf, mclSize maxBufSize, const mzkpCompressedSNARK *c);
MCL_DLL_API mzkpCompressedSNARK *mzkpCompressedSNARKDeserialize(const void *buf, mclSize bufSize);

#ifdef __cplusplus
} // extern "C"
#endif
