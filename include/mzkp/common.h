#pragma once
/**
	@file
	@brief C API of mzkp common to all the configurations: the number of threads and the kept buffers
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	mzkp.h (the IVC) and groth16.h (Groth16) include this file.
	The functions are in src/mzkp_common.cpp, which is in the library of every configuration.
*/
// the C API of mcl of the curve of the build: bn382 / bls12-381 / bn254
#if defined(MCL_USE_GRUMPKIN) && MCL_USE_GRUMPKIN == 2
#include <mcl/bn_c384.h>
#elif defined(MCL_FP_BIT) && MCL_FP_BIT == 384
	#if defined(MCL_FR_BIT) && MCL_FR_BIT == 384
#include <mcl/bn_c384.h>
	#else
#include <mcl/bn_c384_256.h>
	#endif
#else
#include <mcl/bn_c256.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
	set the number of threads used by the prover and the verifier (the thread pool of mcl, which the MSM of mcl also uses)
	n = 0: the default (the environment variable MZKP_NUM_THREADS if it is set, otherwise the hardware concurrency)
	The results do not depend on the number of threads.
	It can be called before or after the initialization (mzkpInit, mzkpGroth16Init).
	This function is not thread safe. Do not call it while other functions are running.
*/
MCL_DLL_API void mzkpSetNumThreads(uint32_t n);
/*
	free the buffers kept for the reuse across the proofs (the pool of the work vectors of mzkp and the slots of the MSM of mcl).
	The next proof allocates them again. This function is not thread safe as mzkpSetNumThreads.
*/
MCL_DLL_API void mzkpFreeBuffers(void);

#ifdef __cplusplus
}
#endif
