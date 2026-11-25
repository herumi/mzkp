#pragma once
/**
	@file
	@brief the constants of mnova which depend on the cycle of the curves
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mcl/config.hpp>
#include <stddef.h>
#include <stdint.h>

/*
	The cycle is fixed by MCL_USE_GRUMPKIN of mcl :
	1 : BN254 (BN_SNARK1) and Grumpkin (MCL_FP_BIT = MCL_FR_BIT = 256)
	2 : BN382 and Grumpkin382 (MCL_FP_BIT = MCL_FR_BIT = 384)
	0 : no cycle. Only the BN curve is used : BN254 if MCL_FP_BIT = 256, BN382 if MCL_FP_BIT = 384.
	    The parts which need the partner curve (GrumpkinEngine, nova.hpp, compressed.hpp, step_r1cs.hpp, pbkdf2.hpp and the C API) are not available.

	MNOVA_CURVE : the BN curve. 1 = BN254 (BN_SNARK1), 2 = BN382
*/
#if MCL_USE_GRUMPKIN == 1 || MCL_USE_GRUMPKIN == 2
	#define MNOVA_CURVE MCL_USE_GRUMPKIN
#elif MCL_USE_GRUMPKIN == 0
	#if MCL_FP_BIT == 256 && MCL_FR_BIT == 256
		#define MNOVA_CURVE 1
	#elif MCL_FP_BIT == 384 && MCL_FR_BIT == 384
		#define MNOVA_CURVE 2
	#else
		#error "mnova with MCL_USE_GRUMPKIN=0 requires MCL_FP_BIT = MCL_FR_BIT = 256 (BN254) or 384 (BN382)"
	#endif
#else
	#error "mnova requires MCL_USE_GRUMPKIN=0, 1 or 2"
#endif
#if MNOVA_CURVE == 1
	#define MNOVA_FIELD_BYTE 32
#else
	#define MNOVA_FIELD_BYTE 48
#endif

namespace mnova {

// the byte size of an element of the two fields of the cycle (the modulus is less than 2^(8 FIELD_BYTE))
static const size_t FIELD_BYTE = MNOVA_FIELD_BYTE;
// the number of bits of the folding challenge r
static const size_t CHALLENGE_BIT = 128;
// a value of the scalar field is represented by limbs of LIMB_BIT bits in the base field (for the random oracle and the circuit)
static const size_t LIMB_BIT = 64;
static const size_t N_LIMBS = FIELD_BYTE * 8 / LIMB_BIT;
// a value of the other field is absorbed by the random oracle as N_CHUNKS chunks of CHUNK_BIT bits (the lowest first)
static const size_t CHUNK_BIT = 128;
static const size_t N_CHUNKS = FIELD_BYTE * 8 / CHUNK_BIT;
// the hashes of the IVC and the digests are truncated to HASH_BIT bits so that the value fits in both fields of the cycle
static const size_t HASH_BIT = 253;
// the mask of the top byte of a 32-byte digest (little endian)
static const uint8_t HASH_TOP_MASK = uint8_t((1u << (HASH_BIT - 248)) - 1);

} // mnova
