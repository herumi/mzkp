#pragma once
/**
	@file
	@brief the constants of mzkp which depend on the cycle of the curves
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mcl/config.hpp>
#include <stddef.h>
#include <stdint.h>

/*
	WebAssembly: the following macros are defined automatically (they can also be defined by the user for the other targets).
	MZKP_DONT_USE_AES: random.hpp does not use cybozu/aes.hpp, which needs OpenSSL for wasm.
	MZKP_DONT_USE_MMAP: binfile.hpp reads a file by fread instead of mmap.
*/
#ifdef __wasm__
	#ifndef MZKP_DONT_USE_AES
		#define MZKP_DONT_USE_AES
	#endif
	#ifndef MZKP_DONT_USE_MMAP
		#define MZKP_DONT_USE_MMAP
	#endif
#endif

/*
	The cycle is fixed by MCL_USE_GRUMPKIN of mcl:
	1: bn254 (BN_SNARK1) and Grumpkin (MCL_FP_BIT = MCL_FR_BIT = 256)
	2: bn382 and Grumpkin382 (MCL_FP_BIT = MCL_FR_BIT = 384)
	0: no cycle. Only one pairing curve is used (the engine is BnEngine also for BLS12-381):
	    bn254 if MCL_FP_BIT = MCL_FR_BIT = 256, bn382 if MCL_FP_BIT = MCL_FR_BIT = 384, BLS12-381 if MCL_FP_BIT = 384 and MCL_FR_BIT = 256.
	    The parts which need the partner curve (GrumpkinEngine, nova.hpp, compressed.hpp, step_r1cs.hpp, pbkdf2.hpp and the C API) are not available.

	MZKP_CURVE: the pairing curve. 1 = bn254 (BN_SNARK1), 2 = bn382, 3 = BLS12-381
	MZKP_FIELD_BYTE: the byte size of the scalar field Fr (the field of the circuits)
	MZKP_BASE_BYTE: the byte size of the base field Fp. It is MZKP_FIELD_BYTE except for BLS12-381 (Fr: 32 bytes, Fp: 48 bytes).
*/
#if MCL_USE_GRUMPKIN == 1 || MCL_USE_GRUMPKIN == 2
	#define MZKP_CURVE MCL_USE_GRUMPKIN
#elif MCL_USE_GRUMPKIN == 0
	#if MCL_FP_BIT == 256 && MCL_FR_BIT == 256
		#define MZKP_CURVE 1
	#elif MCL_FP_BIT == 384 && MCL_FR_BIT == 384
		#define MZKP_CURVE 2
	#elif MCL_FP_BIT == 384 && MCL_FR_BIT == 256
		#define MZKP_CURVE 3
	#else
		#error "mzkp with MCL_USE_GRUMPKIN=0 requires (MCL_FP_BIT, MCL_FR_BIT) = (256, 256) (bn254), (384, 384) (bn382) or (384, 256) (BLS12-381)"
	#endif
#else
	#error "mzkp requires MCL_USE_GRUMPKIN=0, 1 or 2"
#endif
#if MZKP_CURVE == 1
	#define MZKP_FIELD_BYTE 32
	#define MZKP_BASE_BYTE 32
#elif MZKP_CURVE == 2
	#define MZKP_FIELD_BYTE 48
	#define MZKP_BASE_BYTE 48
#else
	#define MZKP_FIELD_BYTE 32
	#define MZKP_BASE_BYTE 48
#endif

namespace mzkp {

// the byte size of an element of the two fields of the cycle (the modulus is less than 2^(8 FIELD_BYTE))
// BLS12-381 (no cycle): that of the scalar field Fr
static const size_t FIELD_BYTE = MZKP_FIELD_BYTE;
// the byte size of an element of the base field Fp of BnEngine (FIELD_BYTE except for BLS12-381)
static const size_t BASE_BYTE = MZKP_BASE_BYTE;
static const size_t MAX_FIELD_BYTE = FIELD_BYTE > BASE_BYTE ? FIELD_BYTE : BASE_BYTE;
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

} // mzkp
