#pragma once
/**
	@file
	@brief many random field elements from a 256-bit seed of the OS expanded by AES-256-CTR
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	F::setByCSPRNG reads the random source of the OS for each element (about 80 nsec per element, serial),
	which is slow for the random witness of the zero-knowledge folding (the size of the circuit).
	fillRandom takes one 256-bit seed from the OS and expands it by AES-256-CTR with the rejection sampling:
	- the elements are split into segments of RANDOM_SEGMENT elements and the segment s has its own keystream
	  (the counter block is the 128-bit big endian integer s 2^64 + (the block index in the segment)),
	- a candidate is FIELD_BYTE (32 or 48) bytes (the byte size of the field) of the keystream (little endian) masked to the bit size of r;
	  it is accepted if it is less than r (about 76% for BN254), so the accepted values are exactly uniform
	  (no reduction mod r: 8 FIELD_BYTE bits mod r is biased, and a reduction of the double size costs more than AES),
	- the j-th accepted candidate c of the keystream is used as the internal (Montgomery) representation
	  of the j-th element of the segment (F::setArrayRaw), i.e., the element is c / R mod r where R = 2^(8 FIELD_BYTE).
	  x -> x / R is a bijection, so the elements are still exactly uniform and the Montgomery conversion is not necessary.
	  (R is that of mcl for both the 32-bit and the 64-bit Unit if MCL_FP_BIT = 8 FIELD_BYTE)
	An element depends only on the seed and its index, so the segments are generated in parallel and
	the result does not depend on the number of threads.
	The seed and the keystream are cleared after use.

	Define MZKP_DONT_USE_AES to use F::setByCSPRNG for each element (it is defined automatically for WebAssembly, see config.hpp)
	(cybozu/aes.hpp needs AES-NI on x64, CommonCrypto on macOS, bcrypt on Windows / ARM64 and OpenSSL on the others).
*/
#include <mzkp/config.hpp>
#include <mcl/bn.hpp>
#include <mzkp/parallel.hpp>
#ifndef MZKP_DONT_USE_AES
#include <cybozu/aes.hpp>
#endif
#include <atomic>
#include <stdint.h>
#include <string.h>

namespace mzkp {

namespace local {

static const size_t RANDOM_SEED_SIZE = 32;
// the number of the elements of a segment (a segment has its own keystream)
static const size_t RANDOM_SEGMENT = 1024;
// the minimum number of the segments of a chunk of fillRandom
static const size_t RANDOM_PAR_MIN_SEGMENTS = 4;

#ifndef MZKP_DONT_USE_AES

// out[j] for j in [0, n): the first n (<= RANDOM_SEGMENT) elements of the segment segIdx (see the top of this file)
template<class F>
inline bool fillRandomSegment(F *out, size_t n, uint64_t segIdx, const uint8_t *seed)
{
	typedef cybozu::crypto::Cipher Cipher;
	const size_t BATCH = 64; // candidates generated at once
	const size_t byteSize = F::getByteSize();
	const size_t N = F::getUnitSize();
	const uint8_t topMask = uint8_t(0xff >> (byteSize * 8 - F::getBitSize()));
	// a candidate is byteSize bytes (FIELD_BYTE, or BASE_BYTE for the base field of BLS12-381) and R must be 2^(8 byteSize)
	if ((byteSize != FIELD_BYTE && byteSize != BASE_BYTE) || N * sizeof(mcl::Unit) != byteSize) return false;
	Cipher aes(Cipher::N_AES256_CTR);
	if (!aes.isValid()) return false;
	// the counter block: segIdx (big endian) and the block index 0
	uint8_t iv[16];
	memset(iv, 0, sizeof(iv));
	for (int i = 0; i < 8; i++) iv[7 - i] = uint8_t(segIdx >> (8 * i));
	bool b;
	aes.setup(&b, Cipher::Encoding, seed, RANDOM_SEED_SIZE, iv, sizeof(iv));
	if (!b) return false;
	uint8_t buf[MAX_FIELD_BYTE * BATCH];
	mcl::Unit u[MAX_FIELD_BYTE / sizeof(mcl::Unit)];
	const size_t bufSize = byteSize * BATCH;
	bool ok = true;
	size_t pos = 0;
	while (pos < n) {
		// the keystream is the encryption of zeros
		memset(buf, 0, bufSize);
		if (aes.update(reinterpret_cast<char*>(buf), reinterpret_cast<const char*>(buf), int(bufSize)) != int(bufSize)) {
			ok = false;
			break;
		}
		for (size_t c = 0; c < BATCH && pos < n; c++) {
			uint8_t *p = buf + byteSize * c;
			p[byteSize - 1] &= topMask;
			mcl::fp::convertArrayAsLE(u, N, p, byteSize);
			if (out[pos].setArrayRaw(u)) pos++; // rejected if the candidate >= r
		}
	}
	mcl::secureZero(buf, sizeof(buf));
	mcl::secureZero(u, sizeof(u));
	return ok;
}

/*
	out[i] for i in [0, n) by seed[RANDOM_SEED_SIZE]: deterministic and independent of the number of threads
	(for fillRandom and the tests; the seed must be secret and used only once)
*/
template<class F>
inline bool fillRandomWithSeed(F *out, size_t n, const uint8_t *seed)
{
	const size_t numSegments = (n + RANDOM_SEGMENT - 1) / RANDOM_SEGMENT;
	std::atomic<int> failed(0);
	parallelFor(numSegments, RANDOM_PAR_MIN_SEGMENTS, [&](size_t begin, size_t end, size_t) {
		for (size_t s = begin; s < end; s++) {
			const size_t pos = s * RANDOM_SEGMENT;
			const size_t m = (n - pos < RANDOM_SEGMENT) ? n - pos : RANDOM_SEGMENT;
			if (!fillRandomSegment(out + pos, m, uint64_t(s), seed)) failed.store(1, std::memory_order_relaxed);
		}
	});
	return failed.load() == 0;
}

#endif // MZKP_DONT_USE_AES

/*
	out[i] = a uniformly random element for i in [0, n)
	return false if the random source of the OS or AES fails (then out is not usable)
*/
template<class F>
inline bool fillRandom(F *out, size_t n)
{
#ifdef MZKP_DONT_USE_AES
	for (size_t i = 0; i < n; i++) {
		bool b;
		out[i].setByCSPRNG(&b);
		if (!b) return false;
	}
	return true;
#else
	if (n == 0) return true;
	uint8_t seed[RANDOM_SEED_SIZE];
	bool b;
	mcl::fp::RandGen::get().read(&b, seed, uint32_t(sizeof(seed)));
	if (!b) return false;
	const bool ok = fillRandomWithSeed(out, n, seed);
	mcl::secureZero(seed, sizeof(seed));
	return ok;
#endif
}

} // mzkp::local

} // mzkp
