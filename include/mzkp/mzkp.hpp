#pragma once
/**
	@file
	@brief mzkp : Nova IVC on the BN254 / Grumpkin cycle built on mcl
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/config.hpp>
// the IVC (nova.hpp, compressed.hpp) needs the 2-cycle. Only DirectSNARK is available if MCL_USE_GRUMPKIN=0.
#if MCL_USE_GRUMPKIN != 0
#include <mzkp/nova.hpp>
#include <mzkp/compressed.hpp>
#endif
#include <mzkp/direct.hpp>

namespace mzkp {

static constexpr int version = 0x0900; // 0xABCD = A.BC.D

// initialize mcl (the cycle fixed by MCL_USE_GRUMPKIN, or only the BN curve if it is 0) and the Poseidon parameters
inline bool initAll()
{
	bool b;
	init(&b);
	if (!b) return false;
	return initPoseidon();
}

} // mzkp
