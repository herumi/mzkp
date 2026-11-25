#pragma once
/**
	@file
	@brief mnova : Nova IVC on the BN254 / Grumpkin cycle built on mcl
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mnova/config.hpp>
// the IVC (nova.hpp, compressed.hpp) needs the 2-cycle. Only DirectSNARK is available if MCL_USE_GRUMPKIN=0.
#if MCL_USE_GRUMPKIN != 0
#include <mnova/nova.hpp>
#include <mnova/compressed.hpp>
#endif
#include <mnova/direct.hpp>

namespace mnova {

// initialize mcl (the cycle fixed by MCL_USE_GRUMPKIN, or only the BN curve if it is 0) and the Poseidon parameters
inline bool initAll()
{
	bool b;
	init(&b);
	if (!b) return false;
	return initPoseidon();
}

} // mnova
