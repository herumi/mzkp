#pragma once
/**
	@file
	@brief mnova : Nova IVC on the BN254 / Grumpkin cycle built on mcl
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mnova/nova.hpp>
#include <mnova/compressed.hpp>
#include <mnova/direct.hpp>

namespace mnova {

// initialize mcl (the cycle fixed by MCL_USE_GRUMPKIN) and the Poseidon parameters
inline bool initAll()
{
	bool b;
	init(&b);
	if (!b) return false;
	return initPoseidon();
}

} // mnova
