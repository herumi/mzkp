#pragma once
/**
	@file
	@brief the initialization of mzkp
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
/*
	mzkp::init() is the initialization for the users: call it once before any other function of mzkp.
		if (!mzkp::init()) { error }
	It initializes mcl for the curves of the build (see config.hpp) and the Poseidon parameters, so that all the parts of mzkp can be used.
	initCurve() is the low-level one which initializes only the curves. Both return true if success.
	These functions are not thread safe: do not call them while other functions are running. They may be called more than once.
	The C API has its own functions (mzkpInit of mzkp.h, mzkpGroth16Init of groth16.h), which also check the layout of the C structs.
	Every header of mzkp which needs the initialization includes this file.
*/
#include <mzkp/engine.hpp>
#include <mzkp/parallel.hpp>
#include <mzkp/poseidon.hpp>

namespace mzkp {

namespace local {

// [lambda] P == (beta x, y) for the base point of E
template<class E>
inline bool checkGLV()
{
	typedef typename E::Point G;
	G P = E::getBasePoint();
	P.normalize();
	G Q;
	G::mul(Q, P, E::glvLambda());
	G R = P;
	R.x *= E::glvBeta();
	return !P.isZero() && Q == R;
}

} // mzkp::local

/*
	the low-level initialization: only the curves, without the Poseidon parameters. Use init() unless there is a reason.
	It initializes the cycle fixed by MCL_USE_GRUMPKIN (Fp, Fr, G1, G2, GT of the BN curve and GG), and registers the parallel-for of mzkp to the MSM of mcl.
	MCL_USE_GRUMPKIN=0: initialize only the pairing curve (MZKP_CURVE)
	The parts which use Poseidon (poseidon.hpp, nova.hpp, compressed.hpp, the Poseidon gadgets and transcripts) do not work only with it.
	return true if success
*/
inline bool initCurve()
{
	bool b;
#if MCL_USE_GRUMPKIN != 0
	mcl::initGrumpkin(&b);
	if (!b) return false;
	registerMclParallelFor();
	return local::checkGLV<BnEngine>() && local::checkGLV<GrumpkinEngine>();
#else
#if MZKP_CURVE == 1
	mcl::initPairing(&b, mcl::BN_SNARK1);
#elif MZKP_CURVE == 2
	mcl::initPairing(&b, mcl::BN382);
#else
	mcl::initPairing(&b, mcl::BLS12_381);
	if (!b) return false;
	/*
		The serialized form of Fr, Fp, G1 and G2 is that of Ethereum (big endian) and
		hashAndMapToG1/G2 without a DST are hash_to_curve of RFC 9380.
	*/
	mcl::Fp::setETHserialization(true);
	mcl::Fr::setETHserialization(true);
	if (!mcl::setMapToMode(MCL_MAP_TO_MODE_HASH_TO_CURVE)) return false;
	mcl::verifyOrderG1(true);
	mcl::verifyOrderG2(true);
#endif
	if (!b) return false;
	registerMclParallelFor();
	return local::checkGLV<BnEngine>();
#endif
}

// initialize the curves (initCurve) and the Poseidon parameters. return true if success
inline bool init()
{
	return initCurve() && initPoseidon();
}

} // mzkp
