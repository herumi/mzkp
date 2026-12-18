#pragma once
/**
	@file
	@brief the engines of the BN254 / Grumpkin (or BN382 / Grumpkin382) cycle, or of the only pairing curve
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/config.hpp>
#include <mcl/bn.hpp>
#include <assert.h>

namespace mzkp {

/*
	An engine is the triple (Scalar, Base, Point) of a curve.
	Scalar: the field of the circuit (the scalar field of Point)
	Base: the field of the coordinates of Point
	The two engines of a cycle satisfy E1::Scalar == E2::Base and E1::Base == E2::Scalar.
	GrumpkinEngine is defined only if MCL_USE_GRUMPKIN != 0 (see config.hpp).
*/
/*
	the constants of the GLV endomorphism phi(x, y) = (beta x, y) = [lambda] (x, y) of G1 (misc/gen_glv.py)
	beta, lambda: primitive cube roots of unity of Fp, Fr. Those of GG are the same values with the fields swapped.
*/
#if MZKP_CURVE == 1
#define MZKP_GLV_LAMBDA "0x30644e72e131a029048b6e193fd84104cc37a73fec2bc5e9b8ca0b2d36636f23"
#define MZKP_GLV_BETA "0x30644e72e131a0295e6dd9e7e0acccb0c28f069fbb966e3de4bd44e5607cfd48"
#elif MZKP_CURVE == 3
#define MZKP_GLV_LAMBDA "0x73eda753299d7d483339d80809a1d804a7780001fffcb7fcfffffffe00000001"
#define MZKP_GLV_BETA "0x5f19672fdf76ce51ba69c6076a0f77eaddb3a93be6f89688de17d813620a00022e01fffffffefffe"
// the standard generator of G1 of BLS12-381
#define MZKP_BLS12_381_GX "0x17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb"
#define MZKP_BLS12_381_GY "0x08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1"
#else
#define MZKP_GLV_LAMBDA "0x240026400f3d82b2e42de1252000e5803cf60565c80000024001320028a3fffffffffffcffff33fffffffffffffffff6"
#define MZKP_GLV_BETA "0x240026400f3d82b2e42de12568011ee04c3386bf3a000006000330006c6000000000000cc0036300000000000000000b"
#endif

// the BN side of the cycle: BN254 (BN_SNARK1) or BN382
// MCL_USE_GRUMPKIN=0: the only engine. The curve is BN254, BN382 or BLS12-381 (MZKP_CURVE ; the name is kept for BLS12-381)
struct BnEngine {
	typedef mcl::Fr Scalar;
	typedef mcl::Fp Base;
	typedef mcl::G1 Point;
	typedef mcl::G2 G2; // the pairing partner (for KZG)
	// the generator: (1, 2) of BN254, (-1, 1) of BN382 or the standard generator of BLS12-381
#if MCL_USE_GRUMPKIN != 0
	static const Point& getBasePoint() { return mcl::getG1basePoint(); }
#else
	// mcl does not fix the generator if MCL_USE_GRUMPKIN=0 (call this after init)
	static const Point& getBasePoint()
	{
		static const Point P = makeBasePoint();
		return P;
	}
	static Point makeBasePoint()
	{
		Point P;
		bool b;
#if MZKP_CURVE == 1
		P.set(&b, Base(1), Base(2));
#elif MZKP_CURVE == 2
		P.set(&b, Base(-1), Base(1));
#else
		P.set(&b, Base(MZKP_BLS12_381_GX), Base(MZKP_BLS12_381_GY)); // the order is verified by mcl
#endif
		assert(b);
		if (!b) P.clear();
		return P;
	}
#endif
	// the GLV endomorphism of Point (the pair is checked by init). Used by the folding scalar (local::challengeToGLVScalar).
	static const Scalar& glvLambda() { static const Scalar v(MZKP_GLV_LAMBDA); return v; }
	static const Base& glvBeta() { static const Base v(MZKP_GLV_BETA); return v; }
};

#if MCL_USE_GRUMPKIN != 0
// the Grumpkin side of the cycle: Grumpkin or Grumpkin382
struct GrumpkinEngine {
	typedef mcl::Fp Scalar;
	typedef mcl::Fr Base;
	typedef mcl::GG Point;
	static const Point& getBasePoint() { return mcl::getGGbasePoint(); }
	// the GLV endomorphism of GG (the cube roots of unity swap the fields of BnEngine)
	static const Scalar& glvLambda() { static const Scalar v(MZKP_GLV_BETA); return v; }
	static const Base& glvBeta() { static const Base v(MZKP_GLV_LAMBDA); return v; }
};
#endif

} // mzkp
