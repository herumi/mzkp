#include <mzkp/poseidon.hpp>
#include <mzkp/init.hpp>
#include <cybozu/test.hpp>

using namespace mzkp;

CYBOZU_TEST_AUTO(init)
{
	bool b;
#if MCL_USE_GRUMPKIN != 0
	mcl::initGrumpkin(&b);
#elif MZKP_CURVE == 1
	mcl::initPairing(&b, mcl::BN_SNARK1);
#elif MZKP_CURVE == 2
	mcl::initPairing(&b, mcl::BN382);
#else
	mcl::initPairing(&b, mcl::BLS12_381);
#endif
	CYBOZU_TEST_ASSERT(b);
	CYBOZU_TEST_ASSERT(initPoseidon());
}

// mzkp::init() initializes the Poseidon parameters and mzkp::initCurve() does not
CYBOZU_TEST_AUTO(mzkpInit)
{
	PoseidonFr::inited_ = false;
	PoseidonFp::inited_ = false;
	CYBOZU_TEST_ASSERT(initCurve());
	CYBOZU_TEST_ASSERT(!PoseidonFr::inited_);
	CYBOZU_TEST_ASSERT(!PoseidonFp::inited_);
	CYBOZU_TEST_ASSERT(mzkp::init());
	CYBOZU_TEST_ASSERT(PoseidonFr::inited_);
	CYBOZU_TEST_ASSERT(PoseidonFp::inited_);
}

template<class P>
void testVectors(const size_t *testN, const char *const *test, size_t n)
{
	typedef typename P::F_ F;
	for (size_t k = 0; k < n; k++) {
		std::vector<F> in(testN[k]);
		for (size_t i = 0; i < in.size(); i++) in[i] = i + 1;
		F out, expect;
		P::hash(out, in.data(), in.size());
		bool b;
		expect.setStr(&b, test[k], 16);
		CYBOZU_TEST_ASSERT(b);
		CYBOZU_TEST_EQUAL(out, expect);
	}
}

template<class F, class Param>
struct PoseidonT : Poseidon<F, Param> {
	typedef F F_;
};

CYBOZU_TEST_AUTO(testVector)
{
	testVectors<PoseidonT<mcl::Fr, poseidon_param::BnFr> >(poseidon_param::BnFr_testN, poseidon_param::BnFr_test, 6);
	testVectors<PoseidonT<mcl::Fp, poseidon_param::BnFp> >(poseidon_param::BnFp_testN, poseidon_param::BnFp_test, 6);
}

template<class P, class F>
void testProperty()
{
	// the length separates zero-padded inputs
	F a[2] = { 1, 0 };
	F h1, h2;
	P::hash(h1, a, 1);
	P::hash(h2, a, 2);
	CYBOZU_TEST_ASSERT(h1 != h2);
	// a full block and the next block
	F b[P::RATE + 1];
	for (size_t i = 0; i <= P::RATE; i++) b[i] = i + 1;
	P::hash(h1, b, P::RATE);
	P::hash(h2, b, P::RATE + 1);
	CYBOZU_TEST_ASSERT(h1 != h2);
	// sensitivity
	b[0] += 1;
	F h3;
	P::hash(h3, b, P::RATE);
	CYBOZU_TEST_ASSERT(h1 != h3);
	// the permutation is a bijection on a sample : permute(s) != permute(s') for s != s'
	F s1[P::T], s2[P::T];
	for (size_t i = 0; i < P::T; i++) { s1[i] = i; s2[i] = i; }
	s2[P::T - 1] += 1;
	P::permute(s1);
	P::permute(s2);
	bool same = true;
	for (size_t i = 0; i < P::T; i++) if (s1[i] != s2[i]) same = false;
	CYBOZU_TEST_ASSERT(!same);
	// the generic version with the native ops agrees with the native version
	PoseidonNativeOps<F> ops;
	F zero, len;
	zero.clear();
	len = P::RATE + 1;
	P::hash(ops, h3, b, P::RATE + 1, zero, len);
	P::hash(h2, b, P::RATE + 1);
	CYBOZU_TEST_EQUAL(h2, h3);
	len = 0;
	P::hash(ops, h3, b, 0, zero, len);
	P::hash(h2, b, 0);
	CYBOZU_TEST_EQUAL(h2, h3);
}

CYBOZU_TEST_AUTO(property)
{
	testProperty<PoseidonFr, mcl::Fr>();
	testProperty<PoseidonFp, mcl::Fp>();
}
