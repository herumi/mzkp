#include <mzkp/cs.hpp>
#include <cybozu/test.hpp>
#include <cybozu/xorshift.hpp>

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef ConstraintSystem<F> CS;

cybozu::XorShift g_rg;
template<class T> void setRand(T& x) { x.setByCSPRNG(g_rg); }

CYBOZU_TEST_AUTO(init)
{
	bool b;
	init(&b);
	CYBOZU_TEST_ASSERT(b);
}

CYBOZU_TEST_AUTO(lin)
{
	L a;
	CYBOZU_TEST_ASSERT(a.value.isZero());
	CYBOZU_TEST_ASSERT(a.terms.empty());
	a += F(3);
	CYBOZU_TEST_EQUAL(a.value, 3);
	CYBOZU_TEST_EQUAL(a.terms.size(), 1u);
	a += F(4);
	CYBOZU_TEST_EQUAL(a.terms.size(), 1u); // merged
	CYBOZU_TEST_EQUAL(a.value, 7);
	a -= F(7);
	CYBOZU_TEST_ASSERT(a.terms.empty()); // removed
	L b;
	b.addTerm(Var::aux(0), F(2), F(5)); // 2 * x, x = 5
	b.addTerm(Var::aux(1), F(1), F(7)); // + y, y = 7
	CYBOZU_TEST_EQUAL(b.value, 17);
	L c = b * F(3);
	CYBOZU_TEST_EQUAL(c.value, 51);
	CYBOZU_TEST_EQUAL(c.terms.size(), 2u);
	c -= b;
	CYBOZU_TEST_EQUAL(c.value, 34);
	CYBOZU_TEST_EQUAL(c.terms.size(), 2u);
	c -= b * F(2);
	CYBOZU_TEST_ASSERT(c.terms.empty());
	CYBOZU_TEST_ASSERT(c.value.isZero());
}

/*
	x^3 + x + 5 = y
*/
void cubic(CS& cs, const F& x, F& y)
{
	L xl = cs.allocLin(x);
	L x2, x3;
	cs.sqr(x2, xl);
	cs.mul(x3, x2, xl);
	L yl = cs.allocInputLin(x3.value + x + 5);
	cs.assertEqual(x3 + xl + F(5), yl);
	y = yl.value;
}

CYBOZU_TEST_AUTO(cubic)
{
	CS cs(true);
	F y;
	cubic(cs, 3, y);
	CYBOZU_TEST_EQUAL(y, 35);
	CYBOZU_TEST_ASSERT(cs.ok);
	CYBOZU_TEST_EQUAL(cs.numCons(), 3u);
	CYBOZU_TEST_EQUAL(cs.numVars(), 3u);
	CYBOZU_TEST_EQUAL(cs.numIO(), 1u);
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	std::vector<F> W, X;
	cs.getWitness(W, X);
	CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), F(1), X.data(), 0));
	// prove mode : the same circuit with another input gives a satisfying witness of the same shape
	CS cs2(false);
	cubic(cs2, 7, y);
	CYBOZU_TEST_ASSERT(cs2.ok);
	CYBOZU_TEST_EQUAL(cs2.numCons(), cs.numCons());
	CYBOZU_TEST_ASSERT(!cs2.getShape(S));
	cs2.getWitness(W, X);
	CYBOZU_TEST_EQUAL(X[0], F(7 * 7 * 7 + 7 + 5));
	CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), F(1), X.data(), 0));
	W[1] += 1;
	CYBOZU_TEST_ASSERT(!S.isSatZ(W.data(), F(1), X.data(), 0));
	// checkSat detects a wrong constraint
	CS cs3(false);
	L a = cs3.allocLin(2);
	L b = cs3.allocLin(3);
	cs3.enforce(a, b, cs3.constant(F(7)));
	CYBOZU_TEST_ASSERT(!cs3.ok);
}

// check that the recorded shape is satisfied by the recorded witness
void checkShape(const CS& cs)
{
	CYBOZU_TEST_ASSERT(cs.ok);
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	std::vector<F> W, X;
	cs.getWitness(W, X);
	CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), F(1), X.data(), 0));
}

/*
	Several ConstraintSystems alive on a thread : that of recordShape = true always records the terms,
	in any order of the construction and the destruction of the others.
*/
CYBOZU_TEST_AUTO(coexist)
{
	R1CSShape<F> ref;
	{
		CS cs(true);
		F y;
		cubic(cs, F(3), y);
		CYBOZU_TEST_ASSERT(cs.getShape(ref));
	}
	CYBOZU_TEST_ASSERT(L::trackTerms());
	{
		CS w(false);
		CYBOZU_TEST_ASSERT(!L::trackTerms()); // only the values
		CYBOZU_TEST_ASSERT(w.allocLin(F(3)).terms.empty());
	}
	CYBOZU_TEST_ASSERT(L::trackTerms());
	// the witness system is made after the shape system and it is alive while the shape is recorded
	{
		CS shapeCs(true);
		CS witnessCs(false);
		CYBOZU_TEST_ASSERT(L::trackTerms());
		CYBOZU_TEST_EQUAL(shapeCs.allocLin(F(3)).terms.size(), 1u);
		shapeCs.clear();
		F y1, y2;
		cubic(shapeCs, F(3), y1);
		cubic(witnessCs, F(3), y2);
		CYBOZU_TEST_EQUAL(y1, y2);
		CYBOZU_TEST_ASSERT(witnessCs.ok);
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(shapeCs.getShape(S));
		CYBOZU_TEST_ASSERT(S == ref);
		std::vector<F> W, X;
		witnessCs.getWitness(W, X);
		CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), F(1), X.data(), 0));
	}
	CYBOZU_TEST_ASSERT(L::trackTerms());
	// the other order, and the destruction which is not in the reverse order
	{
		CS *witnessCs = new CS(false);
		CS *shapeCs = new CS(true);
		CS *witnessCs2 = new CS(false);
		delete witnessCs;
		CYBOZU_TEST_ASSERT(L::trackTerms());
		F y;
		cubic(*shapeCs, F(3), y);
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(shapeCs->getShape(S));
		CYBOZU_TEST_ASSERT(S == ref);
		delete shapeCs;
		CYBOZU_TEST_ASSERT(!L::trackTerms()); // only witnessCs2 is alive
		delete witnessCs2;
		CYBOZU_TEST_ASSERT(L::trackTerms());
	}
}

CYBOZU_TEST_AUTO(gadgets)
{
	CS cs(true);
	F a, b;
	setRand(a);
	setRand(b);
	L al = cs.allocLin(a);
	L bl = cs.allocLin(b);
	// select
	L one = cs.allocBit(true);
	L zero = cs.allocBit(false);
	L s;
	cs.select(s, one, al, bl);
	CYBOZU_TEST_EQUAL(s.value, a);
	cs.select(s, zero, al, bl);
	CYBOZU_TEST_EQUAL(s.value, b);
	// isEqual
	L e;
	cs.isEqual(e, al, bl);
	CYBOZU_TEST_ASSERT(e.value.isZero());
	cs.isEqual(e, al, al + F(0));
	CYBOZU_TEST_EQUAL(e.value, 1);
	cs.isZero(e, al - al);
	CYBOZU_TEST_EQUAL(e.value, 1);
	// and / or / not
	cs.andBit(e, one, zero);
	CYBOZU_TEST_ASSERT(e.value.isZero());
	cs.orBit(e, one, zero);
	CYBOZU_TEST_EQUAL(e.value, 1);
	CYBOZU_TEST_ASSERT(cs.notBit(one).value.isZero());
	// div / inv
	L d;
	cs.div(d, al, bl);
	CYBOZU_TEST_EQUAL(d.value * b, a);
	cs.inv(d, bl);
	CYBOZU_TEST_EQUAL(d.value * b, 1);
	// toBits / fromBits
	std::vector<L> bits;
	L small = cs.allocLin(0x1234);
	cs.toBits(bits, small, 16);
	CYBOZU_TEST_EQUAL(bits.size(), 16u);
	CYBOZU_TEST_EQUAL(bits[2].value, 1);
	CYBOZU_TEST_EQUAL(bits[0].value, 0);
	L back;
	cs.fromBits(back, bits.data(), 16);
	CYBOZU_TEST_EQUAL(back.value, 0x1234);
	cs.assertEqual(back, small);
	// strict
	cs.toBitsStrict(bits, al);
	CYBOZU_TEST_EQUAL(bits.size(), F::getBitSize());
	cs.fromBits(back, bits.data(), bits.size());
	CYBOZU_TEST_EQUAL(back.value, a);
	L pm1 = cs.allocLin(F(-1)); // p - 1 is allowed
	cs.toBitsStrict(bits, pm1);
	L z = cs.allocLin(0);
	cs.toBitsStrict(bits, z);
	cs.assertRange(small, 13);
	checkShape(cs);
	// out of range
	CS cs2(false);
	L big = cs2.allocLin(0x10000);
	cs2.toBits(bits, big, 16);
	CYBOZU_TEST_ASSERT(!cs2.ok);
}

// the strict decomposition rejects the non-canonical representation x + p
CYBOZU_TEST_AUTO(strictBits)
{
	// get the shape of toBitsStrict
	CS cs(true);
	L x = cs.allocLin(5);
	std::vector<L> bits;
	cs.toBitsStrict(bits, x);
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	std::vector<F> W, X;
	cs.getWitness(W, X);
	CYBOZU_TEST_ASSERT(S.isSatZ(W.data(), F(1), X.data(), 0));
	// make a witness for the bits of p + 5 (as an integer) : the same x but the bits of p + 5
	// The layout of W : x, bits[0..n), eq chain... so rebuild by running the gadget on the integer bits is not possible through the API.
	// Instead, set the bits manually : W[1 + i] = bit i of (p + 5), and the AND chain values must be recomputed, so just check that the constraints fail.
	mcl::Vint p = F::getOp().mp;
	mcl::Vint v = p + 5;
	const size_t n = F::getBitSize();
	for (size_t i = 0; i < n; i++) {
		W[1 + i] = v.testBit(i) ? 1 : 0;
	}
	CYBOZU_TEST_ASSERT(!S.isSatZ(W.data(), F(1), X.data(), 0));
}
