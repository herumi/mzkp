#pragma once
/**
	@file
	@brief gadgets for the Nova verifier circuit : Poseidon, points of the other curve, limbs of the other field, random oracle, (relaxed) R1CS instances
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mnova/cs.hpp>
#include <mnova/nifs.hpp>

namespace mnova {

/*
	Poseidon over the linear combinations : the linear layers are free and the S-box costs 3 constraints
*/
template<class F>
struct PoseidonCircuitOps {
	typedef Lin<F> Elem;
	ConstraintSystem<F>& cs;
	explicit PoseidonCircuitOps(ConstraintSystem<F>& _cs) : cs(_cs) {}
	void add(Elem& y, const Elem& x, const Elem& z) const { Elem t = x; t += z; y = t; }
	void addConst(Elem& y, const Elem& x, const F& c) const { Elem t = x; t += c; y = t; }
	void sbox(Elem& y, const Elem& x) const
	{
		Elem x2, x4;
		cs.sqr(x2, x);
		cs.sqr(x4, x2);
		cs.mul(y, x4, x);
	}
	void linear(Elem& y, const F *c, const Elem *x, size_t n) const
	{
		Elem t;
		for (size_t j = 0; j < n; j++) t.addMul(x[j], c[j]);
		y = t;
	}
};

template<class F>
struct PoseidonGadget {
	typedef typename PoseidonOf<F>::type P;
	// out = Poseidon hash of in[0..n) (the same as P::hash on the values)
	static void hash(ConstraintSystem<F>& cs, Lin<F>& out, const Lin<F> *in, size_t n)
	{
		PoseidonCircuitOps<F> ops(cs);
		Lin<F> zero, len;
		len.setConst(F(n));
		P::hash(ops, out, in, n, zero, len);
	}
	static void hash(ConstraintSystem<F>& cs, Lin<F>& out, const std::vector<Lin<F> >& in)
	{
		hash(cs, out, in.data(), in.size());
	}
};

/*
	points of the curve G (y^2 = x^3 + b, a = 0) whose coordinates are in the circuit field F = G::Fp
	A point is (x, y, inf) in affine coordinates. The point at infinity is (0, 0, 1).
	The formulas are those of Nova's AllocatedPoint : the incomplete addition for the scalar multiplication and the complete one otherwise.
*/
template<class G>
struct PointGadget {
	typedef typename G::Fp F;
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	struct Point {
		L x, y, inf;
	};
	static const F& getB() { return G::b_; }
	// (0, 0, 1)
	static void setInfinity(Point& P)
	{
		P.x.clear();
		P.y.clear();
		P.inf.setConst(F(1));
	}
	// a constant point
	static void setConst(Point& P, const G& v)
	{
		if (v.isZero()) {
			setInfinity(P);
			return;
		}
		G w(v);
		w.normalize();
		P.x.setConst(w.x);
		P.y.setConst(w.y);
		P.inf.clear();
	}
	// the point of the values (for the prover and tests)
	static void toNative(G& v, const Point& P)
	{
		if (!P.inf.value.isZero()) {
			v.clear();
			return;
		}
		bool b;
		v.set(&b, P.x.value, P.y.value, false);
		assert(b); (void)b;
	}
	/*
		allocate a witness point
		checkOnCurve : enforce y^2 = x^3 + b if not inf, and x = y = 0 if inf (7 constraints)
	*/
	static void alloc(CS& cs, Point& P, const G& v, bool checkOnCurve = true)
	{
		assert(G::a_.isZero());
		if (v.isZero()) {
			P.x = cs.allocLin(F(0));
			P.y = cs.allocLin(F(0));
			P.inf = cs.allocBit(true);
		} else {
			G w(v);
			w.normalize();
			P.x = cs.allocLin(w.x);
			P.y = cs.allocLin(w.y);
			P.inf = cs.allocBit(false);
		}
		if (checkOnCurve) assertOnCurve(cs, P);
	}
	static void assertOnCurve(CS& cs, const Point& P)
	{
		L x2, x3, y2;
		cs.sqr(x2, P.x);
		cs.mul(x3, x2, P.x);
		cs.sqr(y2, P.y);
		cs.enforce(CS::one() - P.inf, y2 - x3 - getB(), CS::zero());
		cs.enforce(P.inf, P.x, CS::zero());
		cs.enforce(P.inf, P.y, CS::zero());
	}
	static void neg(Point& R, const Point& P)
	{
		R.x = P.x;
		R.y = -P.y;
		R.inf = P.inf;
	}
	// R = cond ? A : B
	static void select(CS& cs, Point& R, const L& cond, const Point& A, const Point& B)
	{
		Point T;
		cs.select(T.x, cond, A.x, B.x);
		cs.select(T.y, cond, A.y, B.y);
		cs.select(T.inf, cond, A.inf, B.inf);
		R = T;
	}
	static void assertEqual(CS& cs, const Point& P, const Point& Q)
	{
		cs.assertEqual(P.x, Q.x);
		cs.assertEqual(P.y, Q.y);
		cs.assertEqual(P.inf, Q.inf);
	}
	/*
		incomplete addition : R = P + Q for P != +-Q, both not infinity (inf is not handled, R.inf = 0)
		lambda = (y2 - y1) / (x2 - x1), x3 = lambda^2 - x1 - x2, y3 = lambda (x1 - x3) - y1
		If x1 = x2 then lambda = 0 and the constraint requires y1 = y2 (satisfiable for the quiet (0, 0) representation of infinity).
		3 constraints
	*/
	static void addIncomplete(CS& cs, Point& R, const Point& P, const Point& Q)
	{
		L lambda, l2;
		cs.div(lambda, Q.y - P.y, Q.x - P.x);
		cs.sqr(l2, lambda);
		Point T;
		T.x = l2 - P.x - Q.x;
		cs.mul(T.y, lambda, P.x - T.x);
		T.y -= P.y;
		T.inf.clear();
		R = T;
	}
	/*
		doubling : lambda = 3 x^2 / (2 y), x3 = lambda^2 - 2 x, y3 = lambda (x - x3) - y
		R.inf = P.inf. (0, 0) is mapped to (0, 0) (quiet).
		4 constraints
	*/
	static void dbl(CS& cs, Point& R, const Point& P)
	{
		L x2, lambda, l2;
		cs.sqr(x2, P.x);
		cs.div(lambda, x2 * F(3), P.y * F(2));
		cs.sqr(l2, lambda);
		Point T;
		T.x = l2 - P.x * F(2);
		cs.mul(T.y, lambda, P.x - T.x);
		T.y -= P.y;
		T.inf = P.inf;
		R = T;
	}
	/*
		complete addition
		P inf -> Q, Q inf -> P, P = Q -> 2P, P = -Q -> inf, otherwise the incomplete addition
		about 26 constraints
	*/
	static void addComplete(CS& cs, Point& R, const Point& P, const Point& Q)
	{
		L eqX, eqY;
		cs.isEqual(eqX, P.x, Q.x);
		cs.isEqual(eqY, P.y, Q.y);
		// lambda = (y2 - y1) / den, den = (x1 == x2) ? 1 : x2 - x1
		L den, lambda, l2;
		cs.select(den, eqX, CS::one(), Q.x - P.x);
		cs.div(lambda, Q.y - P.y, den);
		cs.sqr(l2, lambda);
		Point A;
		A.x = l2 - P.x - Q.x;
		cs.mul(A.y, lambda, P.x - A.x);
		A.y -= P.y;
		A.inf.clear();
		Point D;
		dbl(cs, D, P);
		D.inf.clear();
		L isDbl;
		cs.andBit(isDbl, eqX, eqY);
		L isInf = eqX - isDbl; // eqX and not eqY
		Point INF;
		setInfinity(INF);
		Point T;
		select(cs, T, isDbl, D, A);
		select(cs, T, isInf, INF, T);
		select(cs, T, Q.inf, P, T);
		select(cs, T, P.inf, Q, T);
		R = T;
	}
	/*
		R = [k] P for k = sum_{i<n} 2^i bits[i] (bits are boolean)
		acc = P, acc = 2 acc (+ P if bits[i]) for i = n-1 ... 0 : acc = [2^n + k] P, then R = acc - [2^n] P.
		The incomplete formulas are safe because the multiples of P in the loop are [m] P for 1 <= m < 2^(n+1) (never infinity or +-P after the doubling) if P is not infinity and n + 1 < log2(order).
		If P is infinity then the quiet (0, 0) goes through the formulas and the result is selected to infinity.
		about 9 n + 4 n + 30 constraints
	*/
	static void scalarMul(CS& cs, Point& R, const Point& P, const L *bits, size_t n)
	{
		Point acc = P;
		for (size_t i = n; i > 0; ) {
			i--;
			Point D, T;
			dbl(cs, D, acc);
			addIncomplete(cs, T, D, P);
			cs.select(acc.x, bits[i], T.x, D.x);
			cs.select(acc.y, bits[i], T.y, D.y);
		}
		acc.inf.clear();
		// [2^n] P
		Point Q = P;
		for (size_t i = 0; i < n; i++) {
			dbl(cs, Q, Q);
		}
		Q.inf.clear();
		Point negQ;
		neg(negQ, Q);
		Point T;
		addComplete(cs, T, acc, negQ);
		Point INF;
		setInfinity(INF);
		select(cs, R, P.inf, INF, T);
	}
	static void scalarMul(CS& cs, Point& R, const Point& P, const std::vector<L>& bits)
	{
		scalarMul(cs, R, P, bits.data(), bits.size());
	}
	// (x, y, inf) for the random oracle
	static void absorb(std::vector<L>& v, const Point& P)
	{
		v.push_back(P.x);
		v.push_back(P.y);
		v.push_back(P.inf);
	}
};

/*
	an element of the other field S (the scalar field of the points) as N_LIMBS limbs of LIMB_BITS bits in the circuit field F
	The limbs are range checked when allocated. The value is not required to be less than the modulus of S (see foldMod).
*/
template<class F>
struct LimbsGadget {
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	static const size_t B = LIMB_BITS;
	struct Limbs {
		L l[N_LIMBS];
	};
	static void setZero(Limbs& x)
	{
		for (size_t i = 0; i < N_LIMBS; i++) x.l[i].clear();
	}
	// 2^(B i) as F
	static F pow2(size_t bits)
	{
		F t = 1;
		for (size_t i = 0; i < bits; i++) t += t;
		return t;
	}
	static void mpzToLE32(uint8_t buf[32], const mpz_class& v)
	{
		memset(buf, 0, 32);
		if (v.isZero()) return;
		assert(!mcl::gmp::isNegative(v));
		bool b;
		mcl::gmp::getArray(&b, buf, 32, v);
		assert(b); (void)b;
	}
	static void le32ToMpz(mpz_class& v, const uint8_t buf[32])
	{
		bool b;
		mcl::gmp::setArray(&b, v, buf, 32);
		assert(b); (void)b;
	}
	// allocate the limbs of the 32-byte little endian value with the range checks (N_LIMBS (B + 1) constraints)
	static void allocLE32(CS& cs, Limbs& x, const uint8_t le32[32])
	{
		for (size_t i = 0; i < N_LIMBS; i++) {
			F v;
			bool b;
			v.setArray(&b, le32 + i * (B / 8), B / 8);
			assert(b); (void)b;
			x.l[i] = cs.allocLin(v);
			cs.assertRange(x.l[i], B);
		}
	}
	template<class S>
	static void alloc(CS& cs, Limbs& x, const S& v)
	{
		uint8_t buf[32];
		local::toLE32(buf, v);
		allocLE32(cs, x, buf);
	}
	static void allocMpz(CS& cs, Limbs& x, const mpz_class& v)
	{
		uint8_t buf[32];
		mpzToLE32(buf, v);
		allocLE32(cs, x, buf);
	}
	// the limbs of the value of v (range checked) with the constraint sum 2^(B i) l[i] = v (N_LIMBS (B + 1) + 1 constraints)
	static void fromLin(CS& cs, Limbs& x, const L& v)
	{
		uint8_t buf[32];
		local::toLE32(buf, v.value);
		Limbs t;
		allocLE32(cs, t, buf);
		L sum;
		toLin(sum, t);
		cs.assertEqual(sum, v);
		x = t;
	}
	// the integer of the values of the limbs (each value must be less than 2^B)
	static void toMpz(mpz_class& v, const Limbs& x)
	{
		uint8_t buf[32];
		memset(buf, 0, 32);
		for (size_t i = 0; i < N_LIMBS; i++) {
			uint8_t t[32];
			local::toLE32(t, x.l[i].value);
			memcpy(buf + i * (B / 8), t, B / 8);
		}
		le32ToMpz(v, buf);
	}
	template<class S>
	static void toNative(S& v, const Limbs& x)
	{
		mpz_class t;
		toMpz(t, x);
		bool b;
		v.setMpz(&b, t);
		assert(b); (void)b;
	}
	// sum 2^(B i) l[i] (free)
	static void toLin(L& out, const Limbs& x)
	{
		L t;
		for (size_t i = 0; i < N_LIMBS; i++) t.addMul(x.l[i], pow2(B * i));
		out = t;
	}
	static void absorb(std::vector<L>& v, const Limbs& x)
	{
		for (size_t i = 0; i < N_LIMBS; i++) v.push_back(x.l[i]);
	}
	static void select(CS& cs, Limbs& out, const L& cond, const Limbs& a, const Limbs& b)
	{
		Limbs t;
		for (size_t i = 0; i < N_LIMBS; i++) cs.select(t.l[i], cond, a.l[i], b.l[i]);
		out = t;
	}
	static void assertEqual(CS& cs, const Limbs& a, const Limbs& b)
	{
		for (size_t i = 0; i < N_LIMBS; i++) cs.assertEqual(a.l[i], b.l[i]);
	}
	// bits[0..B) -> limb (free)
	static void limbFromBits(L& out, const L *bits)
	{
		CS::fromBits(out, bits, B);
	}
	/*
		Xnew = (X + r x) mod q
		rBits : CHALLENGE_BITS (= 2 B) boolean bits of r (little endian)
		q : the modulus of the other field
		X, x : limbs (values < 2^(N_LIMBS B))
		Let A = X + r x and Bv = Xnew + k q (k = A / q < 2^(CHALLENGE_BITS + 1)).
		The circuit checks A = Bv mod p (one multiplication in F) and A = Bv mod 2^(3B) (the three low limbs with carries).
		|A - Bv| < 2^385 < p 2^(3B), so A = Bv as integers.
		Xnew is range checked to be less than 2^(N_LIMBS B) but is not forced to be the canonical residue (an honest prover gives the canonical one, and a non-canonical one only changes the hash of the instance, which the native verifier recomputes canonically).
		about N_LIMBS (B + 1) + (CHALLENGE_BITS + 2) + 3 (B + 8) + 8 constraints
	*/
	static void foldMod(CS& cs, Limbs& Xnew, const Limbs& X, const Limbs& x, const L *rBits, const mpz_class& q)
	{
		assert(CHALLENGE_BITS == 2 * B);
		assert(N_LIMBS == 4);
		// native values
		mpz_class Xi, xi, ri, A, k, N;
		toMpz(Xi, X);
		toMpz(xi, x);
		{
			uint8_t buf[32];
			memset(buf, 0, 32);
			for (size_t i = 0; i < CHALLENGE_BITS; i++) {
				if (!rBits[i].value.isZero()) buf[i / 8] |= uint8_t(1 << (i % 8));
			}
			le32ToMpz(ri, buf);
		}
		A = Xi + ri * xi;
		mcl::gmp::divmod(k, N, A, q);
		// allocate Xnew (range checked) and k (as bits)
		Limbs Xn;
		allocMpz(cs, Xn, N);
		F kF;
		{
			bool b;
			kF.setMpz(&b, k);
			assert(b); (void)b;
		}
		L kLin = cs.allocLin(kF);
		std::vector<L> kBits;
		cs.toBits(kBits, kLin, CHALLENGE_BITS + 1);
		L k0, k1;
		limbFromBits(k0, &kBits[0]);
		limbFromBits(k1, &kBits[B]);
		const L& k2 = kBits[2 * B];
		L r0, r1, rLin;
		limbFromBits(r0, &rBits[0]);
		limbFromBits(r1, &rBits[B]);
		CS::fromBits(rLin, rBits, CHALLENGE_BITS);
		// q as limbs and mod p
		uint8_t qbuf[32];
		mpzToLE32(qbuf, q);
		F qL[N_LIMBS], qModP;
		for (size_t i = 0; i < N_LIMBS; i++) {
			bool b;
			qL[i].setArray(&b, qbuf + i * (B / 8), B / 8);
			assert(b); (void)b;
		}
		{
			mpz_class qq = q % F::getOp().mp;
			bool b;
			qModP.setMpz(&b, qq);
			assert(b); (void)b;
		}
		// check 1 : X + r x = Xnew + k q (mod p)
		{
			L XLin, xLin, NLin, t;
			toLin(XLin, X);
			toLin(xLin, x);
			toLin(NLin, Xn);
			cs.mul(t, rLin, xLin);
			cs.assertEqual(XLin + t, NLin + kLin * qModP);
		}
		// check 2 : the low 3 limbs with carries
		{
			L p00, p01, p10, p02, p11;
			cs.mul(p00, r0, x.l[0]);
			cs.mul(p01, r0, x.l[1]);
			cs.mul(p10, r1, x.l[0]);
			cs.mul(p02, r0, x.l[2]);
			cs.mul(p11, r1, x.l[1]);
			L lhs[3], rhs[3];
			lhs[0] = X.l[0] + p00;
			lhs[1] = X.l[1] + p01 + p10;
			lhs[2] = X.l[2] + p02 + p11;
			rhs[0] = Xn.l[0] + k0 * qL[0];
			rhs[1] = Xn.l[1] + k0 * qL[1] + k1 * qL[0];
			rhs[2] = Xn.l[2] + k0 * qL[2] + k1 * qL[1] + k2 * qL[0];
			// lhs[j] - rhs[j] + c[j] = c[j+1] 2^B, c[0] = 0, |c| < 2^OFF
			const size_t OFF = 69;
			const F off = pow2(OFF);
			const F b2 = pow2(B);
			L c = CS::zero();
			mpz_class cv = 0;
			for (size_t j = 0; j < 3; j++) {
				// native carry
				mpz_class lv, rv, d;
				linValueAsMpz(lv, lhs[j]);
				linValueAsMpz(rv, rhs[j]);
				d = lv - rv + cv;
				mpz_class cn, rem;
				mpz_class b2m = 1;
				b2m <<= B;
				mcl::gmp::divmod(cn, rem, d, b2m);
				// normalize to 0 <= rem < 2^B whatever the rounding of divmod for a negative d is
				while (mcl::gmp::isNegative(rem)) {
					rem += b2m;
					cn -= 1;
				}
				while (rem >= b2m) {
					rem -= b2m;
					cn += 1;
				}
				if (!rem.isZero()) cs.ok = false; // the honest values satisfy the congruence
				mpz_class shifted = cn;
				shifted += (mpz_class(1) << OFF);
				F cnF;
				bool b;
				cnF.setMpz(&b, shifted);
				assert(b); (void)b;
				L cShift = cs.allocLin(cnF);
				cs.assertRange(cShift, OFF + 1);
				L cNext = cShift - off;
				cs.assertEqual(lhs[j] + c, rhs[j] + cNext * b2);
				c = cNext;
				cv = cn;
			}
		}
		Xnew = Xn;
	}
private:
	// the value of a Lin as a non-negative integer (the values here are less than 2^131)
	static void linValueAsMpz(mpz_class& v, const L& x)
	{
		uint8_t buf[32];
		local::toLE32(buf, x.value);
		le32ToMpz(v, buf);
	}
};

/*
	random oracle in the circuit : the same absorption as RO<E> (nifs.hpp)
*/
template<class F>
struct ROGadget {
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	std::vector<L> v;
	void clear() { v.clear(); }
	void absorb(const L& x) { v.push_back(x); }
	template<class Point>
	void absorbPoint(const Point& P)
	{
		v.push_back(P.x);
		v.push_back(P.y);
		v.push_back(P.inf);
	}
	template<class Limbs>
	void absorbLimbs(const Limbs& x)
	{
		for (size_t i = 0; i < N_LIMBS; i++) v.push_back(x.l[i]);
	}
	void squeeze(CS& cs, L& h) const
	{
		PoseidonGadget<F>::hash(cs, h, v);
	}
	// the lowest CHALLENGE_BITS bits of the hash (strict decomposition)
	void squeezeChallenge(CS& cs, std::vector<L>& bits) const
	{
		L h;
		squeeze(cs, h);
		std::vector<L> all;
		cs.toBitsStrict(all, h);
		bits.assign(all.begin(), all.begin() + CHALLENGE_BITS);
	}
};

/*
	(relaxed) R1CS instances of the engine E in the circuit over E::Base
	numIO of the Nova augmented circuits is 2.
*/
template<class E>
struct InstanceGadget {
	typedef typename E::Base F;
	typedef typename E::Scalar S;
	typedef typename E::Point G;
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	typedef PointGadget<G> PG;
	typedef typename PG::Point Point;
	typedef LimbsGadget<F> LG;
	typedef typename LG::Limbs Limbs;
	static const size_t NUM_IO = 2;
	struct Relaxed {
		Point W, E_;
		L u;
		Limbs X[NUM_IO];
	};
	struct Strict {
		Point W;
		Limbs X[NUM_IO];
	};
	static const mpz_class& getQ() { return S::getOp().mp; }
	static void setDefault(Relaxed& U)
	{
		PG::setInfinity(U.W);
		PG::setInfinity(U.E_);
		U.u.clear();
		for (size_t i = 0; i < NUM_IO; i++) LG::setZero(U.X[i]);
	}
	static void alloc(CS& cs, Relaxed& R, const RelaxedR1CSInstance<E>& U)
	{
		assert(U.X.size() == NUM_IO);
		PG::alloc(cs, R.W, U.commW);
		PG::alloc(cs, R.E_, U.commE);
		F u;
		bool b = local::convertField(u, U.u);
		assert(b); (void)b;
		R.u = cs.allocLin(u);
		for (size_t i = 0; i < NUM_IO; i++) LG::alloc(cs, R.X[i], U.X[i]);
	}
	static void alloc(CS& cs, Strict& R, const R1CSInstance<E>& U)
	{
		assert(U.X.size() == NUM_IO);
		PG::alloc(cs, R.W, U.commW);
		for (size_t i = 0; i < NUM_IO; i++) LG::alloc(cs, R.X[i], U.X[i]);
	}
	static void toNative(RelaxedR1CSInstance<E>& U, const Relaxed& R)
	{
		PG::toNative(U.commW, R.W);
		PG::toNative(U.commE, R.E_);
		bool b = local::convertField(U.u, R.u.value);
		assert(b); (void)b;
		U.X.resize(NUM_IO);
		for (size_t i = 0; i < NUM_IO; i++) LG::toNative(U.X[i], R.X[i]);
	}
	static void absorb(ROGadget<F>& ro, const Relaxed& U)
	{
		ro.absorbPoint(U.W);
		ro.absorbPoint(U.E_);
		ro.absorb(U.u);
		for (size_t i = 0; i < NUM_IO; i++) ro.absorbLimbs(U.X[i]);
	}
	static void absorb(ROGadget<F>& ro, const Strict& U)
	{
		ro.absorbPoint(U.W);
		for (size_t i = 0; i < NUM_IO; i++) ro.absorbLimbs(U.X[i]);
	}
	static void select(CS& cs, Relaxed& out, const L& cond, const Relaxed& a, const Relaxed& b)
	{
		Relaxed t;
		PG::select(cs, t.W, cond, a.W, b.W);
		PG::select(cs, t.E_, cond, a.E_, b.E_);
		cs.select(t.u, cond, a.u, b.u);
		for (size_t i = 0; i < NUM_IO; i++) LG::select(cs, t.X[i], cond, a.X[i], b.X[i]);
		out = t;
	}
	/*
		out = fold(U, u) with the proof T and the challenge r (bits) : the circuit version of RelaxedR1CSInstance::fold
		W += r W2, E += r T, u += r, X += r X2 (mod q)
	*/
	static void fold(CS& cs, Relaxed& out, const Relaxed& U, const Strict& u, const Point& T, const std::vector<L>& rBits)
	{
		assert(rBits.size() == CHALLENGE_BITS);
		Relaxed t;
		Point rW, rT;
		PG::scalarMul(cs, rW, u.W, rBits);
		PG::addComplete(cs, t.W, U.W, rW);
		PG::scalarMul(cs, rT, T, rBits);
		PG::addComplete(cs, t.E_, U.E_, rT);
		L r;
		CS::fromBits(r, rBits.data(), CHALLENGE_BITS);
		t.u = U.u + r;
		for (size_t i = 0; i < NUM_IO; i++) {
			LG::foldMod(cs, t.X[i], U.X[i], u.X[i], rBits.data(), getQ());
		}
		out = t;
	}
	/*
		the challenge of NIFS : r = RO(ppDigest, U, u, T) (the same as NIFS<E>::computeChallenge)
	*/
	static void computeChallenge(CS& cs, std::vector<L>& rBits, const L& ppDigest, const Relaxed& U, const Strict& u, const Point& T)
	{
		ROGadget<F> ro;
		ro.absorb(ppDigest);
		absorb(ro, U);
		absorb(ro, u);
		ro.absorbPoint(T);
		ro.squeezeChallenge(cs, rBits);
	}
	// out = NIFS.V(ppDigest, U, u, T)
	static void nifsVerify(CS& cs, Relaxed& out, const L& ppDigest, const Relaxed& U, const Strict& u, const Point& T)
	{
		std::vector<L> rBits;
		computeChallenge(cs, rBits, ppDigest, U, u, T);
		fold(cs, out, U, u, T, rBits);
	}
};

} // mnova
