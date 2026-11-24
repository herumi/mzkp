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
	/*
		R = [2 k1 + 1] Q + [2 k2 + 1] phi(Q) for k1 = sum_{i<n} 2^i bits[i], k2 = sum_{i<n} 2^i bits[n + i] (2 n boolean bits) and phi(x, y) = (beta x, y)
		= [r] Q for the folding scalar r = (2 k1 + 1) + lambda (2 k2 + 1) of local::challengeToGLVScalar (phi = [lambda], n = CHALLENGE_BIT / 2)
		Straus with the digits d1_i = 2 bits[i] - 1, d2_i = 2 bits[n + i] - 1 in {-1, 1} :
		acc = S = Q + phi(Q), then acc = 2 acc + T_i for i = n-1 ... 0 where T_i = d1_i Q + d2_i phi(Q) in {+-S, +-M} (M = Q - phi(Q)) :
		T_i.x = (d1_i == d2_i) ? S.x : M.x, T_i.y = d1_i ((d1_i == d2_i) ? S.y : M.y)
		After the step i, acc = [a] Q + [b] phi(Q) with a = 2^(n-i) + sum_{j>=i} 2^(j-i) d1_j (odd, 0 < a < 2^(n-i+1)) and the same b,
		so the doubled acc has even coefficients and is never +-T_i, and no intermediate value is infinity because [a] Q + [b] phi(Q) = 0 needs
		a + b lambda = 0 mod the order, impossible for 0 < a, b < 2^(n+1) (the nonzero lattice vectors have |a| or |b| >= 2^127 for BN254 / Grumpkin).
		So the incomplete formulas are safe for Q not infinity (Q = +-phi(Q) also needs Q = 0). The quiet (0, 0) of Q infinity goes through
		the formulas and the result is selected to infinity.
		andBits[i] = bits[i] bits[n + i] if given (shared by the two scalar multiplications of the EC circuit), otherwise computed here.
		10 n + 9 constraints (+ n for andBits)
	*/
	static void scalarMulGLV(CS& cs, Point& R, const Point& Q, const L *bits, size_t n, const F& beta, const L *andBits = 0)
	{
		Point phiQ;
		phiQ.x = Q.x * beta;
		phiQ.y = Q.y;
		phiQ.inf = Q.inf;
		Point S, M, negPhiQ;
		addIncomplete(cs, S, Q, phiQ);
		neg(negPhiQ, phiQ);
		addIncomplete(cs, M, Q, negPhiQ);
		Point acc = S;
		for (size_t i = n; i > 0; ) {
			i--;
			const L& b1 = bits[i];
			const L& b2 = bits[n + i];
			L t;
			if (andBits) {
				t = andBits[i];
			} else {
				cs.mul(t, b1, b2);
			}
			// eq = (b1 == b2) = 1 - b1 - b2 + 2 b1 b2, d1 = 2 b1 - 1
			L eq = CS::one() - b1 - b2 + t * F(2);
			L d1 = b1 * F(2) - CS::one();
			Point T;
			cs.select(T.x, eq, S.x, M.x);
			L y;
			cs.select(y, eq, S.y, M.y);
			cs.mul(T.y, d1, y);
			T.inf.clear();
			Point D;
			dbl(cs, D, acc);
			addIncomplete(cs, acc, D, T);
		}
		acc.inf.clear();
		Point INF;
		setInfinity(INF);
		select(cs, R, Q.inf, INF, acc);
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
	an element of the other field S (the scalar field of the points) in the circuit field F
	Two representations :
	- Limbs : N_LIMBS limbs of LIMB_BIT bits (range checked when allocated). Used for the values multiplied by the challenge in foldMod.
	- Chunks : N_CHUNKS chunks of CHUNK_BIT bits (the lowest first). Used for the running values (hashed and folded) ; the chunks are the elements absorbed by the random oracle.
	The value is not required to be less than the modulus of S (see foldMod).
*/
template<class F>
struct LimbsGadget {
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	static constexpr size_t B = LIMB_BIT;
	static constexpr size_t CB = CHUNK_BIT;
	struct Limbs {
		L l[N_LIMBS];
	};
	struct Chunks {
		L c[N_CHUNKS];
	};
	static void setZero(Limbs& x)
	{
		for (size_t i = 0; i < N_LIMBS; i++) x.l[i].clear();
	}
	static void setZero(Chunks& x)
	{
		for (size_t i = 0; i < N_CHUNKS; i++) x.c[i].clear();
	}
	// 2^bits as F
	static F pow2(size_t bits)
	{
		F t = 1;
		for (size_t i = 0; i < bits; i++) t += t;
		return t;
	}
	static void leToVint(mcl::Vint& v, const uint8_t buf[FIELD_BYTE])
	{
		bool b;
		v.setArray(&b, buf, FIELD_BYTE);
		assert(b); (void)b;
	}
	static void setLE(F& v, const uint8_t *buf, size_t n)
	{
		bool b;
		v.setArray(&b, buf, n);
		assert(b); (void)b;
	}
	// allocate the limbs of the little endian value of FIELD_BYTE bytes with the range checks (N_LIMBS (B + 1) constraints)
	static void allocLE(CS& cs, Limbs& x, const uint8_t le[FIELD_BYTE])
	{
		for (size_t i = 0; i < N_LIMBS; i++) {
			F v;
			setLE(v, le + i * (B / 8), B / 8);
			x.l[i] = cs.allocLin(v);
			cs.assertRange(x.l[i], B);
		}
	}
	template<class S>
	static void alloc(CS& cs, Limbs& x, const S& v)
	{
		uint8_t buf[FIELD_BYTE];
		local::toLE(buf, v);
		allocLE(cs, x, buf);
	}
	static void allocVint(CS& cs, Limbs& x, const mcl::Vint& v)
	{
		uint8_t buf[FIELD_BYTE];
		local::vintToLE(buf, v);
		allocLE(cs, x, buf);
	}
	/*
		allocate the chunks of the little endian value of FIELD_BYTE bytes
		rangeCheck = false : the chunks are not range checked (for the values bound by a hash to range checked ones)
		N_CHUNKS (CB + 1) constraints if rangeCheck
	*/
	static void allocChunksLE(CS& cs, Chunks& x, const uint8_t le[FIELD_BYTE], bool rangeCheck)
	{
		for (size_t i = 0; i < N_CHUNKS; i++) {
			F v;
			setLE(v, le + i * (CB / 8), CB / 8);
			x.c[i] = cs.allocLin(v);
			if (rangeCheck) cs.assertRange(x.c[i], CB);
		}
	}
	template<class S>
	static void allocChunks(CS& cs, Chunks& x, const S& v, bool rangeCheck)
	{
		uint8_t buf[FIELD_BYTE];
		local::toLE(buf, v);
		allocChunksLE(cs, x, buf, rangeCheck);
	}
	static void allocChunksVint(CS& cs, Chunks& x, const mcl::Vint& v, bool rangeCheck)
	{
		uint8_t buf[FIELD_BYTE];
		local::vintToLE(buf, v);
		allocChunksLE(cs, x, buf, rangeCheck);
	}
	// the limbs of the value of v (range checked) with the constraint sum 2^(B i) l[i] = v (N_LIMBS (B + 1) + 1 constraints)
	static void fromLin(CS& cs, Limbs& x, const L& v)
	{
		uint8_t buf[FIELD_BYTE];
		local::toLE(buf, v.value);
		Limbs t;
		allocLE(cs, t, buf);
		L sum;
		toLin(sum, t);
		cs.assertEqual(sum, v);
		x = t;
	}
	// chunks -> limbs (range checked, N_LIMBS (B + 1) + N_CHUNKS constraints)
	static void limbsFromChunks(CS& cs, Limbs& x, const Chunks& c)
	{
		uint8_t buf[FIELD_BYTE];
		toLE(buf, c);
		Limbs t;
		allocLE(cs, t, buf);
		const size_t K = N_LIMBS / N_CHUNKS; // limbs per chunk
		for (size_t i = 0; i < N_CHUNKS; i++) {
			L sum;
			for (size_t j = 0; j < K; j++) sum.addMul(t.l[i * K + j], pow2(B * j));
			cs.assertEqual(sum, c.c[i]);
		}
		x = t;
	}
	// limbs -> chunks (free)
	static void toChunks(Chunks& c, const Limbs& x)
	{
		const size_t K = N_LIMBS / N_CHUNKS;
		for (size_t i = 0; i < N_CHUNKS; i++) {
			L t;
			for (size_t j = 0; j < K; j++) t.addMul(x.l[i * K + j], pow2(B * j));
			c.c[i] = t;
		}
	}
	// the little endian of the values (each limb value must be less than 2^B)
	static void toLE(uint8_t buf[FIELD_BYTE], const Limbs& x)
	{
		memset(buf, 0, FIELD_BYTE);
		for (size_t i = 0; i < N_LIMBS; i++) {
			uint8_t t[FIELD_BYTE];
			local::toLE(t, x.l[i].value);
			memcpy(buf + i * (B / 8), t, B / 8);
		}
	}
	static void toLE(uint8_t buf[FIELD_BYTE], const Chunks& x)
	{
		memset(buf, 0, FIELD_BYTE);
		for (size_t i = 0; i < N_CHUNKS; i++) {
			uint8_t t[FIELD_BYTE];
			local::toLE(t, x.c[i].value);
			memcpy(buf + i * (CB / 8), t, CB / 8);
		}
	}
	// the integer of the values of the limbs (each value must be less than 2^B)
	static void toVint(mcl::Vint& v, const Limbs& x)
	{
		uint8_t buf[FIELD_BYTE];
		toLE(buf, x);
		leToVint(v, buf);
	}
	static void toVint(mcl::Vint& v, const Chunks& x)
	{
		uint8_t buf[FIELD_BYTE];
		toLE(buf, x);
		leToVint(v, buf);
	}
	template<class S, class T>
	static void toNative(S& v, const T& x)
	{
		uint8_t buf[FIELD_BYTE];
		toLE(buf, x);
		bool b;
		v.setArray(&b, buf, FIELD_BYTE);
		assert(b); (void)b;
	}
	// sum 2^(B i) l[i] (free)
	static void toLin(L& out, const Limbs& x)
	{
		L t;
		for (size_t i = 0; i < N_LIMBS; i++) t.addMul(x.l[i], pow2(B * i));
		out = t;
	}
	static void toLin(L& out, const Chunks& x)
	{
		L t;
		for (size_t i = 0; i < N_CHUNKS; i++) t.addMul(x.c[i], pow2(CB * i));
		out = t;
	}
	static void select(CS& cs, Limbs& out, const L& cond, const Limbs& a, const Limbs& b)
	{
		Limbs t;
		for (size_t i = 0; i < N_LIMBS; i++) cs.select(t.l[i], cond, a.l[i], b.l[i]);
		out = t;
	}
	static void select(CS& cs, Chunks& out, const L& cond, const Chunks& a, const Chunks& b)
	{
		Chunks t;
		for (size_t i = 0; i < N_CHUNKS; i++) cs.select(t.c[i], cond, a.c[i], b.c[i]);
		out = t;
	}
	static void assertEqual(CS& cs, const Limbs& a, const Limbs& b)
	{
		for (size_t i = 0; i < N_LIMBS; i++) cs.assertEqual(a.l[i], b.l[i]);
	}
	static void assertEqual(CS& cs, const Chunks& a, const Chunks& b)
	{
		for (size_t i = 0; i < N_CHUNKS; i++) cs.assertEqual(a.c[i], b.c[i]);
	}
	// bits[0..B) -> limb (free)
	static void limbFromBits(L& out, const L *bits)
	{
		CS::fromBits(out, bits, B);
	}
	// the limbs of the challenge (r0, r1, 0, 0) (free)
	static void limbsFromChallenge(Limbs& out, const L *rBits)
	{
		assert(CHALLENGE_BIT == 2 * B);
		limbFromBits(out.l[0], &rBits[0]);
		limbFromBits(out.l[1], &rBits[B]);
		for (size_t i = 2; i < N_LIMBS; i++) out.l[i].clear();
	}
	/*
		Xnew = (X + r x) mod q
		rBits : CHALLENGE_BIT (= 2 B) boolean bits of r (little endian)
		q : the modulus of the other field
		X : chunks (values < 2^CB each, bound by a hash to range checked ones), x : limbs (values < 2^B each)
		Let A = X + r x and Bv = Xnew + k q (k = A / q < 2^(CHALLENGE_BIT + 3)) and W = 2^(B N_LIMBS) (2^256 or 2^384).
		The circuit checks A = Bv mod p (one multiplication in F) and A = Bv mod W (the N_CHUNKS chunk positions with carries).
		|A - Bv| < 2^(CHALLENGE_BIT + 1) W < p W, so A = Bv as integers.
		Xnew is range checked to be less than W but is not forced to be the canonical residue (an honest prover gives the canonical one, and a non-canonical one only changes the hash of the instance, which the native verifier recomputes canonically).
		about N_CHUNKS (CB + 1) + (CHALLENGE_BIT + 4) + N_CHUNKS (CB + 10) + 2 N_LIMBS + 2 constraints
	*/
	static void foldMod(CS& cs, Chunks& Xnew, const Chunks& X, const Limbs& x, const L *rBits, const mcl::Vint& q)
	{
		assert(CHALLENGE_BIT == 2 * B);
		assert(N_LIMBS == 2 * N_CHUNKS);
		assert(CB == 2 * B);
		// native values
		mcl::Vint Xi, xi, ri, A, k, N;
		toVint(Xi, X);
		toVint(xi, x);
		{
			uint8_t buf[FIELD_BYTE];
			memset(buf, 0, FIELD_BYTE);
			for (size_t i = 0; i < CHALLENGE_BIT; i++) {
				if (!rBits[i].value.isZero()) buf[i / 8] |= uint8_t(1 << (i % 8));
			}
			leToVint(ri, buf);
		}
		A = Xi + ri * xi;
		mcl::Vint::divMod(&k, N, A, q);
		// allocate Xnew (range checked) and k (as bits)
		Chunks Xn;
		allocChunksVint(cs, Xn, N, true);
		const size_t K_BIT = CHALLENGE_BIT + 3;
		F kF;
		{
			bool b;
			kF.setMpz(&b, k);
			assert(b); (void)b;
		}
		L kLin = cs.allocLin(kF);
		std::vector<L> kBits;
		cs.toBits(kBits, kLin, K_BIT);
		// r = (r0, r1) and k = (k0, k1, k2) as limbs (k2 has K_BIT - 2 B bits)
		const size_t RN = 2;
		const size_t KN = 3;
		L rL[RN], kL[KN], rLin;
		limbFromBits(kL[0], &kBits[0]);
		limbFromBits(kL[1], &kBits[B]);
		CS::fromBits(kL[2], &kBits[2 * B], K_BIT - 2 * B);
		limbFromBits(rL[0], &rBits[0]);
		limbFromBits(rL[1], &rBits[B]);
		CS::fromBits(rLin, rBits, CHALLENGE_BIT);
		// q as limbs and mod p
		uint8_t qbuf[FIELD_BYTE];
		local::vintToLE(qbuf, q);
		F qL[N_LIMBS], qModP;
		for (size_t i = 0; i < N_LIMBS; i++) setLE(qL[i], qbuf + i * (B / 8), B / 8);
		{
			mcl::Vint qq = q % F::getOp().mp;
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
		// check 2 : mod W by the N_CHUNKS chunk positions with carries
		{
			// r_i x_j at the position B (i + j) for i + j < N_LIMBS
			L p[RN][N_LIMBS];
			for (size_t i = 0; i < RN; i++) {
				for (size_t j = 0; j + i < N_LIMBS; j++) cs.mul(p[i][j], rL[i], x.l[j]);
			}
			const F b64 = pow2(B);
			/*
				the chunk j has the limb positions 2 j and 2 j + 1 :
				lhs[j] = X_j + sum_{i + m = 2 j} r_i x_m + 2^B sum_{i + m = 2 j + 1} r_i x_m
				rhs[j] = Xnew_j + sum_{i + m = 2 j} k_i q_m + 2^B sum_{i + m = 2 j + 1} k_i q_m
				(each side is less than 2^(CB + B + 3), so the carries are less than 2^(B + 3))
			*/
			L lhs[N_CHUNKS], rhs[N_CHUNKS];
			for (size_t j = 0; j < N_CHUNKS; j++) {
				lhs[j] = X.c[j];
				rhs[j] = Xn.c[j];
				for (size_t h = 0; h < 2; h++) {
					const size_t pos = 2 * j + h;
					L sl, sr;
					for (size_t i = RN; i > 0; ) {
						i--;
						if (i <= pos && pos - i < N_LIMBS) sl = sl + p[i][pos - i];
					}
					for (size_t i = KN; i > 0; ) {
						i--;
						if (i <= pos && pos - i < N_LIMBS) sr = sr + kL[i] * qL[pos - i];
					}
					if (h == 0) {
						lhs[j] = lhs[j] + sl;
						rhs[j] = rhs[j] + sr;
					} else {
						lhs[j] = lhs[j] + sl * b64;
						rhs[j] = rhs[j] + sr * b64;
					}
				}
			}
			// lhs[j] - rhs[j] + c[j] = c[j+1] 2^CB, c[0] = 0, |c| < 2^OFF
			const size_t OFF = 70;
			const F off = pow2(OFF);
			const F bCB = pow2(CB);
			L c = CS::zero();
			mcl::Vint cv = 0;
			for (size_t j = 0; j < N_CHUNKS; j++) {
				// native carry
				mcl::Vint lv, rv, d;
				linValueAsVint(lv, lhs[j]);
				linValueAsVint(rv, rhs[j]);
				d = lv - rv + cv;
				mcl::Vint cn, rem;
				mcl::Vint bm = 1;
				bm <<= CB;
				mcl::Vint::divMod(&cn, rem, d, bm);
				// normalize to 0 <= rem < 2^CB whatever the rounding of divMod for a negative d is
				while (rem.isNegative()) {
					rem += bm;
					cn -= 1;
				}
				while (rem >= bm) {
					rem -= bm;
					cn += 1;
				}
				if (!rem.isZero()) cs.ok = false; // the honest values satisfy the congruence
				mcl::Vint shifted = cn;
				shifted += (mcl::Vint(1) << OFF);
				F cnF;
				bool b;
				cnF.setMpz(&b, shifted);
				assert(b); (void)b;
				L cShift = cs.allocLin(cnF);
				cs.assertRange(cShift, OFF + 1);
				L cNext = cShift - off;
				cs.assertEqual(lhs[j] + c, rhs[j] + cNext * bCB);
				c = cNext;
				cv = cn;
			}
		}
		Xnew = Xn;
	}
private:
	// the value of a Lin as a non-negative integer (the values here are less than 2^200)
	static void linValueAsVint(mcl::Vint& v, const L& x)
	{
		uint8_t buf[FIELD_BYTE];
		local::toLE(buf, x.value);
		leToVint(v, buf);
	}
};

/*
	random oracle in the circuit : the same absorption as RO<E> / ROScalar<E> (nifs.hpp)
*/
template<class F>
struct ROGadget {
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	typedef LimbsGadget<F> LG;
	std::vector<L> v;
	void clear() { v.clear(); }
	void absorb(const L& x) { v.push_back(x); }
	// a point whose coordinates are in F : (x, y, inf)
	template<class Point>
	void absorbPoint(const Point& P)
	{
		v.push_back(P.x);
		v.push_back(P.y);
		v.push_back(P.inf);
	}
	// a value of the other field : the chunks
	void absorbChunks(const typename LG::Chunks& x)
	{
		for (size_t i = 0; i < N_CHUNKS; i++) v.push_back(x.c[i]);
	}
	void absorbLimbs(const typename LG::Limbs& x)
	{
		typename LG::Chunks c;
		LG::toChunks(c, x);
		absorbChunks(c);
	}
	void squeeze(CS& cs, L& h) const
	{
		PoseidonGadget<F>::hash(cs, h, v);
	}
	// the lowest CHALLENGE_BIT bits of the hash (strict decomposition)
	void squeezeChallenge(CS& cs, std::vector<L>& bits) const
	{
		L h;
		squeeze(cs, h);
		std::vector<L> all;
		cs.toBitsStrict(all, h);
		bits.assign(all.begin(), all.begin() + CHALLENGE_BIT);
	}
};

/*
	(relaxed) R1CS instances of the engine E in the circuit over E::Base (the commitments are native points, u and X are values of E::Scalar)
	The running instance (Relaxed) holds X as chunks, the strict instance holds X as limbs.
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
	typedef typename LG::Chunks Chunks;
	struct Relaxed {
		Point W, E_;
		L u;
		std::vector<Chunks> X;
	};
	struct Strict {
		Point W;
		std::vector<Limbs> X;
	};
	static const mcl::Vint& getQ() { return S::getOp().mp; }
	static void setDefault(Relaxed& U, size_t numIO)
	{
		PG::setInfinity(U.W);
		PG::setInfinity(U.E_);
		U.u.clear();
		U.X.resize(numIO);
		for (size_t i = 0; i < numIO; i++) LG::setZero(U.X[i]);
	}
	/*
		rangeCheck = false : the chunks of X are not range checked (the instance is bound by a hash to one made of range checked values)
	*/
	static void alloc(CS& cs, Relaxed& R, const RelaxedR1CSInstance<E>& U, bool rangeCheck = true)
	{
		PG::alloc(cs, R.W, U.commW);
		PG::alloc(cs, R.E_, U.commE);
		F u;
		bool b = local::convertField(u, U.u);
		assert(b); (void)b;
		R.u = cs.allocLin(u);
		R.X.resize(U.X.size());
		for (size_t i = 0; i < U.X.size(); i++) LG::allocChunks(cs, R.X[i], U.X[i], rangeCheck);
	}
	static void alloc(CS& cs, Strict& R, const R1CSInstance<E>& U)
	{
		PG::alloc(cs, R.W, U.commW);
		R.X.resize(U.X.size());
		for (size_t i = 0; i < U.X.size(); i++) LG::alloc(cs, R.X[i], U.X[i]);
	}
	static void toNative(RelaxedR1CSInstance<E>& U, const Relaxed& R)
	{
		PG::toNative(U.commW, R.W);
		PG::toNative(U.commE, R.E_);
		bool b = local::convertField(U.u, R.u.value);
		assert(b); (void)b;
		U.X.resize(R.X.size());
		for (size_t i = 0; i < R.X.size(); i++) LG::toNative(U.X[i], R.X[i]);
	}
	static void toNative(R1CSInstance<E>& U, const Strict& R)
	{
		PG::toNative(U.commW, R.W);
		U.X.resize(R.X.size());
		for (size_t i = 0; i < R.X.size(); i++) LG::toNative(U.X[i], R.X[i]);
	}
	static void absorb(ROGadget<F>& ro, const Relaxed& U)
	{
		ro.absorbPoint(U.W);
		ro.absorbPoint(U.E_);
		ro.absorb(U.u);
		for (size_t i = 0; i < U.X.size(); i++) ro.absorbChunks(U.X[i]);
	}
	static void absorb(ROGadget<F>& ro, const Strict& U)
	{
		ro.absorbPoint(U.W);
		for (size_t i = 0; i < U.X.size(); i++) ro.absorbLimbs(U.X[i]);
	}
	static void select(CS& cs, Relaxed& out, const L& cond, const Relaxed& a, const Relaxed& b)
	{
		assert(a.X.size() == b.X.size());
		Relaxed t;
		PG::select(cs, t.W, cond, a.W, b.W);
		PG::select(cs, t.E_, cond, a.E_, b.E_);
		cs.select(t.u, cond, a.u, b.u);
		t.X.resize(a.X.size());
		for (size_t i = 0; i < a.X.size(); i++) LG::select(cs, t.X[i], cond, a.X[i], b.X[i]);
		out = t;
	}
	/*
		out = fold(U, u) with the proof T and the challenge r (bits) : the circuit version of RelaxedR1CSInstance::fold
		W += r W2, E += r T, u += r, X += r X2 (mod q)
	*/
	static void fold(CS& cs, Relaxed& out, const Relaxed& U, const Strict& u, const Point& T, const std::vector<L>& rBits)
	{
		assert(rBits.size() == CHALLENGE_BIT);
		assert(U.X.size() == u.X.size());
		Relaxed t;
		Point rW, rT;
		PG::scalarMul(cs, rW, u.W, rBits);
		PG::addComplete(cs, t.W, U.W, rW);
		PG::scalarMul(cs, rT, T, rBits);
		PG::addComplete(cs, t.E_, U.E_, rT);
		L r;
		CS::fromBits(r, rBits.data(), CHALLENGE_BIT);
		t.u = U.u + r;
		t.X.resize(U.X.size());
		for (size_t i = 0; i < U.X.size(); i++) {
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

/*
	(relaxed) R1CS instances of the engine E in the circuit over E::Scalar (CycleFold) :
	u and X are native, the commitments are points of E whose coordinates are in E::Base (foreign) and are held as chunks or limbs.
	The random oracle is ROScalar<E>. The point operations of the folding (W + r W2, E + r T) are not done here ; they are delegated to the circuit of the other curve.
*/
template<class E>
struct ScalarInstanceGadget {
	typedef typename E::Scalar F;
	typedef typename E::Base B;
	typedef typename E::Point G;
	typedef Lin<F> L;
	typedef ConstraintSystem<F> CS;
	typedef LimbsGadget<F> LG;
	typedef typename LG::Limbs Limbs;
	typedef typename LG::Chunks Chunks;
	// a foreign point as chunks (the point at infinity is (0, 0))
	struct PointC {
		Chunks x, y;
	};
	// a foreign point as limbs
	struct PointL {
		Limbs x, y;
	};
	struct Relaxed {
		PointC W, E_;
		L u;
		std::vector<L> X;
	};
	struct Strict {
		PointL W;
		std::vector<L> X;
	};
	static void setZero(PointC& P)
	{
		LG::setZero(P.x);
		LG::setZero(P.y);
	}
	static void setDefault(Relaxed& U, size_t numIO)
	{
		setZero(U.W);
		setZero(U.E_);
		U.u.clear();
		U.X.resize(numIO);
		for (size_t i = 0; i < numIO; i++) U.X[i].clear();
	}
	static void allocPoint(CS& cs, PointC& P, const G& v, bool rangeCheck)
	{
		F c[2 * N_CHUNKS];
		local::pointToChunks(c, v); // the chunks (< 2^CB) as elements of F
		for (size_t i = 0; i < N_CHUNKS; i++) {
			P.x.c[i] = cs.allocLin(c[i]);
			P.y.c[i] = cs.allocLin(c[N_CHUNKS + i]);
			if (rangeCheck) {
				cs.assertRange(P.x.c[i], LG::CB);
				cs.assertRange(P.y.c[i], LG::CB);
			}
		}
	}
	static void allocPoint(CS& cs, PointL& P, const G& v)
	{
		if (v.isZero()) {
			B zero;
			zero.clear();
			allocPointXY(cs, P, zero, zero);
			return;
		}
		G w(v);
		w.normalize();
		allocPointXY(cs, P, w.x, w.y);
	}
	// the limbs of the coordinates (x, y) ((0, 0) for the point at infinity)
	static void allocPointXY(CS& cs, PointL& P, const B& x, const B& y)
	{
		LG::alloc(cs, P.x, x);
		LG::alloc(cs, P.y, y);
	}
	static void limbsFromChunks(CS& cs, PointL& l, const PointC& c)
	{
		LG::limbsFromChunks(cs, l.x, c.x);
		LG::limbsFromChunks(cs, l.y, c.y);
	}
	static void toChunks(PointC& c, const PointL& l)
	{
		LG::toChunks(c.x, l.x);
		LG::toChunks(c.y, l.y);
	}
	static void toNative(G& v, const PointC& P)
	{
		B bx, by;
		LG::toNative(bx, P.x);
		LG::toNative(by, P.y);
		if (bx.isZero() && by.isZero()) {
			v.clear();
			return;
		}
		bool b;
		v.set(&b, bx, by, false);
		assert(b); (void)b;
	}
	/*
		rangeCheck = false : the chunks of the commitments are not range checked (the instance is bound by a hash to one made of range checked values)
	*/
	static void alloc(CS& cs, Relaxed& R, const RelaxedR1CSInstance<E>& U, bool rangeCheck = true)
	{
		allocPoint(cs, R.W, U.commW, rangeCheck);
		allocPoint(cs, R.E_, U.commE, rangeCheck);
		R.u = cs.allocLin(U.u);
		R.X.resize(U.X.size());
		for (size_t i = 0; i < U.X.size(); i++) R.X[i] = cs.allocLin(U.X[i]);
	}
	static void alloc(CS& cs, Strict& R, const R1CSInstance<E>& U)
	{
		allocPoint(cs, R.W, U.commW);
		R.X.resize(U.X.size());
		for (size_t i = 0; i < U.X.size(); i++) R.X[i] = cs.allocLin(U.X[i]);
	}
	static void toNative(RelaxedR1CSInstance<E>& U, const Relaxed& R)
	{
		toNative(U.commW, R.W);
		toNative(U.commE, R.E_);
		U.u = R.u.value;
		U.X.resize(R.X.size());
		for (size_t i = 0; i < R.X.size(); i++) U.X[i] = R.X[i].value;
	}
	static void absorbPoint(ROGadget<F>& ro, const PointC& P)
	{
		ro.absorbChunks(P.x);
		ro.absorbChunks(P.y);
	}
	static void absorbPoint(ROGadget<F>& ro, const PointL& P)
	{
		ro.absorbLimbs(P.x);
		ro.absorbLimbs(P.y);
	}
	static void absorb(ROGadget<F>& ro, const Relaxed& U)
	{
		absorbPoint(ro, U.W);
		absorbPoint(ro, U.E_);
		ro.absorb(U.u);
		for (size_t i = 0; i < U.X.size(); i++) ro.absorb(U.X[i]);
	}
	static void absorb(ROGadget<F>& ro, const Strict& U)
	{
		absorbPoint(ro, U.W);
		for (size_t i = 0; i < U.X.size(); i++) ro.absorb(U.X[i]);
	}
	static void select(CS& cs, PointC& out, const L& cond, const PointC& a, const PointC& b)
	{
		PointC t;
		LG::select(cs, t.x, cond, a.x, b.x);
		LG::select(cs, t.y, cond, a.y, b.y);
		out = t;
	}
	static void select(CS& cs, Relaxed& out, const L& cond, const Relaxed& a, const Relaxed& b)
	{
		assert(a.X.size() == b.X.size());
		Relaxed t;
		select(cs, t.W, cond, a.W, b.W);
		select(cs, t.E_, cond, a.E_, b.E_);
		cs.select(t.u, cond, a.u, b.u);
		t.X.resize(a.X.size());
		for (size_t i = 0; i < a.X.size(); i++) cs.select(t.X[i], cond, a.X[i], b.X[i]);
		out = t;
	}
	/*
		the challenge of NIFS : r = ROScalar(ppDigest, U, u, T) (the same as NIFS<E, ROScalar<E> >::computeChallenge)
	*/
	static void computeChallenge(CS& cs, std::vector<L>& rBits, const L& ppDigest, const Relaxed& U, const Strict& u, const PointL& T)
	{
		ROGadget<F> ro;
		ro.absorb(ppDigest);
		absorb(ro, U);
		absorb(ro, u);
		absorbPoint(ro, T);
		ro.squeezeChallenge(cs, rBits);
	}
	/*
		the folding scalar r = (2 k1 + 1) + lambda (2 k2 + 1) of the challenge bits (k1 = bits[0, 64), k2 = bits[64, 128), little endian)
		the same as local::challengeToGLVScalar<E> (ROScalar<E>::toScalar), free (linear)
	*/
	static void challengeToScalar(L& r, const L *rBits)
	{
		assert(CHALLENGE_BIT == 128);
		L k1, k2;
		CS::fromBits(k1, rBits, CHALLENGE_BIT / 2);
		CS::fromBits(k2, rBits + CHALLENGE_BIT / 2, CHALLENGE_BIT / 2);
		r = (k1 * F(2) + CS::one()) + (k2 * F(2) + CS::one()) * E::glvLambda();
	}
	/*
		out = fold(U, u) with the challenge (bits) and the folded commitments Wnew = W + r W2, Enew = E + r T computed elsewhere (the EC circuit)
		r = challengeToScalar(bits), u += r, X += r X2 (|X| multiplications)
	*/
	static void fold(CS& cs, Relaxed& out, const Relaxed& U, const Strict& u, const std::vector<L>& rBits, const PointC& Wnew, const PointC& Enew)
	{
		assert(rBits.size() == CHALLENGE_BIT);
		assert(U.X.size() == u.X.size());
		Relaxed t;
		t.W = Wnew;
		t.E_ = Enew;
		L r;
		challengeToScalar(r, rBits.data());
		t.u = U.u + r;
		t.X.resize(U.X.size());
		for (size_t i = 0; i < U.X.size(); i++) {
			L s;
			cs.mul(s, r, u.X[i]);
			t.X[i] = U.X[i] + s;
		}
		out = t;
	}
};

} // mnova
