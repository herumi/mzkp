#pragma once
/**
	@file
	@brief (relaxed) R1CS, Pedersen vector commitment and the engines of the BN254 / Grumpkin cycle for Nova
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mcl/bn.hpp>
#include <cybozu/sha2.hpp>
#include <vector>
#include <algorithm>
#include <string.h>
#include <stdint.h>

namespace mnova {

/*
	An engine is the triple (Scalar, Base, Point) of a curve.
	Scalar : the field of the circuit (the scalar field of Point)
	Base : the field of the coordinates of Point
	The two engines of a cycle satisfy E1::Scalar == E2::Base and E1::Base == E2::Scalar.
*/
struct BnEngine {
	typedef mcl::Fr Scalar;
	typedef mcl::Fp Base;
	typedef mcl::G1 Point;
	// (1, 2) : the generator of alt_bn128 (mcl::getG1basePoint() is set by initG1only only, not by initPairing)
	static Point& basePoint() { static Point P; return P; }
	static const Point& getBasePoint() { return basePoint(); }
};

struct GrumpkinEngine {
	typedef mcl::Fp Scalar;
	typedef mcl::Fr Base;
	typedef mcl::GG Point;
	static const Point& getBasePoint() { return mcl::getGGbasePoint(); }
};

/*
	initialize BN_SNARK1 (Fp, Fr, G1, G2, GT) and Grumpkin (GG)
*/
inline void init(bool *pb)
{
	mcl::initPairing(pb, mcl::BN_SNARK1);
	if (!*pb) return;
	mcl::initGrumpkin(pb);
	if (!*pb) return;
	BnEngine::basePoint().set(pb, mcl::Fp(1), mcl::Fp(2));
}

namespace local {

/*
	digest(32 bytes) -> F
	The top 6 bits are cleared so that the value is in [0, 2^250) and fits in both fields of the cycle.
*/
template<class F>
inline void setDigest(F& x, const uint8_t md[32])
{
	uint8_t buf[32];
	memcpy(buf, md, 32);
	buf[31] &= 0x03;
	bool b;
	x.setArray(&b, buf, 32); // little endian
	assert(b); (void)b;
}

/*
	v.resize(n) with zero fill
	The default constructor of mcl::Fp and mcl::EcT does not initialize the value, so std::vector<F>::resize leaves garbage.
*/
template<class F>
inline void resizeZero(std::vector<F>& v, size_t n)
{
	v.resize(n);
	for (size_t i = 0; i < n; i++) v[i].clear();
}

template<class T>
inline void updateVec(cybozu::Sha256& h, const std::vector<T>& v)
{
	uint64_t n = v.size();
	h.update(&n, sizeof(n));
	if (n > 0) h.update(v.data(), sizeof(T) * v.size());
}

} // mnova::local

/*
	sparse matrix in the CSR format
	numCols is the length of the vector z
*/
template<class F>
struct SparseMatrix {
	uint32_t numRows;
	uint32_t numCols;
	std::vector<uint32_t> rowPtr; // size = numRows + 1
	std::vector<uint32_t> colIdx; // size = nnz
	std::vector<F> val; // size = nnz

	SparseMatrix() : numRows(0), numCols(0) {}
	void clear()
	{
		numRows = 0;
		numCols = 0;
		rowPtr.clear();
		colIdx.clear();
		val.clear();
	}
	size_t nnz() const { return val.size(); }
	/*
		set from the COO triples (row[i], col[i], v[i]) for i < n
		the triples need not be sorted. duplicate entries are added.
		return false if an index is out of range
	*/
	bool setCOO(uint32_t _numRows, uint32_t _numCols, const uint32_t *row, const uint32_t *col, const F *v, size_t n)
	{
		clear();
		numRows = _numRows;
		numCols = _numCols;
		rowPtr.resize(numRows + 1, 0);
		for (size_t i = 0; i < n; i++) {
			if (row[i] >= numRows || col[i] >= numCols) return false;
			rowPtr[row[i] + 1]++;
		}
		for (uint32_t r = 0; r < numRows; r++) rowPtr[r + 1] += rowPtr[r];
		colIdx.resize(n);
		val.resize(n);
		std::vector<uint32_t> pos(rowPtr.begin(), rowPtr.end() - 1);
		for (size_t i = 0; i < n; i++) {
			uint32_t p = pos[row[i]]++;
			colIdx[p] = col[i];
			val[p] = v[i];
		}
		return true;
	}
	// y[numRows] = M z, z[numCols]
	void mulVec(F *y, const F *z) const
	{
		for (uint32_t r = 0; r < numRows; r++) {
			F s;
			s.clear();
			for (uint32_t k = rowPtr[r]; k < rowPtr[r + 1]; k++) {
				F t;
				F::mul(t, val[k], z[colIdx[k]]);
				s += t;
			}
			y[r] = s;
		}
	}
	void update(cybozu::Sha256& h) const
	{
		h.update(&numRows, sizeof(numRows));
		h.update(&numCols, sizeof(numCols));
		local::updateVec(h, rowPtr);
		local::updateVec(h, colIdx);
		for (size_t i = 0; i < val.size(); i++) {
			uint8_t buf[64];
			size_t n = val[i].serialize(buf, sizeof(buf));
			h.update(buf, n);
		}
	}
	bool operator==(const SparseMatrix& rhs) const
	{
		return numRows == rhs.numRows && numCols == rhs.numCols && rowPtr == rhs.rowPtr && colIdx == rhs.colIdx && val == rhs.val;
	}
};

/*
	Pedersen vector commitment on the group G
	commit(v, r) = sum_{i<n} v[i] gen[i] + r h
	The generators are derived from a label by hash-to-x and try-and-increment (the cofactor of G1 of BN254 and of Grumpkin is 1).
*/
template<class G>
struct CommitmentKey {
	typedef typename G::Fr Scalar;
	typedef typename G::Fp Base;
	std::vector<G> gen;
	G h;

	size_t size() const { return gen.size(); }
	/*
		generate n generators and h
		label is a domain separator
	*/
	void setup(const char *label, size_t n)
	{
		gen.resize(n);
		for (size_t i = 0; i < n; i++) {
			derive(gen[i], label, i);
		}
		derive(h, label, n);
	}
	// extend to n generators (the first generators are unchanged)
	void extend(const char *label, size_t n)
	{
		if (n <= gen.size()) return;
		size_t old = gen.size();
		gen.resize(n);
		for (size_t i = old; i < n; i++) {
			derive(gen[i], label, i);
		}
	}
	/*
		out = sum_{i<n} v[i] gen[i] + r h
		return false if n > size()
	*/
	bool commit(G& out, const Scalar *v, size_t n, const Scalar& r) const
	{
		if (n > gen.size()) return false;
		G::mulVecConstRef(out, gen.data(), v, n);
		if (!r.isZero()) {
			G t;
			G::mul(t, h, r);
			out += t;
		}
		return true;
	}
	bool commit(G& out, const std::vector<Scalar>& v, const Scalar& r) const
	{
		return commit(out, v.data(), v.size(), r);
	}
	void update(cybozu::Sha256& hash) const
	{
		uint64_t n = gen.size();
		hash.update(&n, sizeof(n));
		uint8_t buf[128];
		for (size_t i = 0; i < gen.size(); i++) {
			size_t m = gen[i].serialize(buf, sizeof(buf));
			hash.update(buf, m);
		}
		size_t m = h.serialize(buf, sizeof(buf));
		hash.update(buf, m);
	}
private:
	/*
		P = the point whose x is the first valid value of H(label || "mnova.ck" || i || ctr) for ctr = 0, 1, ...
		y is the even one of the two square roots
	*/
	static void derive(G& P, const char *label, size_t i)
	{
		cybozu::Sha256 hash;
		const uint64_t idx = i;
		for (uint32_t ctr = 0; ; ctr++) {
			uint8_t md[32];
			hash.clear();
			hash.update(label, strlen(label));
			hash.update("mnova.ck", 8);
			hash.update(&idx, sizeof(idx));
			hash.digest(md, sizeof(md), &ctr, sizeof(ctr));
			Base x, y;
			x.setArrayMask(md, 32);
			if (G::getYfromX(y, x, false)) {
				bool b;
				P.set(&b, x, y, true);
				if (b && !P.isZero()) return;
			}
		}
	}
};

/*
	R1CS shape : the matrices A, B, C
	z = (W[numVars], u, X[numIO]) and the constraint is (A z) o (B z) = u (C z) + E
	the column index : [0, numVars) = W, numVars = u (1 for a strict instance), (numVars, numVars + numIO] = X
*/
template<class F>
struct R1CSShape {
	uint32_t numCons;
	uint32_t numVars;
	uint32_t numIO;
	SparseMatrix<F> A, B, C;

	R1CSShape() : numCons(0), numVars(0), numIO(0) {}
	uint32_t numCols() const { return numVars + 1 + numIO; }
	uint32_t uIdx() const { return numVars; }
	uint32_t xIdx(uint32_t i) const { return numVars + 1 + i; }
	/*
		set from the COO triples of A, B, C
		return false if an index is out of range
	*/
	bool set(uint32_t _numCons, uint32_t _numVars, uint32_t _numIO,
		const uint32_t *Arow, const uint32_t *Acol, const F *Aval, size_t Annz,
		const uint32_t *Brow, const uint32_t *Bcol, const F *Bval, size_t Bnnz,
		const uint32_t *Crow, const uint32_t *Ccol, const F *Cval, size_t Cnnz)
	{
		numCons = _numCons;
		numVars = _numVars;
		numIO = _numIO;
		const uint32_t n = numCols();
		if (!A.setCOO(numCons, n, Arow, Acol, Aval, Annz)) return false;
		if (!B.setCOO(numCons, n, Brow, Bcol, Bval, Bnnz)) return false;
		if (!C.setCOO(numCons, n, Crow, Ccol, Cval, Cnnz)) return false;
		return true;
	}
	// z = (W, u, X)
	void makeZ(std::vector<F>& z, const F *W, const F& u, const F *X) const
	{
		z.resize(numCols());
		for (uint32_t i = 0; i < numVars; i++) z[i] = W[i];
		z[numVars] = u;
		for (uint32_t i = 0; i < numIO; i++) z[numVars + 1 + i] = X[i];
	}
	// Az, Bz, Cz
	void mulVec(std::vector<F>& Az, std::vector<F>& Bz, std::vector<F>& Cz, const std::vector<F>& z) const
	{
		assert(z.size() == numCols());
		Az.resize(numCons);
		Bz.resize(numCons);
		Cz.resize(numCons);
		A.mulVec(Az.data(), z.data());
		B.mulVec(Bz.data(), z.data());
		C.mulVec(Cz.data(), z.data());
	}
	/*
		check (Az) o (Bz) = u (Cz) + E for z = (W, u, X)
		E = 0 if E is null
	*/
	bool isSatZ(const F *W, const F& u, const F *X, const F *E) const
	{
		std::vector<F> z, Az, Bz, Cz;
		makeZ(z, W, u, X);
		mulVec(Az, Bz, Cz, z);
		for (uint32_t i = 0; i < numCons; i++) {
			F lhs, rhs;
			F::mul(lhs, Az[i], Bz[i]);
			F::mul(rhs, u, Cz[i]);
			if (E) rhs += E[i];
			if (lhs != rhs) return false;
		}
		return true;
	}
	// digest of the shape : H(numCons, numVars, numIO, A, B, C) truncated to 250 bits
	void update(cybozu::Sha256& h) const
	{
		h.update(&numCons, sizeof(numCons));
		h.update(&numVars, sizeof(numVars));
		h.update(&numIO, sizeof(numIO));
		A.update(h);
		B.update(h);
		C.update(h);
	}
	void getDigest(F& d) const
	{
		cybozu::Sha256 h;
		update(h);
		uint8_t md[32];
		h.digest(md, sizeof(md), 0, 0);
		local::setDigest(d, md);
	}
	bool operator==(const R1CSShape& rhs) const
	{
		return numCons == rhs.numCons && numVars == rhs.numVars && numIO == rhs.numIO && A == rhs.A && B == rhs.B && C == rhs.C;
	}
};

/*
	strict instance : u = 1, E = 0
*/
template<class E>
struct R1CSInstance {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	G commW;
	std::vector<F> X;
	void clear()
	{
		commW.clear();
		X.clear();
	}
	// commW = 0, X = 0
	void setDefault(size_t numIO)
	{
		commW.clear();
		local::resizeZero(X, numIO);
	}
	bool operator==(const R1CSInstance& rhs) const { return commW == rhs.commW && X == rhs.X; }
};

template<class E>
struct R1CSWitness {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	std::vector<F> W;
	F rW; // blinding factor of commW
	void clear()
	{
		W.clear();
		rW.clear();
	}
	bool commit(G& commW, const CommitmentKey<G>& ck) const
	{
		return ck.commit(commW, W, rW);
	}
};

template<class E>
struct RelaxedR1CSInstance {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	G commW;
	G commE;
	std::vector<F> X;
	F u;
	// the trivially satisfiable instance : commW = commE = 0, X = 0, u = 0
	void setDefault(size_t numIO)
	{
		commW.clear();
		commE.clear();
		local::resizeZero(X, numIO);
		u.clear();
	}
	void setDefault(const R1CSShape<F>& S) { setDefault(S.numIO); }
	// a strict instance (u = 1, E = 0) as a relaxed one
	void setFromR1CS(const R1CSInstance<E>& U)
	{
		commW = U.commW;
		commE.clear();
		X = U.X;
		u = 1;
	}
	/*
		fold with a strict instance U2
		commW += r commW2, commE += r commT, u += r, X += r X2
	*/
	void fold(const R1CSInstance<E>& U2, const G& commT, const F& r)
	{
		G t;
		G::mul(t, U2.commW, r);
		commW += t;
		G::mul(t, commT, r);
		commE += t;
		u += r;
		assert(X.size() == U2.X.size());
		for (size_t i = 0; i < X.size(); i++) {
			F s;
			F::mul(s, U2.X[i], r);
			X[i] += s;
		}
	}
	/*
		fold with a relaxed instance U2
		commW += r commW2, commE += r commT + r^2 commE2, u += r u2, X += r X2
	*/
	void foldRelaxed(const RelaxedR1CSInstance& U2, const G& commT, const F& r)
	{
		F r2;
		F::sqr(r2, r);
		G t;
		G::mul(t, U2.commW, r);
		commW += t;
		G::mul(t, commT, r);
		commE += t;
		G::mul(t, U2.commE, r2);
		commE += t;
		F s;
		F::mul(s, U2.u, r);
		u += s;
		assert(X.size() == U2.X.size());
		for (size_t i = 0; i < X.size(); i++) {
			F::mul(s, U2.X[i], r);
			X[i] += s;
		}
	}
	bool operator==(const RelaxedR1CSInstance& rhs) const
	{
		return commW == rhs.commW && commE == rhs.commE && X == rhs.X && u == rhs.u;
	}
};

template<class E>
struct RelaxedR1CSWitness {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	std::vector<F> W;
	F rW;
	std::vector<F> E_; // error vector (E is the template parameter)
	F rE;
	// the witness of the trivially satisfiable instance
	void setDefault(const R1CSShape<F>& S)
	{
		local::resizeZero(W, S.numVars);
		rW.clear();
		local::resizeZero(E_, S.numCons);
		rE.clear();
	}
	void setFromR1CS(const R1CSShape<F>& S, const R1CSWitness<E>& w)
	{
		W = w.W;
		rW = w.rW;
		local::resizeZero(E_, S.numCons);
		rE.clear();
	}
	bool commit(G& commW, G& commE, const CommitmentKey<G>& ck) const
	{
		return ck.commit(commW, W, rW) && ck.commit(commE, E_, rE);
	}
	/*
		fold with the witness w2 of a strict instance
		W += r W2, E += r T, rW += r rW2, rE += r rT
	*/
	void fold(const R1CSWitness<E>& w2, const std::vector<F>& T, const F& rT, const F& r)
	{
		assert(W.size() == w2.W.size());
		assert(E_.size() == T.size());
		F s;
		for (size_t i = 0; i < W.size(); i++) {
			F::mul(s, w2.W[i], r);
			W[i] += s;
		}
		for (size_t i = 0; i < E_.size(); i++) {
			F::mul(s, T[i], r);
			E_[i] += s;
		}
		F::mul(s, w2.rW, r);
		rW += s;
		F::mul(s, rT, r);
		rE += s;
	}
	/*
		fold with the witness w2 of a relaxed instance
		W += r W2, E += r T + r^2 E2, rW += r rW2, rE += r rT + r^2 rE2
	*/
	void foldRelaxed(const RelaxedR1CSWitness& w2, const std::vector<F>& T, const F& rT, const F& r)
	{
		assert(W.size() == w2.W.size());
		assert(E_.size() == T.size() && E_.size() == w2.E_.size());
		F r2, s;
		F::sqr(r2, r);
		for (size_t i = 0; i < W.size(); i++) {
			F::mul(s, w2.W[i], r);
			W[i] += s;
		}
		for (size_t i = 0; i < E_.size(); i++) {
			F::mul(s, T[i], r);
			E_[i] += s;
			F::mul(s, w2.E_[i], r2);
			E_[i] += s;
		}
		F::mul(s, w2.rW, r);
		rW += s;
		F::mul(s, rT, r);
		rE += s;
		F::mul(s, w2.rE, r2);
		rE += s;
	}
};

/*
	the functions of a shape that need the commitment key
*/
template<class E>
struct R1CS {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef R1CSShape<F> Shape;
	typedef CommitmentKey<G> CK;

	// check that (U, w) satisfies S strictly (u = 1, E = 0) and commW = Com(W, rW)
	static bool isSat(const Shape& S, const CK& ck, const R1CSInstance<E>& U, const R1CSWitness<E>& w)
	{
		if (w.W.size() != S.numVars || U.X.size() != S.numIO) return false;
		G c;
		if (!w.commit(c, ck)) return false;
		if (c != U.commW) return false;
		F one = 1;
		return S.isSatZ(w.W.data(), one, U.X.data(), 0);
	}
	// check that (U, w) satisfies the relaxed R1CS and the commitments
	static bool isSatRelaxed(const Shape& S, const CK& ck, const RelaxedR1CSInstance<E>& U, const RelaxedR1CSWitness<E>& w)
	{
		if (w.W.size() != S.numVars || U.X.size() != S.numIO || w.E_.size() != S.numCons) return false;
		G cW, cE;
		if (!w.commit(cW, cE, ck)) return false;
		if (cW != U.commW || cE != U.commE) return false;
		return S.isSatZ(w.W.data(), U.u, U.X.data(), w.E_.data());
	}
	/*
		cross term of (U1, w1) (relaxed) and (U2, w2) (strict, u2 = 1)
		T = A z1 o B z2 + A z2 o B z1 - u1 C z2 - C z1
		commT = Com(T, rT)
	*/
	static bool commitT(std::vector<F>& T, G& commT, const Shape& S, const CK& ck,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const R1CSInstance<E>& U2, const R1CSWitness<E>& w2, const F& rT)
	{
		F one = 1;
		return commitTgeneric(T, commT, S, ck, w1.W.data(), U1.u, U1.X.data(), w2.W.data(), one, U2.X.data(), rT);
	}
	// cross term of two relaxed pairs
	static bool commitTrelaxed(std::vector<F>& T, G& commT, const Shape& S, const CK& ck,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const RelaxedR1CSInstance<E>& U2, const RelaxedR1CSWitness<E>& w2, const F& rT)
	{
		return commitTgeneric(T, commT, S, ck, w1.W.data(), U1.u, U1.X.data(), w2.W.data(), U2.u, U2.X.data(), rT);
	}
private:
	static bool commitTgeneric(std::vector<F>& T, G& commT, const Shape& S, const CK& ck,
		const F *W1, const F& u1, const F *X1, const F *W2, const F& u2, const F *X2, const F& rT)
	{
		std::vector<F> z1, z2, Az1, Bz1, Cz1, Az2, Bz2, Cz2;
		S.makeZ(z1, W1, u1, X1);
		S.makeZ(z2, W2, u2, X2);
		S.mulVec(Az1, Bz1, Cz1, z1);
		S.mulVec(Az2, Bz2, Cz2, z2);
		T.resize(S.numCons);
		for (uint32_t i = 0; i < S.numCons; i++) {
			F t, s;
			F::mul(t, Az1[i], Bz2[i]);
			F::mul(s, Az2[i], Bz1[i]);
			t += s;
			F::mul(s, u1, Cz2[i]);
			t -= s;
			F::mul(s, u2, Cz1[i]);
			t -= s;
			T[i] = t;
		}
		return ck.commit(commT, T, rT);
	}
};

} // mnova
