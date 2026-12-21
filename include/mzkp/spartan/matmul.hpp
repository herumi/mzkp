#pragma once
/**
	@file
	@brief sum-check for the matrix multiplication
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	C = A B for A (a x b), B (b x c) and C (a x c) (Thaler, "Time-optimal interactive proofs for circuit evaluation", 2013):
	a matrix M (rows x cols) is the multilinear polynomial M~(x, y) of rowVars = log2ceil(rows) and colVars = log2ceil(cols) variables
	(the table is row-major and padded by zeros to 2^rowVars x 2^colVars), and
	  C~(ri, rk) = sum_j A~(ri, j) B~(j, rk)
	for all (ri, rk), so the claim of C at a random point is reduced by a sum-check of degree 2 of colVars(A) rounds to
	the claims A~(ri, rj) and B~(rj, rk). The prover costs O(a b + b c) multiplications and does not use C.
	A matrix-vector product is the case c = 1 (rk is empty).

	- DenseMatrix: a matrix and its multilinear extension
	- MatMulProof: the interactive part. The claims of the evaluations are left to the caller.
	- MatMulArgumentT: MatMulProof with the commitments of A, B and C and the evaluation arguments (IPA / HyperKZG). It is not zero-knowledge.

	The order of the variables is that of spartan/poly.hpp (the first variable is the most significant bit of the index).
*/
#include <mzkp/spartan/sumcheck.hpp>
#include <mzkp/spartan/ipa.hpp>

namespace mzkp {

namespace local {

// sum_{i < n} a[i] b[i]
template<class F>
inline F matDot(const F *a, const F *b, size_t n)
{
	struct Acc {
		F v;
		Acc() { v.clear(); }
		Acc& operator+=(const Acc& rhs) { v += rhs.v; return *this; }
	};
	Acc acc = parallelSum<Acc>(Acc(), n, SC_MIN_CHUNK, [&](size_t begin, size_t end, Acc& s) {
		F t;
		for (size_t i = begin; i < end; i++) {
			F::mul(t, a[i], b[i]);
			s.v += t;
		}
	});
	return acc.v;
}

} // mzkp::local

/*
	a dense matrix (row-major, not padded)
*/
template<class F>
struct DenseMatrix {
	size_t rows, cols;
	std::vector<F> v; // v[i * cols + j]
	DenseMatrix() : rows(0), cols(0) {}
	DenseMatrix(size_t rows, size_t cols) { resize(rows, cols); }
	// all the elements are cleared
	void resize(size_t rows_, size_t cols_)
	{
		rows = rows_;
		cols = cols_;
		v.resize(rows * cols);
		for (size_t i = 0; i < v.size(); i++) v[i].clear();
	}
	bool isValid() const { return rows > 0 && cols > 0 && v.size() / rows == cols && v.size() == rows * cols; }
	F& operator()(size_t i, size_t j) { return v[i * cols + j]; }
	const F& operator()(size_t i, size_t j) const { return v[i * cols + j]; }
	size_t rowVars() const { return log2ceil(rows); }
	size_t colVars() const { return log2ceil(cols); }
	size_t numVars() const { return rowVars() + colVars(); }
	// C = A B. return false if the sizes are wrong
	static bool mul(DenseMatrix& C, const DenseMatrix& A, const DenseMatrix& B)
	{
		if (!A.isValid() || !B.isValid() || A.cols != B.rows) return false;
		C.resize(A.rows, B.cols);
		const size_t b = A.cols;
		const size_t c = B.cols;
		parallelFor(A.rows, 1, [&](size_t begin, size_t end, size_t) {
			F t;
			for (size_t i = begin; i < end; i++) {
				F *pc = &C.v[i * c];
				for (size_t j = 0; j < b; j++) {
					const F& x = A.v[i * b + j];
					if (x.isZero()) continue;
					const F *pb = &B.v[j * c];
					for (size_t k = 0; k < c; k++) {
						F::mul(t, x, pb[k]);
						pc[k] += t;
					}
				}
			}
		});
		return true;
	}
	/*
		the table of the multilinear extension: out[(i << colVars) + j] = M(i, j), the size is 2^numVars
		The commitment of a matrix is that of this table.
	*/
	void getTable(std::vector<F>& out) const
	{
		const size_t kc = colVars();
		local::poolTake(out, size_t(1) << numVars());
		const size_t padRows = size_t(1) << rowVars();
		const size_t padCols = size_t(1) << kc;
		F *po = out.data();
		parallelFor(padRows, 1, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				F *p = po + (i << kc);
				size_t j = 0;
				if (i < rows) {
					for (; j < cols; j++) p[j] = v[i * cols + j];
				}
				for (; j < padCols; j++) p[j].clear();
			}
		});
	}
	// out[j] = M~(r, j) = sum_i eq~(r, i) M(i, j) for j < 2^colVars, r.size() = rowVars
	void bindRows(std::vector<F>& out, const std::vector<F>& r) const
	{
		assert(r.size() == rowVars());
		std::vector<F> e;
		local::PoolGuard<F> ge(e);
		EqPoly<F>::evals(e, r);
		local::poolTake(out, size_t(1) << colVars());
		F *po = out.data();
		for (size_t j = cols; j < out.size(); j++) po[j].clear();
		const F *pe = e.data();
		const F *pv = v.data();
		parallelFor(cols, (std::max<size_t>)(1, local::SC_MIN_CHUNK / rows), [&](size_t begin, size_t end, size_t) {
			F t;
			for (size_t j = begin; j < end; j++) po[j].clear();
			for (size_t i = 0; i < rows; i++) {
				const F *p = pv + i * cols;
				for (size_t j = begin; j < end; j++) {
					F::mul(t, pe[i], p[j]);
					po[j] += t;
				}
			}
		});
	}
	// out[i] = M~(i, r) = sum_j M(i, j) eq~(r, j) for i < 2^rowVars, r.size() = colVars
	void bindCols(std::vector<F>& out, const std::vector<F>& r) const
	{
		assert(r.size() == colVars());
		std::vector<F> e;
		local::PoolGuard<F> ge(e);
		EqPoly<F>::evals(e, r);
		local::poolTake(out, size_t(1) << rowVars());
		F *po = out.data();
		for (size_t i = rows; i < out.size(); i++) po[i].clear();
		const F *pe = e.data();
		const F *pv = v.data();
		parallelFor(rows, (std::max<size_t>)(1, local::SC_MIN_CHUNK / cols), [&](size_t begin, size_t end, size_t) {
			F t, s;
			for (size_t i = begin; i < end; i++) {
				const F *p = pv + i * cols;
				s.clear();
				for (size_t j = 0; j < cols; j++) {
					F::mul(t, p[j], pe[j]);
					s += t;
				}
				po[i] = s;
			}
		});
	}
	// M~(ri, rj)
	F evaluate(const std::vector<F>& ri, const std::vector<F>& rj) const
	{
		std::vector<F> t, e;
		local::PoolGuard<F> gt(t), ge(e);
		bindCols(t, rj);
		EqPoly<F>::evals(e, ri);
		return local::matDot(t.data(), e.data(), t.size());
	}
};

/*
	the interactive part: the claim C~(ri, rk) = claim is reduced to evalA = A~(ri, rj) and evalB = B~(rj, rk),
	which the caller checks by the commitments (or by the next protocol).
	The caller must fix A, B, C and the claim in the transcript before prove / verify (ri and rk are chosen after the commitments).
*/
template<class F>
struct MatMulProof {
	typedef DenseMatrix<F> Mat;
	SumcheckProof<F> sc;
	F evalA, evalB;

	// the default constructor of F does not initialize the value
	MatMulProof()
	{
		evalA.clear();
		evalB.clear();
	}
	void save(local::Writer& w) const
	{
		sc.save(w);
		w.writeElem(evalA);
		w.writeElem(evalB);
	}
	void load(local::Reader& r)
	{
		sc.load(r);
		r.readElem(evalA);
		r.readElem(evalB);
	}
	/*
		prover: ri.size() = A.rowVars(), rk.size() = B.colVars()
		claim = (A B)~(ri, rk), rj (A.colVars() elements)
		return false if the sizes are wrong
	*/
	bool prove(std::vector<F>& rj, F& claim, const Mat& A, const Mat& B, const std::vector<F>& ri, const std::vector<F>& rk, Transcript<F>& T)
	{
		if (!A.isValid() || !B.isValid() || A.cols != B.rows) return false;
		if (ri.size() != A.rowVars() || rk.size() != B.colVars()) return false;
		std::vector<F> a, b;
		A.bindRows(a, ri);
		B.bindCols(b, rk);
		claim = local::matDot(a.data(), b.data(), a.size());
		MultilinearPoly<F> pa(std::move(a)), pb(std::move(b));
		F ev[2];
		if (!sc.proveQuadProd(rj, ev, claim, pa, pb, T)) return false;
		evalA = ev[0];
		evalB = ev[1];
		T.absorb("ev", ev, 2);
		return true;
	}
	// verifier: numVars = colVars of A (= rowVars of B)
	bool verify(std::vector<F>& rj, const F& claim, size_t numVars, Transcript<F>& T) const
	{
		F e;
		if (!sc.verify(e, rj, claim, numVars, 2, T)) return false;
		if (e != evalA * evalB) return false;
		const F ev[2] = { evalA, evalB };
		T.absorb("ev", ev, 2);
		return true;
	}
};

/*
	the argument for committed matrices: commA, commB and commC are the commitments of the tables (DenseMatrix::getTable, blind 0)
	of A (a x b), B (b x c) and C (a x c), and C = A B.
	The proof is the claim of C at a random point, MatMulProof and the three evaluation arguments.
	EE: the evaluation argument (IPA<G> or HyperKZG<E> with a KZG key). The size of the key must be >= the sizes of the tables.
	Each matrix must have at least two elements. Not zero-knowledge.
*/
template<class E, class EE = IPA<typename E::Point> >
struct MatMulArgumentT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DenseMatrix<F> Mat;
	typedef typename EE::ProverKey ProverKey;
	typedef typename EE::VerifierKey VerifierKey;

	struct Proof {
		F evalC;
		MatMulProof<F> mm;
		typename EE::Proof eeA, eeB, eeC;
		void save(local::Writer& w) const
		{
			w.writeElem(evalC);
			mm.save(w);
			eeA.save(w);
			eeB.save(w);
			eeC.save(w);
		}
		void load(local::Reader& r)
		{
			r.readElem(evalC);
			mm.load(r);
			eeA.load(r);
			eeB.load(r);
			eeC.load(r);
		}
		size_t getSerializedByteSize() const
		{
			local::Writer w(0, 0);
			save(w);
			return w.pos;
		}
	};
	static bool setup(ProverKey& pk, VerifierKey& vk, const CommitmentKey<G>& ck)
	{
		return EE::setup(pk, vk, ck);
	}
private:
	// the statement and the points of C
	static void start(Transcript<F>& T, std::vector<F>& ri, std::vector<F>& rk, size_t a, size_t b, size_t c, const G& commA, const G& commB, const G& commC)
	{
		const F v[3] = { F(int64_t(a)), F(int64_t(b)), F(int64_t(c)) };
		T.absorb("size", v, 3);
		T.absorbPoint("A", commA);
		T.absorbPoint("B", commB);
		T.absorbPoint("C", commC);
		ri.resize(log2ceil(a));
		rk.resize(log2ceil(c));
		T.squeeze("ri", ri.data(), ri.size());
		T.squeeze("rk", rk.data(), rk.size());
	}
	static void concat(std::vector<F>& out, const std::vector<F>& x, const std::vector<F>& y)
	{
		out = x;
		out.insert(out.end(), y.begin(), y.end());
	}
	static bool isValidSize(size_t a, size_t b, size_t c)
	{
		const uint64_t lim = uint64_t(1) << 32;
		return a > 0 && b > 0 && c > 0 && a < lim && b < lim && c < lim && a * b >= 2 && b * c >= 2 && a * c >= 2;
	}
public:
	// the commitment which prove / verify take
	static bool commit(G& comm, const CommitmentKey<G>& ck, const Mat& M)
	{
		if (!M.isValid()) return false;
		std::vector<F> t;
		local::PoolGuard<F> gt(t);
		M.getTable(t);
		F zero;
		zero.clear();
		return ck.commit(comm, t, zero);
	}
	// return false if the sizes are wrong. C != A B makes a proof which the verifier rejects.
	static bool prove(Proof& proof, const CommitmentKey<G>& ck, const ProverKey& pk, const G& commA, const G& commB, const G& commC, const Mat& A, const Mat& B, const Mat& C)
	{
		if (!A.isValid() || !B.isValid() || !C.isValid()) return false;
		if (A.cols != B.rows || C.rows != A.rows || C.cols != B.cols) return false;
		if (!isValidSize(A.rows, A.cols, B.cols)) return false;
		const size_t maxVars = (std::max)((std::max)(A.numVars(), B.numVars()), C.numVars());
		if (maxVars >= 64 || ck.size() < (size_t(1) << maxVars)) return false;
		Transcript<F> T("MatMulArgument");
		std::vector<F> ri, rj, rk;
		start(T, ri, rk, A.rows, A.cols, B.cols, commA, commB, commC);
		// the claim is computed from A and B before it is absorbed, so the sum-check runs on the transcript after it
		{
			std::vector<F> a, b;
			local::PoolGuard<F> ga(a), gb(b);
			A.bindRows(a, ri);
			B.bindCols(b, rk);
			proof.evalC = local::matDot(a.data(), b.data(), a.size());
		}
		T.absorb("c", proof.evalC);
		F claim;
		if (!proof.mm.prove(rj, claim, A, B, ri, rk, T)) return false;
		std::vector<F> poly, point;
		local::PoolGuard<F> gPoly(poly);
		A.getTable(poly);
		concat(point, ri, rj);
		if (!EE::prove(proof.eeA, ck, pk, T, commA, poly, point, proof.mm.evalA)) return false;
		B.getTable(poly);
		concat(point, rj, rk);
		if (!EE::prove(proof.eeB, ck, pk, T, commB, poly, point, proof.mm.evalB)) return false;
		C.getTable(poly);
		concat(point, ri, rk);
		return EE::prove(proof.eeC, ck, pk, T, commC, poly, point, proof.evalC);
	}
	// A is a x b, B is b x c and C is a x c
	static bool verify(const Proof& proof, const VerifierKey& vk, const CommitmentKey<G>& ck, const G& commA, const G& commB, const G& commC, size_t a, size_t b, size_t c)
	{
		if (!isValidSize(a, b, c)) return false;
		if (!commA.isValid() || !commB.isValid() || !commC.isValid()) return false;
		Transcript<F> T("MatMulArgument");
		std::vector<F> ri, rj, rk;
		start(T, ri, rk, a, b, c, commA, commB, commC);
		T.absorb("c", proof.evalC);
		if (!proof.mm.verify(rj, proof.evalC, log2ceil(b), T)) return false;
		std::vector<F> point;
		concat(point, ri, rj);
		if (!EE::verify(vk, ck, T, commA, point, proof.mm.evalA, proof.eeA)) return false;
		concat(point, rj, rk);
		if (!EE::verify(vk, ck, T, commB, point, proof.mm.evalB, proof.eeB)) return false;
		concat(point, ri, rk);
		return EE::verify(vk, ck, T, commC, point, proof.evalC, proof.eeC);
	}
};

} // mzkp
