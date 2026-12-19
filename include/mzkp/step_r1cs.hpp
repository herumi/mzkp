#pragma once
/**
	@file
	@brief a step circuit given as R1CS matrices and a witness generator (for the C API and external frontends such as Circom)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/nova.hpp>

namespace mzkp {

/*
	The step circuit is (A, B, C) over the variables 0 .. numVars: the column 0 is the constant 1 and the columns 1 .. numVars are the variables.
	zInIdx[k] / zOutIdx[k] (in [1, numVars]) are the variables of the input / output z.
	witness(W, zIn, userData) fills W[v - 1] for the variables v = 1 .. numVars (the entries of zIn are set by the caller and may be overwritten).
	The input variables are replaced by the incoming linear combinations, so their values in W are ignored.
*/
template<class F>
struct R1CSStepCircuit : StepCircuit<F> {
	typedef Lin<F> L;
	typedef bool (*WitnessFunc)(F *W, const F *zIn, void *userData);
	uint32_t numCons;
	uint32_t numVars;
	SparseMatrix<F> A, B, C;
	std::vector<uint32_t> zInIdx;
	std::vector<uint32_t> zOutIdx;
	WitnessFunc witness;
	void *userData;

	R1CSStepCircuit() : numCons(0), numVars(0), witness(0), userData(0) {}
	/*
		set the matrices (COO triples) and the indices
		return false if an index is out of range
	*/
	bool set(uint32_t _numCons, uint32_t _numVars, uint32_t arity,
		const uint32_t *Arow, const uint32_t *Acol, const F *Aval, size_t Annz,
		const uint32_t *Brow, const uint32_t *Bcol, const F *Bval, size_t Bnnz,
		const uint32_t *Crow, const uint32_t *Ccol, const F *Cval, size_t Cnnz,
		const uint32_t *_zInIdx, const uint32_t *_zOutIdx, WitnessFunc _witness, void *_userData)
	{
		numCons = _numCons;
		numVars = _numVars;
		if (numVars == UINT32_MAX) return false; // numVars + 1 columns
		const uint32_t n = numVars + 1;
		if (!A.setCOO(numCons, n, Arow, Acol, Aval, Annz)) return false;
		if (!B.setCOO(numCons, n, Brow, Bcol, Bval, Bnnz)) return false;
		if (!C.setCOO(numCons, n, Crow, Ccol, Cval, Cnnz)) return false;
		if (arity > 0 && (_zInIdx == 0 || _zOutIdx == 0)) return false;
		zInIdx.assign(_zInIdx, _zInIdx + arity);
		zOutIdx.assign(_zOutIdx, _zOutIdx + arity);
		for (size_t k = 0; k < arity; k++) {
			if (zInIdx[k] == 0 || zInIdx[k] > numVars) return false;
			if (zOutIdx[k] == 0 || zOutIdx[k] > numVars) return false;
			for (size_t j = 0; j < k; j++) if (zInIdx[j] == zInIdx[k]) return false;
		}
		witness = _witness;
		userData = _userData;
		return true;
	}
	size_t arity() const override { return zInIdx.size(); }
	bool synthesize(ConstraintSystem<F>& cs, const L *zIn, L *zOut) const override
	{
		const size_t ar = arity();
		// the values
		std::vector<F> W(numVars);
		std::vector<F> zInV(ar);
		for (size_t k = 0; k < ar; k++) {
			zInV[k] = zIn[k].value;
			W[zInIdx[k] - 1] = zIn[k].value;
		}
		if (witness && !witness(W.data(), zInV.data(), userData)) return false;
		// the variables: 0 = ONE, zIn for the input variables, allocated otherwise
		std::vector<L> vars(numVars + 1);
		vars[0] = ConstraintSystem<F>::one();
		std::vector<bool> isIn(numVars + 1, false);
		for (size_t k = 0; k < ar; k++) {
			vars[zInIdx[k]] = zIn[k];
			isIn[zInIdx[k]] = true;
		}
		for (uint32_t v = 1; v <= numVars; v++) {
			if (!isIn[v]) vars[v] = cs.allocLin(W[v - 1]);
		}
		// the constraints
		for (uint32_t r = 0; r < numCons; r++) {
			L a, b, c;
			rowToLin(a, A, r, vars);
			rowToLin(b, B, r, vars);
			rowToLin(c, C, r, vars);
			cs.enforce(a, b, c);
		}
		for (size_t k = 0; k < ar; k++) zOut[k] = vars[zOutIdx[k]];
		return true;
	}
private:
	static void rowToLin(L& out, const SparseMatrix<F>& M, uint32_t r, const std::vector<L>& vars)
	{
		out.clear();
		for (uint32_t k = M.rowPtr[r]; k < M.rowPtr[r + 1]; k++) {
			out.addMul(vars[M.colIdx[k]], M.val[k]);
		}
	}
};

} // mzkp
