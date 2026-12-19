#pragma once
/**
	@file
	@brief loaders of the Circom / snarkjs files (.r1cs and .wtns) for DirectSNARK
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The R1CS of Circom is (A w) o (B w) = C w for the wires w = (1, public outputs, public inputs, private inputs, internal signals).
	The wire 0 is the constant 1 and the wires 1 .. numPublic (= nPubOut + nPubIn) are public.
	They are mapped to the columns of R1CSShape (z = (W, u, X)) as
	  the wire 0 -> u, the wire i (1 <= i <= numPublic) -> X[i - 1], the wire i (i > numPublic) -> W[i - numPublic - 1],
	so numIO = numPublic and numVars = nWires - 1 - numPublic.
	The scalar field of the files must be Fr of the build: BN254 (bn128 of Circom) or BLS12-381 (--prime bls12381).

	usage:
	  CircomR1CS r1cs;
	  r1cs.load("circuit.r1cs");
	  DirectPublicParams pp;
	  pp.setup(r1cs.shape);
	  std::vector<Fr> W, X;
	  r1cs.loadWitness(W, X, "witness.wtns");
	  ds.prove(pp, pk, W, X);
*/
#include <mzkp/binfile.hpp>
#include <string>
#include <string_view>

namespace mzkp {

/*
	the R1CS of Circom (.r1cs, version 1)
*/
template<class F>
struct CircomR1CST {
	R1CSShape<F> shape;
	uint32_t numWires; // including the wire 0 (the constant 1)
	uint32_t numPubOut;
	uint32_t numPubIn;
	uint32_t numPrvIn;

	CircomR1CST() : numWires(0), numPubOut(0), numPubIn(0), numPrvIn(0) {}
	uint32_t numPublic() const { return numPubOut + numPubIn; }
	void clear()
	{
		shape.clear();
		numWires = 0;
		numPubOut = 0;
		numPubIn = 0;
		numPrvIn = 0;
	}
	// the object is empty if load fails
	bool load(std::string_view path)
	{
		clear();
		return local::withMappedFile(path, [&](const void *buf, size_t size) { return load(buf, size); });
	}
	/*
		return false if the data is not a valid .r1cs file of the field F. The object is empty then.
	*/
	bool load(const void *data, size_t size)
	{
		clear();
		local::ScopeFail guard([&] { clear(); });
		const uint8_t *buf = static_cast<const uint8_t*>(data);
		// 1: header, 2: constraints (3: wire to label map, not used)
		local::BinSection sec[3];
		if (!local::readBinSections(sec, 3, buf, size, "r1cs", 1)) return false;
		if (sec[1].empty() || sec[2].empty()) return false;
		uint32_t numCons;
		{
			local::Reader r(buf + sec[1].pos, sec[1].size);
			if (r.readU32() != FIELD_BYTE) return false;
			uint8_t prime[FIELD_BYTE];
			if (!r.read(prime, FIELD_BYTE) || !local::isModulusOf<F>(prime)) return false;
			numWires = r.readU32();
			numPubOut = r.readU32();
			numPubIn = r.readU32();
			numPrvIn = r.readU32();
			r.readU64(); // the number of labels
			numCons = r.readU32();
			if (!r.isEnd()) return false;
		}
		if (numCons > sec[2].size / 12) return false; // a constraint has 3 counters
		const uint64_t numPub = uint64_t(numPubOut) + numPubIn;
		if (numWires == 0 || numPub + 1 >= numWires) return false; // no private wire
		const uint32_t numIO = uint32_t(numPub);
		const uint32_t numVars = numWires - 1 - numIO;
		// the constraints: A, B, C, each of which is nTerms, { wire (u32), coefficient (FIELD_BYTE bytes) }
		std::vector<uint32_t> row[3], col[3];
		std::vector<F> val[3];
		{
			local::Reader r(buf + sec[2].pos, sec[2].size);
			const size_t termSize = 4 + FIELD_BYTE;
			for (uint32_t i = 0; i < numCons; i++) {
				for (int j = 0; j < 3; j++) {
					const uint32_t n = r.readU32();
					if (!r.ok || n > r.remain() / termSize) return false;
					for (uint32_t k = 0; k < n; k++) {
						const uint32_t wire = r.readU32();
						uint8_t c[FIELD_BYTE];
						r.read(c, FIELD_BYTE);
						if (wire >= numWires) return false;
						F v;
						bool b;
						v.setArray(&b, c, FIELD_BYTE);
						if (!b) return false;
						row[j].push_back(i);
						col[j].push_back(wireToCol(wire, numVars, numIO));
						val[j].push_back(v);
					}
				}
			}
			if (!r.isEnd()) return false;
		}
		if (!shape.set(numCons, numVars, numIO,
			row[0].data(), col[0].data(), val[0].data(), val[0].size(),
			row[1].data(), col[1].data(), val[1].data(), val[1].size(),
			row[2].data(), col[2].data(), val[2].data(), val[2].size())) return false;
		guard.release();
		return true;
	}
	bool loadWitness(std::vector<F>& W, std::vector<F>& X, std::string_view path) const
	{
		return local::withMappedFile(path, [&](const void *buf, size_t size) { return loadWitness(W, X, buf, size); });
	}
	/*
		split the witness of snarkjs (.wtns, version 2) into W[numVars] and X[numIO] of shape
		return false if the data is not a .wtns file of this circuit (the satisfiability is not checked)
	*/
	bool loadWitness(std::vector<F>& W, std::vector<F>& X, const void *data, size_t size) const
	{
		const uint8_t *buf = static_cast<const uint8_t*>(data);
		// W and X are of the sizes of shape and the loop is over numWires
		if (uint64_t(shape.numVars) + shape.numIO + 1 != numWires) return false;
		// 1: header, 2: the values
		local::BinSection sec[3];
		if (!local::readBinSections(sec, 3, buf, size, "wtns", 2)) return false;
		if (sec[1].empty() || sec[2].empty()) return false;
		{
			local::Reader r(buf + sec[1].pos, sec[1].size);
			if (r.readU32() != FIELD_BYTE) return false;
			uint8_t prime[FIELD_BYTE];
			if (!r.read(prime, FIELD_BYTE) || !local::isModulusOf<F>(prime)) return false;
			const uint32_t n = r.readU32();
			if (!r.isEnd() || n != numWires) return false;
		}
		if (numWires == 0 || sec[2].size != uint64_t(numWires) * FIELD_BYTE) return false;
		const uint32_t numIO = shape.numIO;
		W.resize(shape.numVars);
		X.resize(numIO);
		const uint8_t *p = buf + sec[2].pos;
		for (uint32_t i = 0; i < numWires; i++) {
			F v;
			bool b;
			v.setArray(&b, p + size_t(i) * FIELD_BYTE, FIELD_BYTE);
			if (!b) return false;
			if (i == 0) {
				if (!v.isOne()) return false;
			} else if (i <= numIO) {
				X[i - 1] = v;
			} else {
				W[i - numIO - 1] = v;
			}
		}
		return true;
	}
private:
	static uint32_t wireToCol(uint32_t wire, uint32_t numVars, uint32_t numIO)
	{
		// (W, u, X): W = [0, numVars), u = numVars, X[i] = numVars + 1 + i
		return wire <= numIO ? numVars + wire : wire - numIO - 1;
	}
};

typedef CircomR1CST<mcl::Fr> CircomR1CS;

} // mzkp
