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
	The files are mapped by cybozu::Mmap (cybozu/mmap.hpp, which includes <windows.h> on Windows), so this header is not included by mzkp.hpp.

	usage:
	  CircomR1CS r1cs;
	  r1cs.load("circuit.r1cs");
	  DirectPublicParams pp;
	  pp.setup(r1cs.shape);
	  std::vector<Fr> W, X;
	  r1cs.loadWitness(W, X, "witness.wtns");
	  ds.prove(pp, pk, W, X);
*/
#include <mzkp/r1cs.hpp>
#include <cybozu/mmap.hpp>
#include <string>

namespace mzkp {

namespace local {

/*
	call f(buf, size) with the read-only mapping of the file
	return false if the file can not be opened (cybozu::Mmap throws cybozu::Exception unless CYBOZU_DONT_USE_EXCEPTION is defined)
*/
template<class Func>
inline bool withMappedFile(const char *path, const Func& f)
{
#ifndef CYBOZU_DONT_USE_EXCEPTION
	try {
#endif
		const std::string name(path);
		cybozu::Mmap m(name);
		if (!m.isValid()) return false;
		return f(static_cast<const void*>(m.get()), size_t(m.size()));
#ifndef CYBOZU_DONT_USE_EXCEPTION
	} catch (cybozu::Exception&) {
		return false;
	}
#endif
}

// a section of the binary file format of iden3 (magic, version, nSections, { id (u32), size (u64), data })
struct BinSection {
	size_t pos;
	size_t size;
	BinSection() : pos(0), size(0) {}
	bool empty() const { return pos == 0; }
};

// find the sections of id < maxId (the first one if duplicated)
inline bool readBinSections(BinSection *sec, uint32_t maxId, const uint8_t *buf, size_t size, const char *magic, uint32_t version)
{
	Reader r(buf, size);
	uint8_t m[4];
	if (!r.read(m, 4) || memcmp(m, magic, 4) != 0) return false;
	if (r.readU32() != version) return false;
	const uint32_t n = r.readU32();
	for (uint32_t i = 0; i < n; i++) {
		const uint32_t id = r.readU32();
		const uint64_t len = r.readU64();
		if (!r.ok || len > r.remain()) return false;
		if (id < maxId && sec[id].empty()) {
			sec[id].pos = r.pos;
			sec[id].size = size_t(len);
		}
		r.pos += size_t(len);
	}
	return r.ok;
}

// true if p[n] (little endian) is the characteristic of F (n <= MAX_FIELD_BYTE)
template<class F>
inline bool isModulusOf(const uint8_t *p, size_t n = FIELD_BYTE)
{
	// p - 1 = -1 in F (p is odd)
	if ((p[0] & 1) == 0 || n > MAX_FIELD_BYTE) return false;
	uint8_t t[MAX_FIELD_BYTE];
	memcpy(t, p, n);
	t[0]--;
	F x;
	bool b;
	x.setArray(&b, t, n);
	return b && x == F(-1);
}

} // mzkp::local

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
	bool load(const char *path)
	{
		return local::withMappedFile(path, [&](const void *buf, size_t size) { return load(buf, size); });
	}
	/*
		return false if the data is not an .r1cs file of the field F or it is broken
	*/
	bool load(const void *data, size_t size)
	{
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
			if (!r.ok) return false;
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
			if (!r.ok) return false;
		}
		return shape.set(numCons, numVars, numIO,
			row[0].data(), col[0].data(), val[0].data(), val[0].size(),
			row[1].data(), col[1].data(), val[1].data(), val[1].size(),
			row[2].data(), col[2].data(), val[2].data(), val[2].size());
	}
	bool loadWitness(std::vector<F>& W, std::vector<F>& X, const char *path) const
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
			if (!r.ok || n != numWires) return false;
		}
		if (numWires == 0 || sec[2].size / FIELD_BYTE != numWires) return false;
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
