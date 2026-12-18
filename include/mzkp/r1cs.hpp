#pragma once
/**
	@file
	@brief (relaxed) R1CS, Pedersen vector commitment and the engines of the BN254 / Grumpkin (or BN382 / Grumpkin382) cycle for Nova
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/config.hpp>
#include <mcl/bn.hpp>
#include <cybozu/sha2.hpp>
#include <mzkp/parallel.hpp>
#include <mzkp/random.hpp>
#include <mzkp/pool.hpp>
#include <vector>
#include <atomic>
#include <algorithm>
#include <string.h>
#include <string_view>
#include <stdint.h>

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

namespace local {

// [lambda] P == (beta x, y) for the base point of E
template<class E>
inline bool checkGLV()
{
	typedef typename E::Point G;
	G P = E::getBasePoint();
	P.normalize();
	G Q;
	G::mul(Q, P, E::glvLambda());
	G R = P;
	R.x *= E::glvBeta();
	return !P.isZero() && Q == R;
}

} // mzkp::local

/*
	initialize the cycle fixed by MCL_USE_GRUMPKIN (Fp, Fr, G1, G2, GT of the BN curve and GG), and register the parallel-for of mzkp to the MSM of mcl
	MCL_USE_GRUMPKIN=0: initialize only the pairing curve (MZKP_CURVE)
*/
inline void init(bool *pb)
{
#if MCL_USE_GRUMPKIN != 0
	mcl::initGrumpkin(pb);
	if (!*pb) return;
	registerMclParallelFor();
	*pb = local::checkGLV<BnEngine>() && local::checkGLV<GrumpkinEngine>();
#else
#if MZKP_CURVE == 1
	mcl::initPairing(pb, mcl::BN_SNARK1);
#elif MZKP_CURVE == 2
	mcl::initPairing(pb, mcl::BN382);
#else
	mcl::initPairing(pb, mcl::BLS12_381);
	if (!*pb) return;
	/*
		The serialized form of Fr, Fp, G1 and G2 is that of Ethereum (big endian) and
		hashAndMapToG1/G2 without a DST are hash_to_curve of RFC 9380.
	*/
	mcl::Fp::setETHserialization(true);
	mcl::Fr::setETHserialization(true);
	*pb = mcl::setMapToMode(MCL_MAP_TO_MODE_HASH_TO_CURVE);
	if (!*pb) return;
	mcl::verifyOrderG1(true);
	mcl::verifyOrderG2(true);
#endif
	if (!*pb) return;
	registerMclParallelFor();
	*pb = local::checkGLV<BnEngine>();
#endif
}

namespace local {

/*
	digest(32 bytes) -> F
	The top 256 - HASH_BIT bits are cleared so that the value is in [0, 2^HASH_BIT) and fits in both fields of the cycle.
*/
template<class F>
inline void setDigest(F& x, const uint8_t md[32])
{
	uint8_t buf[32];
	memcpy(buf, md, 32);
	buf[31] &= HASH_TOP_MASK;
	bool b;
	x.setArray(&b, buf, 32); // little endian
	assert(b); (void)b;
}

// the serialized size of an element
template<int tag, size_t bit>
inline size_t elemSize(const mcl::FpT<tag, bit>*) { return mcl::FpT<tag, bit>::getByteSize(); }
template<class Fp, class Fr>
inline size_t elemSize(const mcl::EcT<Fp, Fr>*) { return mcl::EcT<Fp, Fr>::getSerializedByteSize(); }

template<class T>
inline bool isFieldElem(const T*) { return false; }
template<int tag, size_t bit>
inline bool isFieldElem(const mcl::FpT<tag, bit>*) { return true; }

/*
	serializer: little endian integers, mcl serialization of the elements, uint64 length + elements for a vector
	buf = 0 only counts the size.
	skeleton = true: a field element is written as a placeholder of one zero byte (the sizes of a proof without its values, spartan/sym.hpp)
*/
struct Writer {
	uint8_t *buf;
	size_t maxSize;
	size_t pos;
	bool ok;
	bool skeleton;
	Writer(void *_buf, size_t _maxSize) : buf(static_cast<uint8_t*>(_buf)), maxSize(_maxSize), pos(0), ok(true), skeleton(false) {}
	void write(const void *p, size_t n)
	{
		if (!ok) return;
		if (buf) {
			if (pos + n > maxSize) {
				ok = false;
				return;
			}
			memcpy(buf + pos, p, n);
		}
		pos += n;
	}
	void writeU32(uint32_t v)
	{
		uint8_t t[4];
		for (size_t i = 0; i < 4; i++) t[i] = uint8_t(v >> (8 * i));
		write(t, 4);
	}
	void writeU64(uint64_t v)
	{
		uint8_t t[8];
		for (size_t i = 0; i < 8; i++) t[i] = uint8_t(v >> (8 * i));
		write(t, 8);
	}
	template<class T>
	void writeElem(const T& x)
	{
		if (skeleton && isFieldElem(static_cast<const T*>(0))) {
			const uint8_t z = 0;
			write(&z, 1);
			return;
		}
		uint8_t t[128];
		size_t n = x.serialize(t, sizeof(t));
		if (n == 0) {
			ok = false;
			return;
		}
		write(t, n);
	}
	template<class T>
	void writeVec(const std::vector<T>& v)
	{
		writeU64(v.size());
		for (size_t i = 0; i < v.size(); i++) writeElem(v[i]);
	}
	void writeU32Vec(const std::vector<uint32_t>& v)
	{
		writeU64(v.size());
		for (size_t i = 0; i < v.size(); i++) writeU32(v[i]);
	}
};

struct Reader {
	const uint8_t *buf;
	size_t size;
	size_t pos;
	bool ok;
	Reader(const void *_buf, size_t _size) : buf(static_cast<const uint8_t*>(_buf)), size(_size), pos(0), ok(true) {}
	size_t remain() const { return size - pos; }
	void fail() { ok = false; }
	// all the bytes are read without an error
	bool isEnd() const { return ok && pos == size; }
	bool read(void *p, size_t n)
	{
		if (!ok) return false;
		if (n > remain()) {
			ok = false;
			return false;
		}
		memcpy(p, buf + pos, n);
		pos += n;
		return true;
	}
	uint32_t readU32()
	{
		uint8_t t[4];
		if (!read(t, 4)) return 0;
		uint32_t v = 0;
		for (size_t i = 0; i < 4; i++) v |= uint32_t(t[i]) << (8 * i);
		return v;
	}
	uint64_t readU64()
	{
		uint8_t t[8];
		if (!read(t, 8)) return 0;
		uint64_t v = 0;
		for (size_t i = 0; i < 8; i++) v |= uint64_t(t[i]) << (8 * i);
		return v;
	}
	template<class T>
	void readElem(T& x)
	{
		if (!ok) return;
		const size_t n = elemSize(static_cast<const T*>(0));
		if (n > remain()) {
			ok = false;
			return;
		}
		size_t m = x.deserialize(buf + pos, n);
		if (m != n) {
			ok = false;
			return;
		}
		pos += n;
	}
	// the length is bounded by the remaining bytes
	size_t readLen(size_t unit)
	{
		uint64_t n = readU64();
		if (!ok) return 0;
		if (unit == 0 || n > remain() / unit) {
			ok = false;
			return 0;
		}
		return size_t(n);
	}
	template<class T>
	void readVec(std::vector<T>& v)
	{
		size_t n = readLen(elemSize(static_cast<const T*>(0)));
		if (!ok) return;
		v.resize(n);
		for (size_t i = 0; i < n; i++) {
			readElem(v[i]);
			if (!ok) return;
		}
	}
	void readU32Vec(std::vector<uint32_t>& v)
	{
		size_t n = readLen(4);
		if (!ok) return;
		v.resize(n);
		for (size_t i = 0; i < n; i++) v[i] = readU32();
	}
};

// the smallest power of two >= n (n >= 1)
inline size_t nextPow2(size_t n)
{
	size_t m = 1;
	while (m < n) m *= 2;
	return m;
}

/*
	out = sum_{i<n} pts[i] sc[i]: the MSM of mcl, which runs its windows and point chunks on the pool (registerMclParallelFor)
*/
template<class G, class F>
inline void msm(G& out, const G *pts, const F *sc, size_t n)
{
	G::mulVecConstRef(out, pts, sc, n);
}

template<class T>
inline void updateVec(cybozu::Sha256& h, const std::vector<T>& v)
{
	uint64_t n = v.size();
	h.update(&n, sizeof(n));
	if (n > 0) h.update(v.data(), sizeof(T) * v.size());
}

} // mzkp::local

/*
	sparse matrix in the CSR format
	numCols is the length of the vector z
*/
namespace local {

/*
	acc += v x, without the multiplication if v = 1 or -1 (minusOne = -1)
	About half of the nonzeros of the R1CS matrices of the bit-oriented circuits are 1 or -1 (SHA-256: 49.6 %, all of C).
	The values are compared by the representation, which is unique (mcl keeps the reduced Montgomery form).
*/
template<class F>
inline void addMulSmall(F& acc, const F& v, const F& x, const F& minusOne)
{
	if (memcmp(&v, &F::one(), sizeof(F)) == 0) {
		acc += x;
	} else if (memcmp(&v, &minusOne, sizeof(F)) == 0) {
		acc -= x;
	} else {
		F t;
		F::mul(t, v, x);
		acc += t;
	}
}

} // mzkp::local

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
		const F minusOne = -1;
		parallelFor(numRows, 1024, [&](size_t begin, size_t end, size_t) {
			for (size_t r = begin; r < end; r++) {
				F s;
				s.clear();
				for (uint32_t k = rowPtr[r]; k < rowPtr[r + 1]; k++) {
					local::addMulSmall(s, val[k], z[colIdx[k]], minusOne);
				}
				y[r] = s;
			}
		});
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
	// the CSR structure is consistent
	bool isValid() const
	{
		if (rowPtr.size() != size_t(numRows) + 1 || rowPtr[0] != 0) return false;
		for (uint32_t r = 0; r < numRows; r++) if (rowPtr[r] > rowPtr[r + 1]) return false;
		if (rowPtr[numRows] != colIdx.size() || colIdx.size() != val.size()) return false;
		for (size_t i = 0; i < colIdx.size(); i++) if (colIdx[i] >= numCols) return false;
		return true;
	}
	/*
		the padded matrix: newRows rows, newCols columns, the columns >= colShiftFrom are shifted by colShift
		(used by R1CSShape::pad to move u and X after the padded W)
	*/
	void getPadded(SparseMatrix& out, uint32_t newRows, uint32_t newCols, uint32_t colShiftFrom, uint32_t colShift) const
	{
		assert(newRows >= numRows);
		out.numRows = newRows;
		out.numCols = newCols;
		out.rowPtr = rowPtr;
		out.rowPtr.resize(newRows + 1, rowPtr[numRows]);
		out.colIdx.resize(colIdx.size());
		for (size_t i = 0; i < colIdx.size(); i++) {
			uint32_t c = colIdx[i];
			out.colIdx[i] = c >= colShiftFrom ? c + colShift : c;
		}
		out.val = val;
	}
	void save(local::Writer& w) const
	{
		w.writeU32(numRows);
		w.writeU32(numCols);
		w.writeU32Vec(rowPtr);
		w.writeU32Vec(colIdx);
		w.writeVec(val);
	}
	void load(local::Reader& r)
	{
		numRows = r.readU32();
		numCols = r.readU32();
		r.readU32Vec(rowPtr);
		r.readU32Vec(colIdx);
		r.readVec(val);
		if (r.ok && !isValid()) r.fail();
	}
};

/*
	Pedersen vector commitment on the group G
	commit(v, r) = sum_{i<n} v[i] gen[i] + r h
	The generators are derived from a label by hash-to-x and try-and-increment (the cofactor of G1 of the BN curves and of Grumpkin is 1).
	BLS12-381: by hash_to_curve of RFC 9380 (the cofactor of G1 is not 1).
*/
template<class G>
struct CommitmentKey {
	typedef typename G::Fr Scalar;
	typedef typename G::Fp Base;
	std::vector<G> gen;
	G h;
	/*
		KZG: gen[i] = tau^i G and kzgG2 = H || tau H || tau^2 H || tau^3 H (serialized G2 points, see KZGSRS::getG2Bytes). empty for a plain Pedersen key.
		The Pedersen commitment with these generators is the KZG commitment of the polynomial whose coefficients are the vector.
	*/
	std::vector<uint8_t> kzgG2;

	size_t size() const { return gen.size(); }
	bool isKZG() const { return !kzgG2.empty(); }
	/*
		generate n generators and h
		label is a domain separator
		return false (and leave the key empty) if derive fails for some generator
	*/
	bool setup(std::string_view label, size_t n)
	{
		kzgG2.clear();
		gen.resize(n);
		G *p = gen.data();
		std::atomic<bool> ok(true);
		parallelFor(n, 256, [&](size_t begin, size_t end, size_t) {
			for (size_t i = begin; i < end; i++) {
				if (!derive(p[i], label, i)) ok = false;
			}
			// affine generators: hashAndMapToG1 of BLS12-381 returns z != 1 and then mulVec of mcl normalizes a copy of them at every call
			G::normalizeVec(p + begin, p + begin, end - begin);
		});
		if (!ok || !derive(h, label, n)) {
			clear();
			return false;
		}
		h.normalize();
		return true;
	}
	/*
		KZG key from the powers of tau: the first n points of tauG1 and h derived from the label (h is not in the SRS)
		return false if the SRS is too short, or (leaving the key empty) if derive fails for h
	*/
	bool setupFromSRS(const std::vector<G>& tauG1, const std::vector<uint8_t>& g2Bytes, size_t n, std::string_view label)
	{
		if (tauG1.size() < n || g2Bytes.empty()) return false;
		gen.assign(tauG1.begin(), tauG1.begin() + n);
		if (!derive(h, label, n)) {
			clear();
			return false;
		}
		kzgG2 = g2Bytes;
		return true;
	}
	/*
		extend to n generators (the first generators are unchanged)
		return false (and leave the key empty) if derive fails for some generator
	*/
	bool extend(std::string_view label, size_t n)
	{
		assert(!isKZG());
		if (n <= gen.size()) return true;
		size_t old = gen.size();
		gen.resize(n);
		for (size_t i = old; i < n; i++) {
			if (!derive(gen[i], label, i)) {
				clear();
				return false;
			}
		}
		G::normalizeVec(gen.data() + old, gen.data() + old, n - old);
		return true;
	}
	/*
		out = sum_{i<n} v[i] gen[i] + r h
		return false if n > size()
	*/
	bool commit(G& out, const Scalar *v, size_t n, const Scalar& r) const
	{
		if (n > gen.size()) return false;
		local::msm(out, gen.data(), v, n);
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
	void save(local::Writer& w) const
	{
		w.writeVec(gen);
		w.writeElem(h);
		w.writeU64(kzgG2.size());
		w.write(kzgG2.data(), kzgG2.size());
	}
	void load(local::Reader& r)
	{
		r.readVec(gen);
		r.readElem(h);
		size_t n = r.readLen(1);
		if (!r.ok || n > 1024) {
			r.fail();
			return;
		}
		kzgG2.resize(n);
		r.read(kzgG2.data(), n);
	}
	bool operator==(const CommitmentKey& rhs) const { return gen == rhs.gen && h == rhs.h && kzgG2 == rhs.kzgG2; }
	void update(cybozu::Sha256& hash) const
	{
		uint64_t n = gen.size();
		hash.update(&n, sizeof(n));
		uint64_t k = kzgG2.size();
		hash.update(&k, sizeof(k));
		if (k > 0) hash.update(kzgG2.data(), kzgG2.size());
		uint8_t buf[128];
		for (size_t i = 0; i < gen.size(); i++) {
			size_t m = gen[i].serialize(buf, sizeof(buf));
			hash.update(buf, m);
		}
		size_t m = h.serialize(buf, sizeof(buf));
		hash.update(buf, m);
	}
	/*
		the number of trials of derive for one generator
		A trial fails with probability about 1/2 (negligible for BLS12-381), so the limit is reached with probability about 2^-256:
		it does not change the generators, it only makes derive halt for every label.
	*/
	static constexpr uint32_t DERIVE_MAX_TRY = 256;
	/*
		P = the point whose x is the first valid value of H(label || "mzkp.ck" || i || ctr) for ctr = 0, 1, ..., maxTry - 1
		return false (P is zero) if no trial gives a valid point
		y is the even one of the two square roots
		BLS12-381: P = hash_to_curve(label || i (8 bytes, little endian) || ctr (4 bytes, little endian)) of the suite BLS12381G1_XMD:SHA-256_SSWU_RO_
		with the DST "MZKP-CK-V01-CS01-with-BLS12381G1_XMD:SHA-256_SSWU_RO_" (ctr is 0 unless P is zero).
		A point on the curve is not in the subgroup of the order r in general, so try-and-increment without clearing the cofactor can not be used.
	*/
	static bool derive(G& P, std::string_view label, size_t i, uint32_t maxTry = DERIVE_MAX_TRY)
	{
#if MZKP_CURVE == 3
		static const char dst[] = "MZKP-CK-V01-CS01-with-BLS12381G1_XMD:SHA-256_SSWU_RO_";
		const size_t labelSize = label.size();
		std::vector<uint8_t> msg(labelSize + 8 + 4);
		memcpy(msg.data(), label.data(), labelSize);
		for (size_t k = 0; k < 8; k++) msg[labelSize + k] = uint8_t(uint64_t(i) >> (8 * k));
		for (uint32_t ctr = 0; ctr < maxTry; ctr++) {
			for (size_t k = 0; k < 4; k++) msg[labelSize + 8 + k] = uint8_t(ctr >> (8 * k));
			mcl::hashAndMapToG1(P, msg.data(), msg.size(), dst, sizeof(dst) - 1);
			if (!P.isZero()) return true;
		}
#else
		cybozu::Sha256 hash;
		const uint64_t idx = i;
		for (uint32_t ctr = 0; ctr < maxTry; ctr++) {
			uint8_t md[32];
			hash.clear();
			hash.update(label.data(), label.size());
			hash.update("mzkp.ck", 7);
			hash.update(&idx, sizeof(idx));
			hash.digest(md, sizeof(md), &ctr, sizeof(ctr));
			Base x, y;
			x.setArrayMask(md, 32);
			if (G::getYfromX(y, x, false)) {
				bool b;
				P.set(&b, x, y, true);
				if (b && !P.isZero()) return true;
			}
		}
#endif
		P.clear();
		return false;
	}
private:
	// empty the key so that a caller which ignores the failure can not use a partial key
	void clear()
	{
		gen.clear();
		h.clear();
		kzgG2.clear();
	}
};

/*
	Az, Bz, Cz of z = (W, u, X) (the length is numCons of the shape)
	The prover passes them from one step to the next to avoid recomputing them (they are linear in z):
	a function which takes a pointer to R1CSProducts computes them into it if it is empty and uses them otherwise.
*/
template<class F>
struct R1CSProducts {
	std::vector<F> Az, Bz, Cz;
	R1CSProducts() {}
	// the buffers are returned to the pool (mzkp/pool.hpp) and the copy takes them from the pool
	~R1CSProducts() { clear(); }
	R1CSProducts(const R1CSProducts& rhs) { *this = rhs; }
	R1CSProducts(R1CSProducts&&) = default;
	R1CSProducts& operator=(const R1CSProducts& rhs)
	{
		if (this != &rhs) {
			local::poolCopy(Az, rhs.Az);
			local::poolCopy(Bz, rhs.Bz);
			local::poolCopy(Cz, rhs.Cz);
		}
		return *this;
	}
	R1CSProducts& operator=(R1CSProducts&& rhs)
	{
		if (this != &rhs) {
			clear();
			Az.swap(rhs.Az);
			Bz.swap(rhs.Bz);
			Cz.swap(rhs.Cz);
		}
		return *this;
	}
	bool empty() const { return Az.empty(); }
	bool isSize(size_t n) const { return Az.size() == n && Bz.size() == n && Cz.size() == n; }
	// empty with the capacity of n (for ConstraintSystem::rec, which appends the values)
	void reserve(size_t n)
	{
		local::poolTake(Az, n);
		local::poolTake(Bz, n);
		local::poolTake(Cz, n);
		Az.clear();
		Bz.clear();
		Cz.clear();
	}
	// empty (the buffers go back to the pool)
	void clear()
	{
		local::poolGive(Az);
		local::poolGive(Bz);
		local::poolGive(Cz);
	}
	// this += r rhs (the products of z1 + r z2)
	void addMul(const R1CSProducts& rhs, const F& r)
	{
		assert(rhs.isSize(Az.size()) && isSize(Az.size()));
		F *pa = Az.data();
		F *pb = Bz.data();
		F *pc = Cz.data();
		const F *qa = rhs.Az.data();
		const F *qb = rhs.Bz.data();
		const F *qc = rhs.Cz.data();
		parallelFor(Az.size(), local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			F t;
			for (size_t i = begin; i < end; i++) {
				F::mul(t, qa[i], r);
				pa[i] += t;
				F::mul(t, qb[i], r);
				pb[i] += t;
				F::mul(t, qc[i], r);
				pc[i] += t;
			}
		});
	}
};

/*
	R1CS shape: the matrices A, B, C
	z = (W[numVars], u, X[numIO]) and the constraint is (A z) o (B z) = u (C z) + E
	the column index: [0, numVars) = W, numVars = u (1 for a strict instance), (numVars, numVars + numIO] = X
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
		local::poolTake(z, numCols());
		for (uint32_t i = 0; i < numVars; i++) z[i] = W[i];
		z[numVars] = u;
		for (uint32_t i = 0; i < numIO; i++) z[numVars + 1 + i] = X[i];
	}
	// Az, Bz, Cz
	void mulVec(std::vector<F>& Az, std::vector<F>& Bz, std::vector<F>& Cz, const std::vector<F>& z) const
	{
		assert(z.size() == numCols());
		local::poolTake(Az, numCons);
		local::poolTake(Bz, numCons);
		local::poolTake(Cz, numCons);
		A.mulVec(Az.data(), z.data());
		B.mulVec(Bz.data(), z.data());
		C.mulVec(Cz.data(), z.data());
	}
	// numCons of the padded shape (getPadded)
	size_t paddedNumCons() const { return local::nextPow2((std::max<size_t>)(local::nextPow2(numVars), numCons)); }
	// Az, Bz, Cz of z = (W, u, X): the capacity is that of the padded shape, so the SNARK extends them without a reallocation
	void mulVec(R1CSProducts<F>& out, const F *W, const F& u, const F *X) const
	{
		std::vector<F> z;
		local::PoolGuard<F> gz(z);
		makeZ(z, W, u, X);
		const size_t cap = paddedNumCons();
		local::poolTake(out.Az, cap);
		local::poolTake(out.Bz, cap);
		local::poolTake(out.Cz, cap);
		mulVec(out.Az, out.Bz, out.Cz, z);
	}
	/*
		check (Az) o (Bz) = u (Cz) + E for z = (W, u, X)
		E = 0 if E is null
		abc (optional) receives Az, Bz, Cz
	*/
	bool isSatZ(const F *W, const F& u, const F *X, const F *E, R1CSProducts<F> *abc = 0) const
	{
		R1CSProducts<F> tmp;
		if (abc == 0) abc = &tmp;
		abc->clear();
		mulVec(*abc, W, u, X);
		const std::vector<F>& Az = abc->Az;
		const std::vector<F>& Bz = abc->Bz;
		const std::vector<F>& Cz = abc->Cz;
		for (uint32_t i = 0; i < numCons; i++) {
			F lhs, rhs;
			F::mul(lhs, Az[i], Bz[i]);
			F::mul(rhs, u, Cz[i]);
			if (E) rhs += E[i];
			if (lhs != rhs) return false;
		}
		return true;
	}
	/*
		the padded shape for Spartan: numVars and numCons are powers of two (numCons >= numVars as in microsoft/Nova)
		The columns of u and X are moved after the padded W, so a witness padded by zeros satisfies the padded shape with the same u, X and commitments.
	*/
	void getPadded(R1CSShape& out) const
	{
		const uint32_t numVarsP = uint32_t(local::nextPow2(numVars));
		const uint32_t numConsP = uint32_t(local::nextPow2((std::max<size_t>)(numVarsP, numCons)));
		out.numCons = numConsP;
		out.numVars = numVarsP;
		out.numIO = numIO;
		const uint32_t shift = numVarsP - numVars;
		A.getPadded(out.A, numConsP, out.numCols(), numVars, shift);
		B.getPadded(out.B, numConsP, out.numCols(), numVars, shift);
		C.getPadded(out.C, numConsP, out.numCols(), numVars, shift);
	}
	bool isPadded() const
	{
		return local::nextPow2(numVars) == numVars && local::nextPow2(numCons) == numCons && numCons >= numVars;
	}
	size_t nnz() const { return A.nnz() + B.nnz() + C.nnz(); }
	// the size N of the preprocessing (Spark) representation: pow2(max(nnz, 2 numVars, numCons))
	size_t sparkSize() const
	{
		return local::nextPow2((std::max<size_t>)(nnz(), (std::max<size_t>)(2 * size_t(numVars), numCons)));
	}
	// the COO entries (row, col, val) of M in the row order
	static void getCOO(std::vector<uint32_t>& row, std::vector<uint32_t>& col, std::vector<F>& val, const SparseMatrix<F>& M)
	{
		row.clear();
		col.clear();
		val.clear();
		for (uint32_t r = 0; r < M.numRows; r++) {
			for (uint32_t k = M.rowPtr[r]; k < M.rowPtr[r + 1]; k++) {
				row.push_back(r);
				col.push_back(M.colIdx[k]);
				val.push_back(M.val[k]);
			}
		}
	}
	// digest of the shape: H(numCons, numVars, numIO, A, B, C) truncated to HASH_BIT bits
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
	bool isValid() const
	{
		const uint32_t n = numCols();
		return A.numRows == numCons && A.numCols == n && B.numRows == numCons && B.numCols == n && C.numRows == numCons && C.numCols == n;
	}
	void save(local::Writer& w) const
	{
		w.writeU32(numCons);
		w.writeU32(numVars);
		w.writeU32(numIO);
		A.save(w);
		B.save(w);
		C.save(w);
	}
	void load(local::Reader& r)
	{
		numCons = r.readU32();
		numVars = r.readU32();
		numIO = r.readU32();
		A.load(r);
		B.load(r);
		C.load(r);
		if (r.ok && !isValid()) r.fail();
	}
};

/*
	strict instance: u = 1, E = 0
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
	void save(local::Writer& w) const
	{
		w.writeElem(commW);
		w.writeVec(X);
	}
	void load(local::Reader& r)
	{
		r.readElem(commW);
		r.readVec(X);
	}
};

template<class E>
struct R1CSWitness {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	std::vector<F> W;
	F rW; // blinding factor of commW
	R1CSWitness() {}
	// the buffer of W is returned to the pool (mzkp/pool.hpp) and the copy takes it from the pool
	~R1CSWitness() { local::poolGive(W); }
	R1CSWitness(const R1CSWitness& rhs) { *this = rhs; }
	R1CSWitness(R1CSWitness&&) = default;
	R1CSWitness& operator=(const R1CSWitness& rhs)
	{
		if (this != &rhs) {
			local::poolCopy(W, rhs.W);
			rW = rhs.rW;
		}
		return *this;
	}
	R1CSWitness& operator=(R1CSWitness&& rhs)
	{
		if (this != &rhs) {
			local::poolGive(W);
			W.swap(rhs.W);
			rW = rhs.rW;
		}
		return *this;
	}
	void clear()
	{
		W.clear();
		rW.clear();
	}
	bool commit(G& commW, const CommitmentKey<G>& ck) const
	{
		return ck.commit(commW, W, rW);
	}
	bool operator==(const R1CSWitness& rhs) const { return W == rhs.W && rW == rhs.rW; }
	void save(local::Writer& w) const
	{
		w.writeVec(W);
		w.writeElem(rW);
	}
	void load(local::Reader& r)
	{
		r.readVec(W);
		r.readElem(rW);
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
	// the trivially satisfiable instance: commW = commE = 0, X = 0, u = 0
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
	// remove the blinding factors: commW -= rW h, commE -= rE h
	void derandomize(const G& h, const F& rW, const F& rE)
	{
		G t;
		G::mul(t, h, rW);
		commW -= t;
		G::mul(t, h, rE);
		commE -= t;
	}
	bool operator==(const RelaxedR1CSInstance& rhs) const
	{
		return commW == rhs.commW && commE == rhs.commE && X == rhs.X && u == rhs.u;
	}
	void save(local::Writer& w) const
	{
		w.writeElem(commW);
		w.writeElem(commE);
		w.writeVec(X);
		w.writeElem(u);
	}
	void load(local::Reader& r)
	{
		r.readElem(commW);
		r.readElem(commE);
		r.readVec(X);
		r.readElem(u);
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
	RelaxedR1CSWitness() {}
	// the buffers are returned to the pool (mzkp/pool.hpp) and the copy takes them from the pool
	~RelaxedR1CSWitness()
	{
		local::poolGive(W);
		local::poolGive(E_);
	}
	RelaxedR1CSWitness(const RelaxedR1CSWitness& rhs) { *this = rhs; }
	RelaxedR1CSWitness(RelaxedR1CSWitness&&) = default;
	RelaxedR1CSWitness& operator=(const RelaxedR1CSWitness& rhs)
	{
		if (this != &rhs) {
			local::poolCopy(W, rhs.W);
			rW = rhs.rW;
			local::poolCopy(E_, rhs.E_);
			rE = rhs.rE;
		}
		return *this;
	}
	RelaxedR1CSWitness& operator=(RelaxedR1CSWitness&& rhs)
	{
		if (this != &rhs) {
			local::poolGive(W);
			W.swap(rhs.W);
			rW = rhs.rW;
			local::poolGive(E_);
			E_.swap(rhs.E_);
			rE = rhs.rE;
		}
		return *this;
	}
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
		local::poolCopy(W, w.W);
		rW = w.rW;
		local::resizeZero(E_, S.numCons);
		rE.clear();
	}
	// w.W is moved (w.W becomes empty)
	void setFromR1CS(const R1CSShape<F>& S, R1CSWitness<E>&& w)
	{
		W = std::move(w.W);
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
		{
			F *pW = W.data();
			const F *pW2 = w2.W.data();
			parallelFor(W.size(), local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = begin; i < end; i++) {
					F::mul(t, pW2[i], r);
					pW[i] += t;
				}
			});
			F *pE = E_.data();
			const F *pT = T.data();
			parallelFor(E_.size(), local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = begin; i < end; i++) {
					F::mul(t, pT[i], r);
					pE[i] += t;
				}
			});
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
		{
			F *pW = W.data();
			const F *pW2 = w2.W.data();
			parallelFor(W.size(), local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = begin; i < end; i++) {
					F::mul(t, pW2[i], r);
					pW[i] += t;
				}
			});
			F *pE = E_.data();
			const F *pT = T.data();
			const F *pE2 = w2.E_.data();
			parallelFor(E_.size(), local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t;
				for (size_t i = begin; i < end; i++) {
					F::mul(t, pT[i], r);
					pE[i] += t;
					F::mul(t, pE2[i], r2);
					pE[i] += t;
				}
			});
		}
		F::mul(s, w2.rW, r);
		rW += s;
		F::mul(s, rT, r);
		rE += s;
		F::mul(s, w2.rE, r2);
		rE += s;
	}
	// zero-extend W and E to the sizes of the (padded) shape S
	void pad(const R1CSShape<F>& S)
	{
		assert(W.size() <= S.numVars && E_.size() <= S.numCons);
		size_t n = W.size();
		W.resize(S.numVars);
		for (size_t i = n; i < W.size(); i++) W[i].clear();
		n = E_.size();
		E_.resize(S.numCons);
		for (size_t i = n; i < E_.size(); i++) E_[i].clear();
	}
	// take out the blinding factors (rW, rE) and set them to zero
	void derandomize(F& _rW, F& _rE)
	{
		_rW = rW;
		_rE = rE;
		rW.clear();
		rE.clear();
	}
	bool operator==(const RelaxedR1CSWitness& rhs) const
	{
		return W == rhs.W && rW == rhs.rW && E_ == rhs.E_ && rE == rhs.rE;
	}
	void save(local::Writer& w) const
	{
		w.writeVec(W);
		w.writeElem(rW);
		w.writeVec(E_);
		w.writeElem(rE);
	}
	void load(local::Reader& r)
	{
		r.readVec(W);
		r.readElem(rW);
		r.readVec(E_);
		r.readElem(rE);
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
		abc1, abc2 (optional): Az, Bz, Cz of the pairs (see commitTrelaxed)
	*/
	static bool commitT(std::vector<F>& T, G& commT, const Shape& S, const CK& ck,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const R1CSInstance<E>& U2, const R1CSWitness<E>& w2, const F& rT,
		R1CSProducts<F> *abc1 = 0, R1CSProducts<F> *abc2 = 0)
	{
		F one = 1;
		return commitTgeneric(T, commT, S, ck, w1.W.data(), U1.u, U1.X.data(), w2.W.data(), one, U2.X.data(), rT, abc1, abc2);
	}
	/*
		a uniformly random satisfying relaxed pair: Z = (W, u, X) random, E = AZ o BZ - u CZ, rW and rE random (for the zero-knowledge folding)
		abc (optional) receives AZ, BZ, CZ
		zeroX: X = 0 instead of random (W and u are still random ; see DirectSNARK)
		numRandomX: the last numRandomX elements of X are random even if zeroX (see HiddenInputSNARK)
	*/
	static bool sampleRandomInstanceWitness(RelaxedR1CSInstance<E>& U, RelaxedR1CSWitness<E>& w, const Shape& S, const CK& ck, R1CSProducts<F> *abc = 0, bool zeroX = false, size_t numRandomX = 0)
	{
		local::poolTake(w.W, S.numVars);
		// the size of the circuit: one seed of the OS expanded by AES-CTR (mzkp/random.hpp)
		if (!local::fillRandom(w.W.data(), w.W.size())) return false;
		U.u.setByCSPRNG();
		U.X.resize(S.numIO);
		for (size_t i = 0; i < U.X.size(); i++) {
			if (zeroX && i + numRandomX < U.X.size()) {
				U.X[i].clear();
			} else {
				U.X[i].setByCSPRNG();
			}
		}
		R1CSProducts<F> tmp;
		if (abc == 0) abc = &tmp;
		abc->clear();
		S.mulVec(*abc, w.W.data(), U.u, U.X.data());
		local::poolTake(w.E_, S.numCons);
		{
			const F *Az = abc->Az.data();
			const F *Bz = abc->Bz.data();
			const F *Cz = abc->Cz.data();
			const F& u = U.u;
			F *pE = w.E_.data();
			parallelFor(S.numCons, local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
				F t, s2;
				for (size_t i = begin; i < end; i++) {
					F::mul(t, Az[i], Bz[i]);
					F::mul(s2, u, Cz[i]);
					F::sub(pE[i], t, s2);
				}
			});
		}
		w.rW.setByCSPRNG();
		w.rE.setByCSPRNG();
		return w.commit(U.commW, U.commE, ck);
	}
	/*
		cross term of two relaxed pairs
		abc1, abc2 (optional): Az, Bz, Cz of the pairs ; used if they are set (the caller guarantees that they are those of the pairs), computed into them if they are empty
	*/
	static bool commitTrelaxed(std::vector<F>& T, G& commT, const Shape& S, const CK& ck,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSWitness<E>& w1,
		const RelaxedR1CSInstance<E>& U2, const RelaxedR1CSWitness<E>& w2, const F& rT,
		R1CSProducts<F> *abc1 = 0, R1CSProducts<F> *abc2 = 0)
	{
		return commitTgeneric(T, commT, S, ck, w1.W.data(), U1.u, U1.X.data(), w2.W.data(), U2.u, U2.X.data(), rT, abc1, abc2);
	}
private:
	static bool commitTgeneric(std::vector<F>& T, G& commT, const Shape& S, const CK& ck,
		const F *W1, const F& u1, const F *X1, const F *W2, const F& u2, const F *X2, const F& rT,
		R1CSProducts<F> *abc1 = 0, R1CSProducts<F> *abc2 = 0)
	{
		R1CSProducts<F> tmp1, tmp2;
		if (abc1 == 0) abc1 = &tmp1;
		if (abc2 == 0) abc2 = &tmp2;
		if (!abc1->isSize(S.numCons)) {
			abc1->clear();
			S.mulVec(*abc1, W1, u1, X1);
		}
		if (!abc2->isSize(S.numCons)) {
			abc2->clear();
			S.mulVec(*abc2, W2, u2, X2);
		}
		const F *Az1 = abc1->Az.data();
		const F *Bz1 = abc1->Bz.data();
		const F *Cz1 = abc1->Cz.data();
		const F *Az2 = abc2->Az.data();
		const F *Bz2 = abc2->Bz.data();
		const F *Cz2 = abc2->Cz.data();
		local::poolTake(T, S.numCons);
		F *pT = T.data();
		parallelFor(S.numCons, local::VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
			F t, s;
			for (size_t i = begin; i < end; i++) {
				F::mul(t, Az1[i], Bz2[i]);
				F::mul(s, Az2[i], Bz1[i]);
				t += s;
				F::mul(s, u1, Cz2[i]);
				t -= s;
				F::mul(s, u2, Cz1[i]);
				F::sub(pT[i], t, s);
			}
		});
		return ck.commit(commT, T, rT);
	}
};

/*
	a random satisfying relaxed pair made in advance (R1CS::sampleRandomInstanceWitness, which costs two MSMs and does not depend on the witness to prove).
	The zero-knowledge provers (DirectSNARK, CompressedSNARK) fold it into the pair to prove.
	A pair must be used only once (two proofs with the same pair reveal the witnesses), so take() moves it out and clears this object.
	For the same reason it can not be copied, and the source of a move becomes not ready.
*/
template<class E>
struct RandomRelaxedPair {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	RelaxedR1CSInstance<E> U;
	RelaxedR1CSWitness<E> W;
	bool ready;
	RandomRelaxedPair() : ready(false) {}
	RandomRelaxedPair(const RandomRelaxedPair&) = delete;
	RandomRelaxedPair& operator=(const RandomRelaxedPair&) = delete;
	RandomRelaxedPair(RandomRelaxedPair&& rhs) noexcept
		: U(std::move(rhs.U)), W(std::move(rhs.W)), ready(rhs.ready)
	{
		rhs.clear();
	}
	RandomRelaxedPair& operator=(RandomRelaxedPair&& rhs) noexcept
	{
		if (this != &rhs) {
			U = std::move(rhs.U);
			W = std::move(rhs.W);
			ready = rhs.ready;
			rhs.clear();
		}
		return *this;
	}
	void clear()
	{
		U = RelaxedR1CSInstance<E>();
		W = RelaxedR1CSWitness<E>();
		ready = false;
	}
	bool make(const R1CSShape<F>& S, const CommitmentKey<G>& ck, bool zeroX = false)
	{
		ready = R1CS<E>::sampleRandomInstanceWitness(U, W, S, ck, 0, zeroX);
		if (!ready) clear();
		return ready;
	}
	// move the pair to (outU, outW) ; false if it is not ready or it is not for S (then nothing is changed)
	bool take(RelaxedR1CSInstance<E>& outU, RelaxedR1CSWitness<E>& outW, const R1CSShape<F>& S)
	{
		if (!ready) return false;
		if (W.W.size() != S.numVars || W.E_.size() != S.numCons || U.X.size() != S.numIO) return false;
		outU = std::move(U);
		outW = std::move(W);
		clear();
		return true;
	}
};

} // mzkp
