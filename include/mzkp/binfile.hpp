#pragma once
/**
	@file
	@brief helpers for the binary files of iden3 / snarkjs (.r1cs, .wtns, .zkey, .ptau)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The fields of the files must be those of the build (the byte sizes are FIELD_BYTE for Fr and BASE_BYTE for Fp).
*/
#include <mzkp/r1cs.hpp>
#ifdef MZKP_DONT_USE_MMAP
#include <stdio.h>
#include <vector>
#else
#include <cybozu/mmap.hpp>
#endif
#include <string>
#include <string_view>

namespace mzkp {

namespace local {

/*
	call f(buf, size) with the read-only mapping of the file
	return false if the file can not be opened or an exception is thrown (by cybozu::Mmap, f or out of memory)
	MZKP_DONT_USE_MMAP: the whole file is read into memory instead of the mapping.
*/
template<class Func>
inline bool withMappedFile(std::string_view path, const Func& f)
{
#ifdef MZKP_DONT_USE_MMAP
	FILE *fp = fopen(std::string(path).c_str(), "rb"); // path may not be terminated by 0
	if (fp == NULL) return false;
	bool ok = false;
	try {
		size_t size = 0;
		std::vector<uint8_t> buf;
		for (;;) {
			const size_t CHUNK = size_t(1) << 20;
			if (buf.size() - size < CHUNK) buf.resize(buf.size() + (std::max)(CHUNK, buf.size()));
			const size_t n = fread(buf.data() + size, 1, buf.size() - size, fp);
			if (n == 0) break;
			size += n;
		}
		ok = ferror(fp) == 0;
		fclose(fp);
		fp = NULL;
		if (ok) ok = f(static_cast<const void*>(buf.data()), size);
	} catch (...) {
		ok = false;
	}
	if (fp) fclose(fp);
	return ok;
#else
	try {
		cybozu::Mmap m{std::string(path)}; // path may not be terminated by 0
		if (!m.isValid()) return false;
		return f(static_cast<const void*>(m.get()), size_t(m.size()));
	} catch (...) {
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

// find the sections of id < maxId (the first one if duplicated). The file must end at the end of the last section.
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
	return r.isEnd();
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

// the byte sizes of the files of snarkjs: Fr (n8r), Fp (n8q), a point of G1 and G2
static const size_t ZK_FR_BYTE = FIELD_BYTE;
static const size_t ZK_FP_BYTE = BASE_BYTE;
static const size_t ZK_G1_BYTE = ZK_FP_BYTE * 2;
static const size_t ZK_G2_BYTE = ZK_FP_BYTE * 4;

/*
	an Fp of the files of snarkjs: Montgomery form (R = 2^(8 n8q)) little endian, x = v Rinv
*/
struct MontConv {
	mcl::Fp R, Rinv;
	mcl::Fr frR2, frRinv2; // R^2 and 1 / R^2 of Fr
	MontConv()
	{
		mcl::Fp::pow(R, mcl::Fp(2), 8 * ZK_FP_BYTE);
		mcl::Fp::inv(Rinv, R);
		mcl::Fr::pow(frR2, mcl::Fr(2), 8 * ZK_FR_BYTE * 2);
		mcl::Fr::inv(frRinv2, frR2);
	}
	// p[n] = the little endian of x
	template<class F>
	static void writeLE(uint8_t *p, const F& x, size_t n)
	{
		memset(p, 0, n);
		x.getLittleEndian(p, n);
	}
	void writeFp(uint8_t *p, const mcl::Fp& x) const
	{
		writeLE(p, x * R, ZK_FP_BYTE);
	}
	void writeCoeff(uint8_t *p, const mcl::Fr& x) const
	{
		writeLE(p, x * frR2, ZK_FR_BYTE);
	}
	// p[ZK_G1_BYTE]
	void writeG1(uint8_t *p, const mcl::G1& P) const
	{
		if (P.isZero()) {
			memset(p, 0, ZK_G1_BYTE);
			return;
		}
		mcl::G1 Q = P;
		Q.normalize();
		writeFp(p, Q.x);
		writeFp(p + ZK_FP_BYTE, Q.y);
	}
	// p[ZK_G2_BYTE]
	void writeG2(uint8_t *p, const mcl::G2& P) const
	{
		if (P.isZero()) {
			memset(p, 0, ZK_G2_BYTE);
			return;
		}
		mcl::G2 Q = P;
		Q.normalize();
		writeFp(p, Q.x.a);
		writeFp(p + ZK_FP_BYTE, Q.x.b);
		writeFp(p + ZK_FP_BYTE * 2, Q.y.a);
		writeFp(p + ZK_FP_BYTE * 3, Q.y.b);
	}
	bool readFp(mcl::Fp& x, const uint8_t *p) const
	{
		bool b;
		x.setArray(&b, p, ZK_FP_BYTE);
		if (!b) return false;
		x *= Rinv;
		return true;
	}
	// a coefficient of the section 4 of .zkey: v = x R^2
	bool readCoeff(mcl::Fr& x, const uint8_t *p) const
	{
		bool b;
		x.setArray(&b, p, ZK_FR_BYTE);
		if (!b) return false;
		x *= frRinv2;
		return true;
	}
	// x || y (ZK_G1_BYTE bytes). (0, 0) is the point at infinity
	bool readG1(mcl::G1& P, const uint8_t *p) const
	{
		mcl::Fp x, y;
		if (!readFp(x, p) || !readFp(y, p + ZK_FP_BYTE)) return false;
		if (x.isZero() && y.isZero()) {
			P.clear();
			return true;
		}
		bool b;
		P.set(&b, x, y);
		return b;
	}
	/*
		x.a || x.b || y.a || y.b (ZK_G2_BYTE bytes)
		verifyOrder: false = only the equation of the curve is checked (for the points of the proving key: the check of the order is slow)
	*/
	bool readG2(mcl::G2& P, const uint8_t *p, bool verifyOrder = true) const
	{
		mcl::Fp2 x, y;
		if (!readFp(x.a, p) || !readFp(x.b, p + ZK_FP_BYTE) || !readFp(y.a, p + ZK_FP_BYTE * 2) || !readFp(y.b, p + ZK_FP_BYTE * 3)) return false;
		if (x.isZero() && y.isZero()) {
			P.clear();
			return true;
		}
		bool b;
		P.set(&b, x, y, false);
		if (!mcl::ec::isValidAffine(P) || (verifyOrder && !P.isValidOrder())) {
			P.clear();
			return false;
		}
		return true;
	}
};

} // mzkp::local

} // mzkp
