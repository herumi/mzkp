#pragma once
/**
	@file
	@brief the KZG structured reference string (powers of tau) of BN254 for HyperKZG
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mnova/r1cs.hpp>
#include <stdio.h>
#include <string>

namespace mnova {

/*
	tauG1[i] = tau^i G (i < n), g2 = H (the generator of G2), tauG2 = tau H, tau2G2 = tau^2 H, tau3G2 = tau^3 H
	(tau^2 H and tau^3 H are used only by HyperKZGc1)
	The commitment key of the BN254 side uses tauG1 as the Pedersen generators, so the Pedersen commitments are KZG commitments.
*/
struct KZGSRS {
	std::vector<mcl::G1> tauG1;
	mcl::G2 g2;
	mcl::G2 tauG2;
	mcl::G2 tau2G2;
	mcl::G2 tau3G2;
	static const size_t G2_NUM = 4;

	size_t size() const { return tauG1.size(); }
	// H || tau H || tau^2 H || tau^3 H (compressed) for CommitmentKey::kzgG2
	void getG2Bytes(std::vector<uint8_t>& out) const
	{
		const size_t n = mcl::G2::getSerializedByteSize();
		const mcl::G2 *Qs[G2_NUM] = { &g2, &tauG2, &tau2G2, &tau3G2 };
		out.resize(G2_NUM * n);
		for (size_t k = 0; k < G2_NUM; k++) {
			size_t m = Qs[k]->serialize(out.data() + k * n, n);
			assert(m == n); (void)m;
		}
	}
	/*
		out[k] = tau^k H for k < num (num <= 4)
		in has four points. A key made before tau^2 H, tau^3 H were added has two points, and it is accepted if num <= 2.
	*/
	static bool parseG2Bytes(mcl::G2 *out, size_t num, const std::vector<uint8_t>& in)
	{
		const size_t n = mcl::G2::getSerializedByteSize();
		if (num > G2_NUM || (in.size() != G2_NUM * n && in.size() != 2 * n) || in.size() < num * n) return false;
		for (size_t k = 0; k < num; k++) {
			if (out[k].deserialize(in.data() + k * n, n) != n || out[k].isZero()) return false;
		}
		return true;
	}
	/*
		INSECURE setup for tests : tau is a random (or given) scalar known to this process
		H is derived from a label by hash-to-curve
	*/
	void setupInsecure(size_t n, const mcl::Fr *tauP = 0)
	{
		mcl::Fr tau;
		if (tauP) {
			tau = *tauP;
		} else {
			tau.setByCSPRNG();
		}
		tauG1.resize(n);
		const mcl::G1& G = BnEngine::getBasePoint();
		// each chunk starts from tau^begin G and multiplies by tau
		mcl::G1 *p = tauG1.data();
		parallelFor(n, 1024, [&](size_t begin, size_t end, size_t) {
			mcl::Fr t;
			mcl::Fr::pow(t, tau, begin);
			mcl::G1::mul(p[begin], G, t);
			for (size_t i = begin + 1; i < end; i++) {
				mcl::G1::mul(p[i], p[i - 1], tau);
			}
			mcl::G1::normalizeVec(p + begin, p + begin, end - begin);
		});
		mcl::hashAndMapToG2(g2, "mnova.kzg.H", 11);
		mcl::G2::mul(tauG2, g2, tau);
		tauG2.normalize();
		mcl::G2::mul(tau2G2, tauG2, tau);
		tau2G2.normalize();
		mcl::G2::mul(tau3G2, tau2G2, tau);
		tau3G2.normalize();
	}
	// e(tau G, tau^k H) = e(G, tau^(k+1) H) for k = 0, 1, 2 : the first points are consistent (cheap sanity check)
	bool isValid() const
	{
		if (tauG1.size() < 2) return false;
		const mcl::G2 *Qs[G2_NUM] = { &g2, &tauG2, &tau2G2, &tau3G2 };
		for (size_t k = 0; k < G2_NUM; k++) {
			if (!Qs[k]->isValid() || Qs[k]->isZero()) return false;
		}
		for (size_t k = 0; k + 1 < G2_NUM; k++) {
			mcl::Fp12 e1, e2;
			mcl::pairing(e1, tauG1[1], *Qs[k]);
			mcl::pairing(e2, tauG1[0], *Qs[k + 1]);
			if (e1 != e2) return false;
		}
		return true;
	}
	/*
		load from a snarkjs .ptau file (Powers of Tau of Hermez / Perpetual Powers of Tau) the first n G1 points and H, tau H, tau^2 H, tau^3 H
		The points are stored as Montgomery form little endian (FIELD_BYTE bytes per Fp, G1 = x || y, G2 = x.a || x.b || y.a || y.b).
		return false if the file is not a ptau of the curve of mnova (BN254 or BN382), or the power is not enough for n (or less than 2 : the file has 2^power points of G2), or a point is invalid
	*/
	bool loadPtau(const char *path, size_t n)
	{
		FILE *fp = fopen(path, "rb");
		if (fp == 0) return false;
		bool b = loadPtau(fp, n);
		fclose(fp);
		return b;
	}
	bool loadPtau(FILE *fp, size_t n)
	{
		uint8_t magic[4];
		if (fread(magic, 1, 4, fp) != 4 || memcmp(magic, "ptau", 4) != 0) return false;
		uint32_t version, nSections;
		if (!readU32(version, fp) || !readU32(nSections, fp)) return false;
		if (version != 1) return false;
		// the sections : id (u32), size (i64), data
		long posHeader = -1, posG1 = -1, posG2 = -1;
		uint64_t sizeHeader = 0;
		for (uint32_t s = 0; s < nSections; s++) {
			uint32_t id;
			uint64_t size;
			if (!readU32(id, fp) || !readU64(size, fp)) return false;
			long pos = ftell(fp);
			if (pos < 0) return false;
			if (id == 1) { posHeader = pos; sizeHeader = size; }
			if (id == 2) posG1 = pos;
			if (id == 3) posG2 = pos;
			if (size > uint64_t(0x7fffffffffffffffULL)) return false;
			if (fseek(fp, long(size), SEEK_CUR) != 0) return false;
		}
		if (posHeader < 0 || posG1 < 0 || posG2 < 0) return false;
		// header : n8, modulus, power
		if (fseek(fp, posHeader, SEEK_SET) != 0) return false;
		uint32_t n8, power;
		if (!readU32(n8, fp) || n8 != FIELD_BYTE) return false;
		uint8_t mod[FIELD_BYTE];
		if (fread(mod, 1, FIELD_BYTE, fp) != FIELD_BYTE) return false;
		{
			uint8_t pbuf[FIELD_BYTE];
			const mcl::Vint& p = mcl::Fp::getOp().mp;
			if (!mcl::fp::convertArrayAsLE(pbuf, FIELD_BYTE, p.getUnit(), p.getUnitSize()) || memcmp(mod, pbuf, FIELD_BYTE) != 0) return false; // not the curve of mnova
		}
		if (!readU32(power, fp)) return false;
		(void)sizeHeader;
		if (power < 2 || power >= 32 || n > ((size_t(1) << (power + 1)) - 1)) return false;
		// Montgomery R = 2^(8 FIELD_BYTE) mod p
		mcl::Fp R = 1;
		for (size_t i = 0; i < FIELD_BYTE * 8; i++) R += R;
		mcl::Fp Rinv;
		mcl::Fp::inv(Rinv, R);
		// G1
		if (fseek(fp, posG1, SEEK_SET) != 0) return false;
		tauG1.resize(n);
		for (size_t i = 0; i < n; i++) {
			mcl::Fp x, y;
			if (!readFp(x, fp, Rinv) || !readFp(y, fp, Rinv)) return false;
			bool ok;
			tauG1[i].set(&ok, x, y, true);
			if (!ok) return false;
		}
		// G2 : tau^k H
		if (fseek(fp, posG2, SEEK_SET) != 0) return false;
		mcl::G2 *Qs[G2_NUM] = { &g2, &tauG2, &tau2G2, &tau3G2 };
		for (size_t k = 0; k < G2_NUM; k++) {
			mcl::Fp2 x, y;
			if (!readFp(x.a, fp, Rinv) || !readFp(x.b, fp, Rinv) || !readFp(y.a, fp, Rinv) || !readFp(y.b, fp, Rinv)) return false;
			bool ok;
			Qs[k]->set(&ok, x, y, true);
			if (!ok || !Qs[k]->isValidOrder()) return false;
		}
		return isValid();
	}
	/*
		write a minimal snarkjs compatible ptau (sections 1, 2, 3 only ; the other sections are empty) for tests
		power = log2(size()) (size() must be a power of two) : tauG1 is written as 2^(power+1) - 1 points (the extra points are tau^i G computed from tauG1 is impossible without tau, so size() = 2^(power+1) - 1 is required ; otherwise the missing points are written as the last point repeated and only the first size() points are meaningful)
	*/
	bool savePtau(const char *path, uint32_t power) const
	{
		FILE *fp = fopen(path, "wb");
		if (fp == 0) return false;
		bool b = savePtau(fp, power);
		fclose(fp);
		return b;
	}
	bool savePtau(FILE *fp, uint32_t power) const
	{
		if (tauG1.size() < 2 || power < 2 || power >= 32) return false;
		const size_t nG1 = (size_t(1) << (power + 1)) - 1;
		const size_t nG2 = size_t(1) << power;
		mcl::Fp R = 1;
		for (size_t i = 0; i < FIELD_BYTE * 8; i++) R += R;
		if (fwrite("ptau", 1, 4, fp) != 4) return false;
		writeU32(1, fp);
		writeU32(3, fp); // 3 sections
		// section 1 : header
		writeU32(1, fp);
		writeU64(4 + FIELD_BYTE + 4 + 4, fp);
		writeU32(uint32_t(FIELD_BYTE), fp);
		{
			uint8_t pbuf[FIELD_BYTE];
			const mcl::Vint& p = mcl::Fp::getOp().mp;
			if (!mcl::fp::convertArrayAsLE(pbuf, FIELD_BYTE, p.getUnit(), p.getUnitSize()) || fwrite(pbuf, 1, FIELD_BYTE, fp) != FIELD_BYTE) return false;
		}
		writeU32(power, fp);
		writeU32(power, fp); // ceremony power
		// section 2 : tauG1
		writeU32(2, fp);
		writeU64(uint64_t(nG1) * (2 * FIELD_BYTE), fp);
		for (size_t i = 0; i < nG1; i++) {
			mcl::G1 P = tauG1[std::min(i, tauG1.size() - 1)];
			P.normalize();
			if (!writeFp(P.x, fp, R) || !writeFp(P.y, fp, R)) return false;
		}
		// section 3 : tauG2 (H, tau H, tau^2 H, tau^3 H, then repeated)
		writeU32(3, fp);
		writeU64(uint64_t(nG2) * (4 * FIELD_BYTE), fp);
		for (size_t i = 0; i < nG2; i++) {
			mcl::G2 Q = i == 0 ? g2 : i == 1 ? tauG2 : i == 2 ? tau2G2 : tau3G2;
			Q.normalize();
			if (!writeFp(Q.x.a, fp, R) || !writeFp(Q.x.b, fp, R) || !writeFp(Q.y.a, fp, R) || !writeFp(Q.y.b, fp, R)) return false;
		}
		return true;
	}
private:
	static void writeU32(uint32_t v, FILE *fp)
	{
		uint8_t t[4];
		for (int i = 0; i < 4; i++) t[i] = uint8_t(v >> (8 * i));
		fwrite(t, 1, 4, fp);
	}
	static void writeU64(uint64_t v, FILE *fp)
	{
		uint8_t t[8];
		for (int i = 0; i < 8; i++) t[i] = uint8_t(v >> (8 * i));
		fwrite(t, 1, 8, fp);
	}
	// Montgomery form little endian : v = x R
	static bool writeFp(const mcl::Fp& x, FILE *fp, const mcl::Fp& R)
	{
		mcl::Fp v;
		mcl::Fp::mul(v, x, R);
		uint8_t t[FIELD_BYTE];
		memset(t, 0, FIELD_BYTE);
		v.getLittleEndian(t, FIELD_BYTE);
		return fwrite(t, 1, FIELD_BYTE, fp) == FIELD_BYTE;
	}
	static bool readU32(uint32_t& v, FILE *fp)
	{
		uint8_t t[4];
		if (fread(t, 1, 4, fp) != 4) return false;
		v = 0;
		for (int i = 0; i < 4; i++) v |= uint32_t(t[i]) << (8 * i);
		return true;
	}
	static bool readU64(uint64_t& v, FILE *fp)
	{
		uint8_t t[8];
		if (fread(t, 1, 8, fp) != 8) return false;
		v = 0;
		for (int i = 0; i < 8; i++) v |= uint64_t(t[i]) << (8 * i);
		return true;
	}
	// a Montgomery form little endian Fp : x = v Rinv
	static bool readFp(mcl::Fp& x, FILE *fp, const mcl::Fp& Rinv)
	{
		uint8_t t[FIELD_BYTE];
		if (fread(t, 1, FIELD_BYTE, fp) != FIELD_BYTE) return false;
		bool b;
		x.setArray(&b, t, FIELD_BYTE);
		if (!b) return false;
		x *= Rinv;
		return true;
	}
};

} // mnova
