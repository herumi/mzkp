#pragma once
/**
	@file
	@brief the KZG structured reference string (powers of tau) of the pairing curve for HyperKZG
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/binfile.hpp>
#include <stdio.h>
#include <string>
#include <string_view>

namespace mzkp {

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
	static constexpr size_t G2_NUM = 4;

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
		mcl::hashAndMapToG2(g2, "mzkp.kzg.H", 10);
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
		The points are stored as Montgomery form little endian (BASE_BYTE bytes per Fp, G1 = x || y, G2 = x.a || x.b || y.a || y.b).
		return false if the file is not a ptau of the curve of mzkp (BN254, BN382 or BLS12-381), or the power is not enough for n (or less than 2 : the file has 2^power points of G2), or a point is invalid
	*/
	bool loadPtau(std::string_view path, size_t n)
	{
		return local::withMappedFile(path, [&](const void *buf, size_t size) { return loadPtau(buf, size, n); });
	}
	// the same for the data of a .ptau file. The points of G1 are read in parallel
	bool loadPtau(const void *data, size_t size, size_t n)
	{
		const uint8_t *buf = static_cast<const uint8_t*>(data);
		// 1: header, 2: tau^i G, 3: tau^i H
		local::BinSection sec[4];
		if (!local::readBinSections(sec, 4, buf, size, "ptau", 1)) return false;
		if (sec[1].empty() || sec[2].empty() || sec[3].empty()) return false;
		{
			// n8, modulus, power
			local::Reader r(buf + sec[1].pos, sec[1].size);
			uint8_t mod[BASE_BYTE];
			if (r.readU32() != BASE_BYTE || !r.read(mod, BASE_BYTE) || !local::isModulusOf<mcl::Fp>(mod, BASE_BYTE)) return false; // not the curve of mzkp
			const uint32_t power = r.readU32();
			if (!r.ok || power < 2 || power >= 32 || n > ((size_t(1) << (power + 1)) - 1)) return false;
		}
		if (n > sec[2].size / local::ZK_G1_BYTE || G2_NUM > sec[3].size / local::ZK_G2_BYTE) return false;
		const local::MontConv mont;
		// G1 (the point at infinity is not valid)
		tauG1.resize(n);
		{
			const uint8_t *p = buf + sec[2].pos;
			mcl::G1 *out = tauG1.data();
			std::atomic<int> failed(0);
			parallelFor(n, 1024, [&](size_t begin, size_t end, size_t) {
				for (size_t i = begin; i < end; i++) {
					if (!mont.readG1(out[i], p + i * local::ZK_G1_BYTE) || out[i].isZero()) failed.store(1, std::memory_order_relaxed);
				}
			});
			if (failed.load()) return false;
		}
		// G2: tau^k H
		mcl::G2 *Qs[G2_NUM] = { &g2, &tauG2, &tau2G2, &tau3G2 };
		for (size_t k = 0; k < G2_NUM; k++) {
			if (!mont.readG2(*Qs[k], buf + sec[3].pos + k * local::ZK_G2_BYTE) || Qs[k]->isZero()) return false;
		}
		return isValid();
	}
	/*
		write a minimal snarkjs compatible ptau (sections 1, 2, 3 only ; the other sections are empty) for tests
		power = log2(size()) (size() must be a power of two) : tauG1 is written as 2^(power+1) - 1 points (the extra points are tau^i G computed from tauG1 is impossible without tau, so size() = 2^(power+1) - 1 is required ; otherwise the missing points are written as the last point repeated and only the first size() points are meaningful)
	*/
	bool savePtau(std::string_view path, uint32_t power) const
	{
		FILE *fp = fopen(std::string(path).c_str(), "wb");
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
		const local::MontConv mont;
		if (fwrite("ptau", 1, 4, fp) != 4) return false;
		writeU32(1, fp);
		writeU32(3, fp); // 3 sections
		// section 1 : header
		writeU32(1, fp);
		writeU64(4 + BASE_BYTE + 4 + 4, fp);
		writeU32(uint32_t(BASE_BYTE), fp);
		{
			// p = (p - 1) + 1
			uint8_t pbuf[BASE_BYTE];
			local::MontConv::writeLE(pbuf, mcl::Fp(-1), BASE_BYTE);
			pbuf[0]++;
			if (fwrite(pbuf, 1, BASE_BYTE, fp) != BASE_BYTE) return false;
		}
		writeU32(power, fp);
		writeU32(power, fp); // ceremony power
		// section 2 : tauG1
		writeU32(2, fp);
		writeU64(uint64_t(nG1) * local::ZK_G1_BYTE, fp);
		{
			const size_t B = size_t(1) << 14;
			std::vector<uint8_t> buf((std::min)(B, nG1) * local::ZK_G1_BYTE);
			const size_t last = tauG1.size() - 1;
			for (size_t top = 0; top < nG1; top += B) {
				const size_t m = (std::min)(B, nG1 - top);
				parallelFor(m, 256, [&](size_t begin, size_t end, size_t) {
					for (size_t i = begin; i < end; i++) {
						mont.writeG1(buf.data() + i * local::ZK_G1_BYTE, tauG1[(std::min)(top + i, last)]);
					}
				});
				if (fwrite(buf.data(), 1, m * local::ZK_G1_BYTE, fp) != m * local::ZK_G1_BYTE) return false;
			}
		}
		// section 3 : tauG2 (H, tau H, tau^2 H, tau^3 H, then repeated)
		writeU32(3, fp);
		writeU64(uint64_t(nG2) * local::ZK_G2_BYTE, fp);
		uint8_t q[G2_NUM][local::ZK_G2_BYTE];
		const mcl::G2 *Qs[G2_NUM] = { &g2, &tauG2, &tau2G2, &tau3G2 };
		for (size_t k = 0; k < G2_NUM; k++) mont.writeG2(q[k], *Qs[k]);
		for (size_t i = 0; i < nG2; i++) {
			if (fwrite(q[i < G2_NUM ? i : G2_NUM - 1], 1, local::ZK_G2_BYTE, fp) != local::ZK_G2_BYTE) return false;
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
};

} // mzkp
