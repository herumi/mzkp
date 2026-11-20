/*
	demo of DirectSNARK : a zero-knowledge proof of "I know m such that h = SHA-256(m)"

	sha256 prove  (-m string | -f file) [-o proof.bin] [-kzg | -ptau file.ptau] [-c2]
	sha256 verify -d digest(hex) -len byteSize [-o proof.bin] [-kzg | -ptau file.ptau] [-c2]

	The prover shows h and the length of m, and writes the proof. The verifier needs only h, the length and the proof.
	The length of m is public (the circuit depends on it) ; the padding of SHA-256 is a constant of the circuit.
	One block (64 bytes) of SHA-256 is about 26k constraints.
	The default is Spartan + IPA (no trusted setup). -kzg (an INSECURE SRS with a fixed tau, for the demo) or
	-ptau (a snarkjs .ptau file) uses HyperKZG, and -c2 (with one of them) uses HyperKZGc2 (the opening by two commitments instead of one).
*/
#include <mnova/mnova.hpp>
#include <mnova/sha256.hpp>
#include <cybozu/option.hpp>
#include <stdio.h>
#include <string>
#include <vector>
#include <fstream>
#include <iterator>
#include <chrono>

using namespace mnova;
typedef mcl::Fr F;
typedef Sha256Gadget<F> Gadget;

static double now()
{
	return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static bool readFile(std::vector<uint8_t>& buf, const std::string& file)
{
	std::ifstream ifs(file.c_str(), std::ios::binary);
	if (!ifs) return false;
	buf.assign(std::istreambuf_iterator<char>(ifs), std::istreambuf_iterator<char>());
	return true;
}

static std::string toHex(const uint8_t *p, size_t n)
{
	static const char tbl[] = "0123456789abcdef";
	std::string s;
	for (size_t i = 0; i < n; i++) {
		s += tbl[p[i] >> 4];
		s += tbl[p[i] & 15];
	}
	return s;
}

static bool fromHex(uint8_t *p, size_t n, const std::string& s)
{
	if (s.size() != 2 * n) return false;
	for (size_t i = 0; i < 2 * n; i++) {
		const char c = s[i];
		int v;
		if ('0' <= c && c <= '9') {
			v = c - '0';
		} else if ('a' <= c && c <= 'f') {
			v = c - 'a' + 10;
		} else if ('A' <= c && c <= 'F') {
			v = c - 'A' + 10;
		} else {
			return false;
		}
		if (i % 2 == 0) {
			p[i / 2] = uint8_t(v << 4);
		} else {
			p[i / 2] |= uint8_t(v);
		}
	}
	return true;
}

// kzgArg : 0 (Pedersen), "kzg" (insecure SRS) or a ptau file. The circuit c gives only the length.
static bool setup(DirectPublicParams& pp, const Sha256PreimageCircuit& c, const char *kzgArg)
{
	double t = now();
	if (kzgArg == 0) {
		if (!pp.setup(c)) return false;
	} else {
		// the size of the key is known after the first setup
		DirectPublicParams tmp;
		if (!tmp.setup(c)) return false;
		const size_t n = tmp.keySize(false);
		KZGSRS srs;
		if (strcmp(kzgArg, "kzg") == 0) {
			F tau;
			tau.setHashOf("mnova.sha256.insecure.tau", 25);
			srs.setupInsecure(n, &tau);
		} else if (!srs.loadPtau(kzgArg, n)) {
			fprintf(stderr, "can't load %s (%zu points are necessary)\n", kzgArg, n);
			return false;
		}
		if (!pp.setupKZG(c, srs)) return false;
	}
	printf("setup           : %.1f msec (%u constraints, %zu blocks, %s)\n", now() - t, pp.numCons(), Gadget::getNumBlocks(c.m.size()), pp.isKZG() ? "KZG" : "Pedersen");
	return true;
}

template<class DS>
static bool proveT(std::vector<uint8_t>& buf, const DirectPublicParams& pp, const Sha256PreimageCircuit& c)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	if (!DS::setup(pk, vk, pp)) return false;
	DS ds;
	double t = now();
	if (!ds.prove(pp, pk, c)) return false;
	printf("prove           : %.1f msec\n", now() - t);
	buf.resize(ds.getSerializedByteSize());
	return ds.serialize(buf.data(), buf.size()) == buf.size();
}

template<class DS>
static bool verifyT(const DirectPublicParams& pp, const std::vector<uint8_t>& buf, const std::vector<F>& X)
{
	typename DS::ProverKey pk;
	typename DS::VerifierKey vk;
	if (!DS::setup(pk, vk, pp)) return false;
	DS ds;
	if (ds.deserialize(buf.data(), buf.size()) != buf.size()) {
		fprintf(stderr, "deserialize failed (a broken proof or another kind of proof)\n");
		return false;
	}
	double t = now();
	const bool ok = ds.verify(vk, pp, X);
	printf("verify          : %s (%.2f msec)\n", ok ? "ok" : "NG", now() - t);
	return ok;
}

static const char *kindName(const DirectPublicParams& pp, bool c2)
{
	return pp.isKZG() ? (c2 ? "HyperKZGc2" : "HyperKZG") : "IPA";
}

static int prove(const std::vector<uint8_t>& m, const char *file, const char *kzgArg, bool c2)
{
	Sha256PreimageCircuit c(m.data(), m.size());
	uint8_t h[32];
	c.getDigest(h);
	printf("length          : %zu bytes\n", m.size());
	printf("digest          : %s\n", toHex(h, 32).c_str());
	DirectPublicParams pp;
	if (!setup(pp, c, kzgArg)) {
		fprintf(stderr, "setup failed\n");
		return 1;
	}
	std::vector<uint8_t> buf;
	const bool ok = pp.isKZG() ? (c2 ? proveT<DirectSNARKKZGc2>(buf, pp, c) : proveT<DirectSNARKKZG>(buf, pp, c)) : proveT<DirectSNARK>(buf, pp, c);
	if (!ok) {
		fprintf(stderr, "prove failed\n");
		return 1;
	}
	std::ofstream ofs(file, std::ios::binary);
	ofs.write(reinterpret_cast<const char*>(buf.data()), buf.size());
	if (!ofs) {
		fprintf(stderr, "can't write %s\n", file);
		return 1;
	}
	printf("proof           : %s (%zu bytes, zero-knowledge, %s)\n", file, buf.size(), kindName(pp, c2));
	return 0;
}

static int verify(const uint8_t h[32], size_t len, const char *file, const char *kzgArg, bool c2)
{
	// the message is not necessary : only the length decides the circuit
	Sha256PreimageCircuit c(len);
	DirectPublicParams pp;
	if (!setup(pp, c, kzgArg)) {
		fprintf(stderr, "setup failed\n");
		return 1;
	}
	std::vector<uint8_t> buf;
	if (!readFile(buf, file)) {
		fprintf(stderr, "can't read %s\n", file);
		return 1;
	}
	printf("proof           : %s (%zu bytes, %s)\n", file, buf.size(), kindName(pp, c2));
	std::vector<F> X;
	Gadget::digestToX(X, h);
	const bool ok = pp.isKZG() ? (c2 ? verifyT<DirectSNARKKZGc2>(pp, buf, X) : verifyT<DirectSNARKKZG>(pp, buf, X)) : verifyT<DirectSNARK>(pp, buf, X);
	return ok ? 0 : 1;
}

int main(int argc, char *argv[])
{
	std::string cmd, msg, msgFile, digest, file, ptau;
	size_t len;
	bool kzg, c2;
	cybozu::Option opt;
	opt.appendParam(&cmd, "cmd", ": prove or verify");
	opt.appendOpt(&msg, "", "m", ": the message (prove)");
	opt.appendOpt(&msgFile, "", "f", ": the file of the message (prove)");
	opt.appendOpt(&digest, "", "d", ": the digest in hex (verify)");
	opt.appendOpt(&len, 0, "len", ": the byte size of the message (verify)");
	opt.appendOpt(&file, "proof.bin", "o", ": the proof file");
	opt.appendBoolOpt(&kzg, "kzg", ": HyperKZG with an INSECURE fixed SRS (demo only)");
	opt.appendOpt(&ptau, "", "ptau", ": HyperKZG with the snarkjs .ptau file");
	opt.appendBoolOpt(&c2, "c2", ": HyperKZGc2 (the opening by two commitments, with -kzg or -ptau)");
	opt.appendHelp("h", ": show this message");
	if (!opt.parse(argc, argv) || (cmd != "prove" && cmd != "verify") || (kzg && !ptau.empty()) || (c2 && !kzg && ptau.empty())) {
		opt.usage();
		return 1;
	}
	if (!initAll()) {
		fprintf(stderr, "initAll failed\n");
		return 1;
	}
	const char *kzgArg = kzg ? "kzg" : ptau.empty() ? 0 : ptau.c_str();
	if (cmd == "prove") {
		std::vector<uint8_t> m;
		if (!msgFile.empty()) {
			if (!readFile(m, msgFile)) {
				fprintf(stderr, "can't read %s\n", msgFile.c_str());
				return 1;
			}
		} else {
			m.assign(msg.begin(), msg.end());
		}
		return prove(m, file.c_str(), kzgArg, c2);
	}
	uint8_t h[32];
	if (!fromHex(h, 32, digest)) {
		fprintf(stderr, "bad digest (64 hex characters) : %s\n", digest.c_str());
		return 1;
	}
	return verify(h, len, file.c_str(), kzgArg, c2);
}
