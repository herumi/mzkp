/*
	demo of the IVC : "I know a password whose PBKDF2-HMAC-SHA256 is DK" (one iteration per step)

	pbkdf2 prove  -p password [-s salt] [-c iterations] [-o proof.bin] [-kzg | -ptau file.ptau]
	pbkdf2 verify -dk DK(hex) [-s salt] [-c iterations] [-o proof.bin] [-kzg | -ptau file.ptau]

	The prover computes c = iterations steps (two SHA-256 compressions per step) and writes the compressed SNARK
	(about 12 KB, zero-knowledge) with the commitment of the secret to the file. The IVC proof is not written because it contains the secret.
	The steps show the knowledge of the HMAC states of the password, so the file also has the proof (DirectSNARK, about 6 KB, zero-knowledge)
	that the states of the same commitment are made from a key block of HMAC (the password).
	file = the commitment (32 bytes) || the size of the key proof (4 bytes, little endian) || the key proof || the compressed SNARK
	The verifier regenerates the (deterministic) public parameters and checks the proof for the salt, c and the DK (32 bytes) without the password
	in a time independent of c.
	-kzg or -ptau makes the compressed proof a HyperKZG one : -kzg uses an INSECURE SRS with a fixed tau (for the demo), -ptau loads the snarkjs .ptau file.
	Note : the salt is at most 51 bytes. A password longer than 64 bytes is replaced by its SHA-256 (the key of HMAC), see mnova/pbkdf2.hpp.
*/
#include <mnova/mnova.hpp>
#include <mnova/pbkdf2.hpp>
#include <cybozu/option.hpp>
#include <cybozu/mmap.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
#include <fstream>
#include <chrono>

using namespace mnova;
typedef mcl::Fr F;
typedef Pbkdf2Sha256<F> Pbkdf2;

// wall-clock timer
struct Clock {
	typedef std::chrono::steady_clock::time_point Time;
	Time begin_;
	double msec_;
	Clock() : msec_(0) {}
	void begin() { begin_ = std::chrono::steady_clock::now(); }
	void end() { msec_ += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - begin_).count(); }
	void clear() { msec_ = 0; }
};

double msec(const Clock& clk) { return clk.msec_; }

static const size_t COMM_BYTES = 32;
static const size_t HEADER_BYTES = COMM_BYTES + 4;

std::string toHex(const uint8_t *p, size_t n)
{
	static const char tbl[] = "0123456789abcdef";
	std::string s;
	for (size_t i = 0; i < n; i++) {
		s += tbl[p[i] >> 4];
		s += tbl[p[i] & 15];
	}
	return s;
}

bool fromHex(uint8_t *p, size_t n, const std::string& s)
{
	if (s.size() != n * 2) return false;
	for (size_t i = 0; i < n; i++) {
		int v = 0;
		for (size_t j = 0; j < 2; j++) {
			const char c = s[i * 2 + j];
			int d;
			if ('0' <= c && c <= '9') d = c - '0';
			else if ('a' <= c && c <= 'f') d = c - 'a' + 10;
			else if ('A' <= c && c <= 'F') d = c - 'A' + 10;
			else return false;
			v = v * 16 + d;
		}
		p[i] = uint8_t(v);
	}
	return true;
}

// kzgArg : 0 (Pedersen), "kzg" (insecure SRS) or a ptau file
bool setup(PublicParams& pp, KZGSRS& srs, const Pbkdf2Sha256StepCircuit& step, const char *kzgArg)
{
	Clock clk;
	clk.begin();
	if (!pp.setup(step)) {
		fprintf(stderr, "setup failed\n");
		return false;
	}
	if (kzgArg) {
		const size_t n = pp.ck1.size();
		if (strcmp(kzgArg, "kzg") == 0) {
			// a fixed tau so that the prover and the verifier (separate processes) share the SRS : INSECURE, for the demo only
			F tau;
			tau.setHashOf("mnova pbkdf2 demo insecure tau", 30);
			srs.setupInsecure(n, &tau);
			printf("SRS             : INSECURE SRS of %zu points with a fixed tau (demo only)\n", n);
		} else {
			if (!srs.loadPtau(kzgArg, n)) {
				fprintf(stderr, "can't load %zu points from %s\n", n, kzgArg);
				return false;
			}
			printf("SRS             : %s (%zu points)\n", kzgArg, n);
		}
		if (!pp.setupKZG(step, srs)) {
			fprintf(stderr, "setupKZG failed\n");
			return false;
		}
	}
	clk.end();
	printf("setup           : %.1f msec (primary %u constraints, secondary %u constraints, %s)\n", msec(clk), pp.shape1.numCons, pp.shape2.numCons, pp.isKZG() ? "KZG" : "Pedersen");
	printf("pp digest       : %s\n", pp.digest1.getStr(16).c_str());
	return true;
}

// the public parameters of the key circuit (the SRS of the steps is large enough)
bool setupKey(DirectPublicParams& kpp, const Pbkdf2Sha256KeyCircuit& c, const KZGSRS& srs, bool isKZG)
{
	if (!(isKZG ? kpp.setupKZG(c, srs) : kpp.setup(c))) {
		fprintf(stderr, "setup of the key circuit failed\n");
		return false;
	}
	return true;
}

template<class S>
bool proveKey(std::vector<uint8_t>& buf, const DirectPublicParams& kpp, const Pbkdf2Sha256KeyCircuit& c, const F& comm)
{
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	if (!S::setup(pk, vk, kpp)) {
		fprintf(stderr, "key setup failed\n");
		return false;
	}
	S snark;
	std::vector<F> X;
	Clock clk;
	clk.begin();
	if (!snark.prove(kpp, pk, c, &X) || X.size() != 1 || X[0] != comm) {
		fprintf(stderr, "key prove failed\n");
		return false;
	}
	clk.end();
	printf("key proof       : %.1f msec (%u constraints)\n", msec(clk), kpp.numCons());
	buf.resize(snark.getSerializedByteSize());
	return snark.serialize(buf.data(), buf.size()) == buf.size();
}

template<class S>
bool verifyKey(const DirectPublicParams& kpp, const uint8_t *buf, size_t size, const F& comm)
{
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	if (!S::setup(pk, vk, kpp)) {
		fprintf(stderr, "key setup failed\n");
		return false;
	}
	S snark;
	if (snark.deserialize(buf, size) != size) {
		fprintf(stderr, "deserialize failed (broken key proof)\n");
		return false;
	}
	const std::vector<F> X(1, comm);
	Clock clk;
	clk.begin();
	bool ok = snark.verify(vk, kpp, X);
	clk.end();
	printf("verify key      : %s (%.1f msec)\n", ok ? "ok" : "NG", msec(clk));
	return ok;
}

template<class CS>
bool compress(std::vector<uint8_t>& cbuf, const PublicParams& pp, const RecursiveSNARK& snark)
{
	typename CS::ProverKey pk;
	typename CS::VerifierKey vk;
	if (!CS::setup(pk, vk, pp)) {
		fprintf(stderr, "compressed setup failed\n");
		return false;
	}
	CS cs;
	Clock clk;
	clk.begin();
	if (!cs.prove(pp, pk, snark)) {
		fprintf(stderr, "compressed prove failed\n");
		return false;
	}
	clk.end();
	printf("compress        : %.1f msec\n", msec(clk));
	cbuf.resize(cs.getSerializedByteSize());
	return cs.serialize(cbuf.data(), cbuf.size()) == cbuf.size();
}

template<class CS>
bool verifyCompressed(std::vector<F>& zOut, const PublicParams& pp, const uint8_t *buf, size_t size, uint64_t numSteps, const std::vector<F>& z0)
{
	typename CS::ProverKey pk;
	typename CS::VerifierKey vk;
	if (!CS::setup(pk, vk, pp)) {
		fprintf(stderr, "compressed setup failed\n");
		return false;
	}
	CS cs;
	if (cs.deserialize(buf, size) != size) {
		fprintf(stderr, "deserialize failed (broken proof)\n");
		return false;
	}
	Clock clk;
	clk.begin();
	bool ok = cs.verify(zOut, vk, pp, numSteps, z0);
	clk.end();
	printf("verify          : %s (%.1f msec, independent of the iterations)\n", ok ? "ok" : "NG", msec(clk));
	return ok;
}

int prove(const std::string& password, const std::string& salt, uint64_t numIter, const char *file, const char *kzgArg)
{
	Pbkdf2Sha256StepCircuit step;
	if (!step.secret.init(password.data(), password.size())) {
		fprintf(stderr, "can't make the secret\n");
		return 1;
	}
	F comm;
	step.secret.getCommitment(comm);
	std::vector<F> z0;
	if (!Pbkdf2::makeZ0(z0, salt.data(), salt.size(), comm)) {
		fprintf(stderr, "the salt is too long (max %zu bytes)\n", size_t(Pbkdf2::MAX_SALT_BYTES));
		return 1;
	}
	PublicParams pp;
	KZGSRS srs;
	if (!setup(pp, srs, step, kzgArg)) return 1;
	RecursiveSNARK snark;
	Clock clk;
	clk.begin();
	if (!snark.init(pp, step, z0)) {
		fprintf(stderr, "init failed\n");
		return 1;
	}
	clk.end();
	printf("init (step 0)   : %.1f msec\n", msec(clk));
	double total = 0;
	for (uint64_t i = 0; i < numIter; i++) {
		clk.clear();
		clk.begin();
		if (!snark.proveStep(pp, step)) {
			fprintf(stderr, "proveStep %llu failed\n", (unsigned long long)i);
			return 1;
		}
		clk.end();
		total += msec(clk);
		if (i < 3 || i + 1 == numIter) printf("proveStep %5llu : %.1f msec\n", (unsigned long long)(i + 1), msec(clk));
		else if (i == 3) printf("...\n");
	}
	printf("prove total     : %.1f msec for %llu iterations (%.2f msec/iteration)\n", total, (unsigned long long)numIter, total / double(numIter));
	std::vector<F> zOut;
	clk.clear();
	clk.begin();
	bool ok = snark.verify(zOut, pp, numIter, z0);
	clk.end();
	printf("self verify     : %s (%.1f msec)\n", ok ? "ok" : "NG", msec(clk));
	uint8_t dk[32], expected[32];
	if (!ok || !Pbkdf2::getDK(dk, zOut)) return 1;
	clk.clear();
	clk.begin();
	pbkdf2Sha256(expected, password.data(), password.size(), salt.data(), salt.size(), numIter);
	clk.end();
	printf("DK              : %s\n", toHex(dk, 32).c_str());
	printf("DK (native)     : %s (%.3f msec)\n", toHex(expected, 32).c_str(), msec(clk));
	if (memcmp(dk, expected, 32) != 0) {
		fprintf(stderr, "the DK does not match\n");
		return 1;
	}
	std::vector<uint8_t> cbuf;
	if (!(pp.isKZG() ? compress<CompressedSNARKKZG>(cbuf, pp, snark) : compress<CompressedSNARK>(cbuf, pp, snark))) return 1;
	// the states of the commitment are made from the key block
	std::vector<uint8_t> kbuf;
	{
		Pbkdf2Sha256KeyCircuit kc;
		kc.secret = step.secret;
		DirectPublicParams kpp;
		if (!setupKey(kpp, kc, srs, pp.isKZG())) return 1;
		if (!(pp.isKZG() ? proveKey<DirectSNARKKZG>(kbuf, kpp, kc, comm) : proveKey<DirectSNARK>(kbuf, kpp, kc, comm))) return 1;
	}
	uint8_t cb[HEADER_BYTES];
	if (comm.serialize(cb, COMM_BYTES) != COMM_BYTES) return 1;
	for (size_t i = 0; i < 4; i++) cb[COMM_BYTES + i] = uint8_t(kbuf.size() >> (8 * i));
	std::ofstream ofs(file, std::ios::binary);
	ofs.write(reinterpret_cast<const char*>(cb), sizeof(cb));
	ofs.write(reinterpret_cast<const char*>(kbuf.data()), kbuf.size());
	ofs.write(reinterpret_cast<const char*>(cbuf.data()), cbuf.size());
	if (!ofs) {
		fprintf(stderr, "can't write %s\n", file);
		return 1;
	}
	printf("proof           : %s (%zu bytes = header %zu + key %zu + steps %zu, zero-knowledge, %s)\n", file, sizeof(cb) + kbuf.size() + cbuf.size(), sizeof(cb), kbuf.size(), cbuf.size(), pp.isKZG() ? "HyperKZG" : "IPA");
	return 0;
}

int verify(const std::string& dkHex, const std::string& salt, uint64_t numIter, const char *file, const char *kzgArg)
{
	uint8_t expected[32];
	if (!fromHex(expected, 32, dkHex)) {
		fprintf(stderr, "bad DK (64 hex characters)\n");
		return 1;
	}
	// the circuit without the secret : only the shape is used
	Pbkdf2Sha256StepCircuit step;
	PublicParams pp;
	KZGSRS srs;
	if (!setup(pp, srs, step, kzgArg)) return 1;
	cybozu::Mmap m(file); // throw if the file is not found
	const uint8_t *buf = reinterpret_cast<const uint8_t*>(m.get());
	const size_t size = size_t(m.size());
	if (size <= HEADER_BYTES) {
		fprintf(stderr, "%s is too small\n", file);
		return 1;
	}
	F comm;
	if (comm.deserialize(buf, COMM_BYTES) != COMM_BYTES) {
		fprintf(stderr, "bad commitment\n");
		return 1;
	}
	printf("proof           : %s (%zu bytes, %s)\n", file, size, pp.isKZG() ? "HyperKZG" : "IPA");
	std::vector<F> z0, zOut;
	if (!Pbkdf2::makeZ0(z0, salt.data(), salt.size(), comm)) {
		fprintf(stderr, "the salt is too long (max %zu bytes)\n", size_t(Pbkdf2::MAX_SALT_BYTES));
		return 1;
	}
	size_t keySize = 0;
	for (size_t i = 0; i < 4; i++) keySize |= size_t(buf[COMM_BYTES + i]) << (8 * i);
	if (keySize >= size - HEADER_BYTES) {
		fprintf(stderr, "bad size of the key proof\n");
		return 1;
	}
	{
		Pbkdf2Sha256KeyCircuit kc;
		DirectPublicParams kpp;
		if (!setupKey(kpp, kc, srs, pp.isKZG())) return 1;
		const uint8_t *kp = buf + HEADER_BYTES;
		if (!(pp.isKZG() ? verifyKey<DirectSNARKKZG>(kpp, kp, keySize, comm) : verifyKey<DirectSNARK>(kpp, kp, keySize, comm))) return 1;
	}
	const uint8_t *p = buf + HEADER_BYTES + keySize;
	const size_t n = size - HEADER_BYTES - keySize;
	if (!(pp.isKZG() ? verifyCompressed<CompressedSNARKKZG>(zOut, pp, p, n, numIter, z0) : verifyCompressed<CompressedSNARK>(zOut, pp, p, n, numIter, z0))) return 1;
	uint8_t dk[32];
	if (!Pbkdf2::getDK(dk, zOut)) {
		fprintf(stderr, "bad state\n");
		return 1;
	}
	const bool match = memcmp(dk, expected, 32) == 0;
	printf("DK (proved)     : %s\n", toHex(dk, 32).c_str());
	printf("match           : %s\n", match ? "yes" : "NO");
	return match ? 0 : 1;
}

int main(int argc, char *argv[])
try {
	std::string cmd, password, salt, dk, file, ptau;
	uint64_t numIter;
	bool kzg;
	cybozu::Option opt;
	opt.appendParam(&cmd, "cmd", ": prove or verify");
	opt.appendOpt(&password, "", "p", ": the password (prove)");
	opt.appendOpt(&dk, "", "dk", ": the derived key of 32 bytes in hex (verify)");
	opt.appendOpt(&salt, "salt", "s", ": the salt (at most 51 bytes)");
	opt.appendOpt(&numIter, 10, "c", ": the number of iterations (= the number of IVC steps)");
	opt.appendOpt(&file, "proof.bin", "o", ": the proof file");
	opt.appendBoolOpt(&kzg, "kzg", ": HyperKZG with an INSECURE fixed SRS (demo only)");
	opt.appendOpt(&ptau, "", "ptau", ": HyperKZG with the snarkjs .ptau file");
	opt.appendHelp("h", ": show this message");
	if (!opt.parse(argc, argv) || (cmd != "prove" && cmd != "verify") || numIter == 0 || (kzg && !ptau.empty())) {
		opt.usage();
		return 1;
	}
	if (!initAll()) {
		fprintf(stderr, "initAll failed\n");
		return 1;
	}
	const char *kzgArg = kzg ? "kzg" : ptau.empty() ? 0 : ptau.c_str();
	if (cmd == "prove") return prove(password, salt, numIter, file.c_str(), kzgArg);
	return verify(dk, salt, numIter, file.c_str(), kzgArg);
} catch (std::exception& e) {
	fprintf(stderr, "error : %s\n", e.what());
	return 1;
}
