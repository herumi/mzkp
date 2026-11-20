/*
	demo of the IVC : a hash chain z_{i+1} = Poseidon^k(z_i)

	hashchain prove  [-n numSteps] [-k hashes] [-x x0] [-o proof.bin] [-kzg | -ptau file.ptau] [-pp] [-c2]
	hashchain verify [-n numSteps] [-k hashes] [-x x0] [-o proof.bin] [-kzg | -ptau file.ptau] [-pp] [-c2]

	The prover computes n = numSteps steps (n k Poseidon hashes) and writes the IVC proof (proof.bin) and the compressed SNARK (proof.bin.z).
	The verifier regenerates the (deterministic) public parameters, reads the proofs and verifies them in a time independent of numSteps.
	-kzg or -ptau makes the BN254 commitment key a KZG one and the compressed proof a HyperKZG one :
	-kzg uses an INSECURE SRS with a fixed tau (for the demo), -ptau loads the snarkjs .ptau file.
	-pp (with -kzg or -ptau) uses the preprocessing SNARK (MicroSpartan) : the SRS needs sparkSize points (2^18 for k = 1, more for a larger k).
	-c2 (with -kzg or -ptau) uses HyperKZGc2 : the evaluation argument is opened by two commitments instead of one (the default, HyperKZGc1)
	(the proof is 32 bytes shorter and the prover is faster ; the verifier computes three pairings instead of two).
	Note : the IVC proof contains the witnesses (not zero-knowledge) ; the compressed proof is succinct (about 10 KB) and zero-knowledge.
*/
#include <mnova/mnova.hpp>
#include <cybozu/option.hpp>
#include <cybozu/mmap.hpp>
#include <memory>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
#include <fstream>
#include <chrono>

using namespace mnova;
typedef mcl::Fr F;
typedef Lin<F> L;

// z_{i+1} = Poseidon^k(z_i)
struct HashChainCircuit : StepCircuit<F> {
	size_t k;
	explicit HashChainCircuit(size_t _k) : k(_k) {}
	size_t arity() const override { return 1; }
	bool synthesize(ConstraintSystem<F>& cs, const L *zIn, L *zOut) const override
	{
		L z = zIn[0];
		for (size_t j = 0; j < k; j++) {
			L h;
			PoseidonGadget<F>::hash(cs, h, &z, 1);
			z = h;
		}
		zOut[0] = z;
		return true;
	}
	static void hashOnce(F& y, const F& x)
	{
		PoseidonFr::hash(y, &x, 1);
	}
	void native(F& z) const
	{
		for (size_t j = 0; j < k; j++) hashOnce(z, z);
	}
};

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


// kzgArg : 0 (Pedersen), "kzg" (insecure SRS) or a ptau file. preprocessing : the preprocessing SNARK (needs kzgArg)
bool setup(PublicParams& pp, const HashChainCircuit& step, const char *kzgArg, bool preprocessing)
{
	Clock clk;
	clk.begin();
	if (!pp.setup(step)) {
		fprintf(stderr, "setup failed\n");
		return false;
	}
	if (kzgArg) {
		const size_t n = preprocessing ? pp.primaryKeySizeForPreprocessing() : pp.ck1.size();
		KZGSRS srs;
		if (strcmp(kzgArg, "kzg") == 0) {
			// a fixed tau so that the prover and the verifier (separate processes) share the SRS : INSECURE, for the demo only
			F tau;
			tau.setHashOf("mnova hashchain demo insecure tau", 33);
			srs.setupInsecure(n, &tau);
			printf("SRS             : INSECURE SRS of %zu points with a fixed tau (demo only)\n", n);
		} else {
			if (!srs.loadPtau(kzgArg, n)) {
				fprintf(stderr, "can't load %zu points from %s\n", n, kzgArg);
				return false;
			}
			printf("SRS             : %s (%zu points)\n", kzgArg, n);
		}
		if (!pp.setupKZG(step, srs, preprocessing)) {
			fprintf(stderr, "setupKZG failed\n");
			return false;
		}
	}
	clk.end();
	printf("setup           : %.1f msec (primary %u constraints, secondary %u constraints, %s%s)\n", msec(clk), pp.shape1.numCons, pp.shape2.numCons, pp.isKZG() ? "KZG" : "Pedersen", preprocessing ? " + preprocessing" : "");
	printf("pp digest       : %s\n", pp.digest1.getStr(16).c_str());
	return true;
}

static const char *kindName(const PublicParams& pp, bool preprocessing, bool c2)
{
	if (preprocessing) return c2 ? "preprocessing + HyperKZGc2" : "preprocessing + HyperKZG";
	if (pp.isKZG()) return c2 ? "HyperKZGc2" : "HyperKZG";
	return "IPA";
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
bool verifyCompressed(std::vector<F>& zOut2, const PublicParams& pp, const uint8_t *cbuf, size_t csize, uint64_t numSteps, const std::vector<F>& z0)
{
	typename CS::ProverKey pk;
	typename CS::VerifierKey vk;
	if (!CS::setup(pk, vk, pp)) {
		fprintf(stderr, "compressed setup failed\n");
		return false;
	}
	CS cs;
	if (cs.deserialize(cbuf, csize) != csize) {
		fprintf(stderr, "deserialize failed (broken compressed proof)\n");
		return false;
	}
	Clock clk;
	clk.begin();
	bool ok = cs.verify(zOut2, vk, pp, numSteps, z0);
	clk.end();
	printf("verify compress.: %s (%.1f msec)\n", ok ? "ok" : "NG", msec(clk));
	return ok;
}

int prove(uint64_t numSteps, size_t k, const F& x0, const char *file, const char *kzgArg, bool preprocessing, bool c2)
{
	HashChainCircuit step(k);
	PublicParams pp;
	if (!setup(pp, step, kzgArg, preprocessing)) return 1;
	std::vector<F> z0(1, x0);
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
	for (uint64_t i = 0; i < numSteps; i++) {
		clk.clear();
		clk.begin();
		if (!snark.proveStep(pp, step)) {
			fprintf(stderr, "proveStep %llu failed\n", (unsigned long long)i);
			return 1;
		}
		clk.end();
		total += msec(clk);
		if (i < 3 || i + 1 == numSteps) printf("proveStep %5llu : %.1f msec\n", (unsigned long long)(i + 1), msec(clk));
		else if (i == 3) printf("...\n");
	}
	printf("prove total     : %.1f msec for %llu steps (%zu hashes/step, %.3f msec/hash)\n", total, (unsigned long long)numSteps, k, total / double(numSteps * k));
	std::vector<F> zOut;
	clk.clear();
	clk.begin();
	bool ok = snark.verify(zOut, pp, numSteps, z0);
	clk.end();
	printf("self verify     : %s (%.1f msec)\n", ok ? "ok" : "NG", msec(clk));
	if (!ok) return 1;
	printf("z_n             : %s\n", zOut[0].getStr(16).c_str());
	std::vector<uint8_t> buf(snark.getSerializedByteSize());
	if (snark.serialize(buf.data(), buf.size()) != buf.size()) {
		fprintf(stderr, "serialize failed\n");
		return 1;
	}
	std::ofstream ofs(file, std::ios::binary);
	ofs.write(reinterpret_cast<const char*>(buf.data()), buf.size());
	if (!ofs) {
		fprintf(stderr, "can't write %s\n", file);
		return 1;
	}
	printf("IVC proof       : %s (%zu bytes, contains the witnesses : not zero-knowledge)\n", file, buf.size());
	// compressed SNARK
	std::vector<uint8_t> cbuf;
	bool okc = false;
	if (preprocessing) {
		okc = c2 ? compress<CompressedSNARKPPc2>(cbuf, pp, snark) : compress<CompressedSNARKPP>(cbuf, pp, snark);
	} else if (pp.isKZG()) {
		okc = c2 ? compress<CompressedSNARKKZGc2>(cbuf, pp, snark) : compress<CompressedSNARKKZG>(cbuf, pp, snark);
	} else {
		okc = compress<CompressedSNARK>(cbuf, pp, snark);
	}
	if (!okc) return 1;
	std::string cfile = std::string(file) + ".z";
	std::ofstream cofs(cfile.c_str(), std::ios::binary);
	cofs.write(reinterpret_cast<const char*>(cbuf.data()), cbuf.size());
	if (!cofs) {
		fprintf(stderr, "can't write %s\n", cfile.c_str());
		return 1;
	}
	printf("compressed proof: %s (%zu bytes, zero-knowledge, %s)\n", cfile.c_str(), cbuf.size(), kindName(pp, preprocessing, c2));
	return 0;
}

int verify(uint64_t numSteps, size_t k, const F& x0, const char *file, const char *kzgArg, bool preprocessing, bool c2)
{
	HashChainCircuit step(k);
	PublicParams pp;
	if (!setup(pp, step, kzgArg, preprocessing)) return 1;
	cybozu::Mmap m(file); // throw if the file is not found
	const uint8_t *buf = reinterpret_cast<const uint8_t*>(m.get());
	const size_t size = size_t(m.size());
	RecursiveSNARK snark;
	if (snark.deserialize(buf, size) != size) {
		fprintf(stderr, "deserialize failed (broken proof)\n");
		return 1;
	}
	printf("IVC proof       : %s (%zu bytes, %llu steps)\n", file, size, (unsigned long long)snark.numSteps());
	std::vector<F> z0(1, x0), zOut;
	Clock clk;
	clk.begin();
	bool ok = snark.verify(zOut, pp, numSteps, z0);
	clk.end();
	printf("verify IVC      : %s (%.1f msec, independent of numSteps)\n", ok ? "ok" : "NG", msec(clk));
	if (!ok) return 1;
	// the compressed proof
	std::string cfile = std::string(file) + ".z";
	// the compressed proof is optional
	std::unique_ptr<cybozu::Mmap> cm;
	try {
		cm.reset(new cybozu::Mmap(cfile));
	} catch (std::exception&) {
	}
	if (cm) {
		const uint8_t *cbuf = reinterpret_cast<const uint8_t*>(cm->get());
		const size_t csize = size_t(cm->size());
		printf("compressed proof: %s (%zu bytes, %s)\n", cfile.c_str(), csize, kindName(pp, preprocessing, c2));
		std::vector<F> zOut2;
		bool ok2 = false;
		if (preprocessing) {
			ok2 = c2 ? verifyCompressed<CompressedSNARKPPc2>(zOut2, pp, cbuf, csize, numSteps, z0) : verifyCompressed<CompressedSNARKPP>(zOut2, pp, cbuf, csize, numSteps, z0);
		} else if (pp.isKZG()) {
			ok2 = c2 ? verifyCompressed<CompressedSNARKKZGc2>(zOut2, pp, cbuf, csize, numSteps, z0) : verifyCompressed<CompressedSNARKKZG>(zOut2, pp, cbuf, csize, numSteps, z0);
		} else {
			ok2 = verifyCompressed<CompressedSNARK>(zOut2, pp, cbuf, csize, numSteps, z0);
		}
		if (!ok2 || zOut2 != zOut) return 1;
	}
	printf("z_n (proved)    : %s\n", zOut[0].getStr(16).c_str());
	// the native computation for comparison
	clk.clear();
	clk.begin();
	F z = x0;
	for (uint64_t i = 0; i < numSteps; i++) step.native(z);
	clk.end();
	printf("z_n (native)    : %s (%llu hashes, %.1f msec)\n", z.getStr(16).c_str(), (unsigned long long)(numSteps * k), msec(clk));
	printf("match           : %s\n", z == zOut[0] ? "yes" : "NO");
	return z == zOut[0] ? 0 : 1;
}

int main(int argc, char *argv[])
try {
	std::string cmd, x0Str, file, ptau;
	uint64_t numSteps;
	size_t k;
	bool kzg, preprocessing, c2;
	cybozu::Option opt;
	opt.appendParam(&cmd, "cmd", ": prove or verify");
	opt.appendOpt(&numSteps, 10, "n", ": the number of IVC steps");
	opt.appendOpt(&k, 100, "k", ": the number of Poseidon hashes per step");
	opt.appendOpt(&x0Str, "123", "x", ": the initial value (decimal or 0x hex)");
	opt.appendOpt(&file, "proof.bin", "o", ": the IVC proof file (the compressed proof is <file>.z)");
	opt.appendBoolOpt(&kzg, "kzg", ": HyperKZG with an INSECURE fixed SRS (demo only)");
	opt.appendOpt(&ptau, "", "ptau", ": HyperKZG with the snarkjs .ptau file");
	opt.appendBoolOpt(&preprocessing, "pp", ": the preprocessing SNARK (MicroSpartan, with -kzg or -ptau)");
	opt.appendBoolOpt(&c2, "c2", ": HyperKZGc2 (the opening by two commitments, with -kzg or -ptau)");
	opt.appendHelp("h", ": show this message");
	if (!opt.parse(argc, argv) || (cmd != "prove" && cmd != "verify") || numSteps == 0 || k == 0 || (kzg && !ptau.empty()) || ((preprocessing || c2) && !kzg && ptau.empty())) {
		opt.usage();
		return 1;
	}
	if (!initAll()) {
		fprintf(stderr, "initAll failed\n");
		return 1;
	}
	F x0;
	bool b;
	x0.setStr(&b, x0Str.c_str());
	if (!b) {
		fprintf(stderr, "bad x0 %s\n", x0Str.c_str());
		return 1;
	}
	const char *kzgArg = kzg ? "kzg" : ptau.empty() ? 0 : ptau.c_str();
	if (cmd == "prove") return prove(numSteps, k, x0, file.c_str(), kzgArg, preprocessing, c2);
	return verify(numSteps, k, x0, file.c_str(), kzgArg, preprocessing, c2);
} catch (std::exception& e) {
	fprintf(stderr, "error : %s\n", e.what());
	return 1;
}
