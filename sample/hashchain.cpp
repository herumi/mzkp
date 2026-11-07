/*
	demo of the IVC : a hash chain z_{i+1} = Poseidon^k(z_i)

	prove  : hashchain prove  <numSteps> <k> <x0> <proof.bin>
	verify : hashchain verify <numSteps> <k> <x0> <proof.bin>

	The prover computes n = numSteps steps (n k Poseidon hashes) and writes the IVC proof.
	The verifier regenerates the (deterministic) public parameters, reads the proof and verifies it in a time independent of numSteps.
	Note : the IVC proof contains the witnesses, so this is a demo of verifiable computation, not of zero-knowledge.
*/
#include <mnova/mnova.hpp>
#include <cybozu/benchmark.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include <fstream>
#include <iterator>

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

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 3e6; }

int usage()
{
	fprintf(stderr, "usage : hashchain prove|verify <numSteps> <k> <x0> <proof.bin>\n"
		"  numSteps : the number of IVC steps\n"
		"  k        : the number of Poseidon hashes per step\n"
		"  x0       : the initial value (decimal or 0x hex)\n");
	return 1;
}

bool setup(PublicParams& pp, const HashChainCircuit& step)
{
	cybozu::CpuClock clk;
	clk.begin();
	if (!pp.setup(step)) {
		fprintf(stderr, "setup failed\n");
		return false;
	}
	clk.end();
	printf("setup           : %.1f msec (primary %u constraints, secondary %u constraints)\n", msec(clk), pp.shape1.numCons, pp.shape2.numCons);
	printf("pp digest       : %s\n", pp.digest1.getStr(16).c_str());
	return true;
}

int prove(uint64_t numSteps, size_t k, const F& x0, const char *file)
{
	HashChainCircuit step(k);
	PublicParams pp;
	if (!setup(pp, step)) return 1;
	std::vector<F> z0(1, x0);
	RecursiveSNARK snark;
	cybozu::CpuClock clk;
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
	printf("proof           : %s (%zu bytes)\n", file, buf.size());
	printf("note : the IVC proof contains the witnesses, so it is not zero-knowledge (a demo of verifiable computation)\n");
	return 0;
}

int verify(uint64_t numSteps, size_t k, const F& x0, const char *file)
{
	HashChainCircuit step(k);
	PublicParams pp;
	if (!setup(pp, step)) return 1;
	std::ifstream ifs(file, std::ios::binary);
	if (!ifs) {
		fprintf(stderr, "can't read %s\n", file);
		return 1;
	}
	std::vector<uint8_t> buf((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
	RecursiveSNARK snark;
	if (snark.deserialize(buf.data(), buf.size()) != buf.size()) {
		fprintf(stderr, "deserialize failed (broken proof)\n");
		return 1;
	}
	printf("proof           : %s (%zu bytes, %llu steps)\n", file, buf.size(), (unsigned long long)snark.numSteps());
	std::vector<F> z0(1, x0), zOut;
	cybozu::CpuClock clk;
	clk.begin();
	bool ok = snark.verify(zOut, pp, numSteps, z0);
	clk.end();
	printf("verify          : %s (%.1f msec, independent of numSteps)\n", ok ? "ok" : "NG", msec(clk));
	if (!ok) return 1;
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
{
	if (argc != 6) return usage();
	const std::string cmd = argv[1];
	const uint64_t numSteps = strtoull(argv[2], 0, 0);
	const size_t k = strtoul(argv[3], 0, 0);
	if (numSteps == 0 || k == 0) return usage();
	if (!initAll()) {
		fprintf(stderr, "initAll failed\n");
		return 1;
	}
	F x0;
	bool b;
	x0.setStr(&b, argv[4]);
	if (!b) {
		fprintf(stderr, "bad x0 %s\n", argv[4]);
		return 1;
	}
	if (cmd == "prove") return prove(numSteps, k, x0, argv[5]);
	if (cmd == "verify") return verify(numSteps, k, x0, argv[5]);
	return usage();
}
