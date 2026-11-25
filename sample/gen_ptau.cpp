/*
	generate an INSECURE powers-of-tau file (snarkjs .ptau format) of the curve of mnova for tests and demos

	gen_ptau power [output]

	The file has 2^(power+1) - 1 points of G1 and H, tau H, tau^2 H, tau^3 H of G2, and it is read by KZGSRS::loadPtau (-ptau of the samples).
	tau is a random scalar generated and discarded by this program, so whoever runs it could have kept tau :
	the SRS is NOT sound and must be replaced by the result of a ceremony for a real use.
	The default output is ptau254_insecure_<power>.ptau (BN254), ptau382_insecure_<power>.ptau (BN382) or ptau381_insecure_<power>.ptau (BLS12-381).
*/
#include <mnova/mnova.hpp>
#include <stdio.h>
#include <stdlib.h>
#include <string>

int main(int argc, char *argv[])
{
	if (argc < 2) {
		fprintf(stderr, "gen_ptau power [output]\n");
		return 1;
	}
	const int power = atoi(argv[1]);
	if (power < 2 || power > 28) {
		fprintf(stderr, "power must be in [2, 28]\n");
		return 1;
	}
	if (!mnova::initAll()) {
		fprintf(stderr, "initAll failed\n");
		return 1;
	}
	char name[64];
	snprintf(name, sizeof(name), "ptau%d_insecure_%02d.ptau", int(mcl::Fp::getBitSize() <= 256 ? 254 : mcl::Fp::getBitSize()), power);
	const std::string out = argc > 2 ? argv[2] : name;
	const size_t n = (size_t(1) << (power + 1)) - 1;
	mnova::KZGSRS srs;
	srs.setupInsecure(n);
	if (!srs.isValid() || !srs.savePtau(out.c_str(), uint32_t(power))) {
		fprintf(stderr, "can't write %s\n", out.c_str());
		return 1;
	}
	// read it back
	mnova::KZGSRS t;
	if (!t.loadPtau(out.c_str(), n) || t.tauG1[n - 1] != srs.tauG1[n - 1] || t.tauG2 != srs.tauG2) {
		fprintf(stderr, "verification of %s failed\n", out.c_str());
		return 1;
	}
	printf("%s : %zu points of G1 (INSECURE : for tests only)\n", out.c_str(), n);
	return 0;
}
