#include <mzkp/mzkp.hpp>
#include <mzkp/pbkdf2.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <string>

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef Pbkdf2Sha256<F> Pbkdf2;
typedef Pbkdf2::Secret Secret;

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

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

// the values are made by hashlib.pbkdf2_hmac('sha256', ...) of Python
struct Vec {
	const char *password;
	const char *salt;
	uint64_t c;
	uint32_t blockIndex;
	const char *dk;
};

const Vec g_vec[] = {
	// RFC 7914 section 11 (the two blocks of dkLen = 64)
	{ "passwd", "salt", 1, 1, "55ac046e56e3089fec1691c22544b605f94185216dde0465e68b9d57c20dacbc" },
	{ "passwd", "salt", 1, 2, "49ca9cccf179b645991664b39d77ef317c71b845b1e30bd509112041d3a19783" },
	{ "password", "salt", 1, 1, "120fb6cffcf8b32c43e7225256c4f837a86548c92ccc35480805987cb70be17b" },
	{ "password", "salt", 2, 1, "ae4d0c95af6b46d32d0adff928f06dd02a303f8ef3c251dfd6e2d85a95474c43" },
	{ "password", "salt", 3, 1, "ad35240ac683febfaf3cd49d845473fbbbaa2437f5f82d5a415ae00ac76c6bfc" },
	{ "password", "salt", 4096, 1, "c5e478d59288c841aa530db6845c4c8d962893a001ce4e11a4963873aa98134a" },
	// RFC 7914 section 11
	{ "Password", "NaCl", 80000, 1, "4ddcd8f60b98be21830cee5ef22701f9641a4418d04c0414aeff08876b34ab56" },
	{ "Password", "NaCl", 80000, 2, "a1d425a1225833549adb841b51c9b3176a272bdebba1d078478f62b397f33c8d" },
	// a password longer than a block (hashed) and the longest salt (51 bytes)
	{
		"pppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppp",
		"sssssssssssssssssssssssssssssssssssssssssssssssssss",
		5, 1, "8d13238f368071a0d539a0cdc1731664ee7c0f6d88c12eb66ea045b7f5c99186"
	},
	{
		"pppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppp",
		"sssssssssssssssssssssssssssssssssssssssssssssssssss",
		5, 2, "f0b0321198ec8f0a96204c2566219e2c9999d56fe1a09e5044eebd34063b2be4"
	},
	{ "", "", 2, 1, "97398411d6aea43a77acef92226ab8278d4db0668bd1d7a76a725f7680ac45c5" },
};

CYBOZU_TEST_AUTO(native)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const Vec& v = g_vec[i];
		uint8_t dk[32];
		CYBOZU_TEST_ASSERT(pbkdf2Sha256(dk, v.password, strlen(v.password), v.salt, strlen(v.salt), v.c, v.blockIndex));
		CYBOZU_TEST_EQUAL(toHex(dk, 32), v.dk);
	}
	uint8_t dk[32];
	const std::string salt(52, 's');
	CYBOZU_TEST_ASSERT(!pbkdf2Sha256(dk, "a", 1, salt.c_str(), salt.size(), 1));
	CYBOZU_TEST_ASSERT(!pbkdf2Sha256(dk, "a", 1, "s", 1, 0));
}

CYBOZU_TEST_AUTO(pack)
{
	uint8_t b[16], b2[16];
	for (size_t i = 0; i < 16; i++) b[i] = uint8_t(i * 17 + 3);
	F x;
	Pbkdf2::bytesToElem(x, b);
	CYBOZU_TEST_ASSERT(Pbkdf2::elemToBytes(b2, x));
	CYBOZU_TEST_EQUAL_ARRAY(b, b2, 16);
	// the last byte is the lowest
	memset(b, 0, sizeof(b));
	b[15] = 5;
	Pbkdf2::bytesToElem(x, b);
	CYBOZU_TEST_EQUAL(x, F(5));
	const uint32_t w[4] = { 0, 0, 1, 2 };
	Pbkdf2::wordsToElem(x, w);
	CYBOZU_TEST_EQUAL(x, F(uint64_t(1) << 32) + F(2));
	// not a 128-bit value
	x = -1;
	CYBOZU_TEST_ASSERT(!Pbkdf2::elemToBytes(b2, x));
	// z0
	std::vector<F> z0;
	const std::string salt(52, 's');
	CYBOZU_TEST_ASSERT(!Pbkdf2::makeZ0(z0, salt.c_str(), 52, F(1)));
	CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(z0, salt.c_str(), 51, F(7)));
	CYBOZU_TEST_EQUAL(z0.size(), Pbkdf2::ARITY);
	CYBOZU_TEST_EQUAL(z0[Pbkdf2::Z_COMM], F(7));
	CYBOZU_TEST_EQUAL(z0[Pbkdf2::Z_FIRST], F(1));
	CYBOZU_TEST_ASSERT(z0[Pbkdf2::Z_T].isZero() && z0[Pbkdf2::Z_T + 1].isZero());
}

/*
	one step by the constraint system : zOut for zIn
	return the satisfiability (the shape is checked against S if S is not empty)
*/
bool runStep(std::vector<F>& zOut, const Secret& secret, const std::vector<F>& zIn, R1CSShape<F> *pS = 0)
{
	ConstraintSystem<F> cs(true);
	std::vector<L> in(Pbkdf2::ARITY), out(Pbkdf2::ARITY);
	for (size_t i = 0; i < Pbkdf2::ARITY; i++) in[i] = cs.allocInputLin(zIn[i]);
	Pbkdf2::step(cs, secret, in.data(), out.data());
	zOut.resize(Pbkdf2::ARITY);
	for (size_t i = 0; i < Pbkdf2::ARITY; i++) zOut[i] = out[i].value;
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	if (pS) {
		if (pS->numCons == 0) {
			*pS = S;
		} else {
			CYBOZU_TEST_ASSERT(S == *pS);
		}
	}
	std::vector<F> W, X;
	cs.getWitness(W, X);
	// the witness made without the shape is the same
	{
		ConstraintSystem<F> cs2(false);
		std::vector<L> in2(Pbkdf2::ARITY), out2(Pbkdf2::ARITY);
		for (size_t i = 0; i < Pbkdf2::ARITY; i++) in2[i] = cs2.allocInputLin(zIn[i]);
		Pbkdf2::step(cs2, secret, in2.data(), out2.data());
		std::vector<F> W2, X2;
		cs2.getWitness(W2, X2);
		CYBOZU_TEST_ASSERT(W2 == W);
		CYBOZU_TEST_ASSERT(X2 == X);
		for (size_t i = 0; i < Pbkdf2::ARITY; i++) CYBOZU_TEST_EQUAL(out2[i].value, zOut[i]);
	}
	const F one = 1;
	return S.isSatZ(W.data(), one, X.data(), 0);
}

// the satisfiability of one step by the values only (for a wrong witness : the matrices are not necessary)
bool isSatStep(const Secret& secret, const std::vector<F>& zIn)
{
	ConstraintSystem<F> cs(false);
	std::vector<L> in(Pbkdf2::ARITY), out(Pbkdf2::ARITY);
	for (size_t i = 0; i < Pbkdf2::ARITY; i++) in[i] = cs.allocInputLin(zIn[i]);
	Pbkdf2::step(cs, secret, in.data(), out.data());
	return cs.ok;
}

CYBOZU_TEST_AUTO(step)
{
	R1CSShape<F> S;
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const Vec& v = g_vec[i];
		if (v.c > 5) continue;
		Secret secret;
		CYBOZU_TEST_ASSERT(secret.init(v.password, strlen(v.password)));
		F comm;
		secret.getCommitment(comm);
		std::vector<F> z, zNext;
		CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(z, v.salt, strlen(v.salt), comm, v.blockIndex));
		for (uint64_t j = 0; j < v.c; j++) {
			CYBOZU_TEST_ASSERT(runStep(zNext, secret, z, &S));
			CYBOZU_TEST_EQUAL(zNext[Pbkdf2::Z_COMM], comm);
			CYBOZU_TEST_ASSERT(zNext[Pbkdf2::Z_FIRST].isZero());
			// the padding of a 32-byte message
			CYBOZU_TEST_EQUAL(zNext[Pbkdf2::Z_BLOCK + 2], F(uint64_t(0x80000000)) * F(uint64_t(1) << 48) * F(uint64_t(1) << 48));
			CYBOZU_TEST_EQUAL(zNext[Pbkdf2::Z_BLOCK + 3], F(768));
			z = zNext;
		}
		uint8_t dk[32];
		CYBOZU_TEST_ASSERT(Pbkdf2::getDK(dk, z));
		CYBOZU_TEST_EQUAL(toHex(dk, 32), v.dk);
	}
	printf("step numCons=%u numVars=%u\n", S.numCons, S.numVars);
	// the shape of the default secret (the verifier) is the same, and it is not satisfied
	{
		Secret zero;
		// F() does not clear the value
		std::vector<F> z(Pbkdf2::ARITY, F(0)), zNext;
		CYBOZU_TEST_ASSERT(!runStep(zNext, zero, z, &S));
	}
	Secret secret;
	CYBOZU_TEST_ASSERT(secret.init("password", 8));
	F comm;
	secret.getCommitment(comm);
	std::vector<F> z0, z1, z2, zNext;
	CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(z0, "salt", 4, comm));
	CYBOZU_TEST_ASSERT(runStep(z1, secret, z0, &S));
	CYBOZU_TEST_ASSERT(runStep(z2, secret, z1, &S));
	// the masks hide U : the block of z1 is not the plain U_1 (= DK of one iteration)
	{
		uint8_t dk[32], b[16];
		CYBOZU_TEST_ASSERT(Pbkdf2::getDK(dk, z1));
		CYBOZU_TEST_ASSERT(!Pbkdf2::elemToBytes(b, z1[Pbkdf2::Z_BLOCK]) || memcmp(b, dk, 16) != 0);
		F u;
		Pbkdf2::bytesToElem(u, dk);
		CYBOZU_TEST_EQUAL(z1[Pbkdf2::Z_BLOCK], u + secret.mask[0]);
		Pbkdf2::bytesToElem(u, dk + 16);
		CYBOZU_TEST_EQUAL(z1[Pbkdf2::Z_BLOCK + 1], u + secret.mask[1]);
	}
	// another commitment of the same password : the state is different but the DK is the same
	{
		Secret s2;
		CYBOZU_TEST_ASSERT(s2.init("password", 8));
		F comm2;
		s2.getCommitment(comm2);
		CYBOZU_TEST_ASSERT(comm2 != comm);
		// the secret does not match the commitment of z
		CYBOZU_TEST_ASSERT(!isSatStep(s2, z0));
		CYBOZU_TEST_ASSERT(!isSatStep(s2, z1));
		std::vector<F> y0, y1;
		CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(y0, "salt", 4, comm2));
		CYBOZU_TEST_ASSERT(runStep(y1, s2, y0, &S));
		CYBOZU_TEST_ASSERT(y1[Pbkdf2::Z_BLOCK] != z1[Pbkdf2::Z_BLOCK]);
		CYBOZU_TEST_EQUAL(y1[Pbkdf2::Z_T], z1[Pbkdf2::Z_T]);
		CYBOZU_TEST_EQUAL(y1[Pbkdf2::Z_T + 1], z1[Pbkdf2::Z_T + 1]);
	}
	// a secret with a part changed (the commitment is that of the original)
	for (int k = 0; k < 5; k++) {
		Secret bad = secret;
		switch (k) {
		case 0: bad.st.I[3] ^= 1; break;
		case 1: bad.st.O[7] ^= 0x80000000; break;
		case 2: bad.mask[0] += 1; break;
		case 3: bad.mask[1] += 1; break;
		default: bad.blind += 1; break;
		}
		CYBOZU_TEST_ASSERT(!isSatStep(bad, z0));
		CYBOZU_TEST_ASSERT(!isSatStep(bad, z1));
	}
	// invalid states
	for (size_t k = 0; k < Pbkdf2::ARITY; k++) {
		if (k == Pbkdf2::Z_BLOCK + 2 || k == Pbkdf2::Z_BLOCK + 3 || k == Pbkdf2::Z_T || k == Pbkdf2::Z_T + 1) {
			// not a 128-bit value
			std::vector<F> bad = z1;
			bad[k] = -1;
			CYBOZU_TEST_ASSERT(!isSatStep(secret, bad));
			continue;
		}
		if (k == Pbkdf2::Z_COMM) {
			std::vector<F> bad = z1;
			bad[k] += 1;
			CYBOZU_TEST_ASSERT(!isSatStep(secret, bad));
		}
	}
	// the first flag removes the masks only when it is 0 : z1 with the flag 1 is not a 128-bit block (the masks remain)
	{
		std::vector<F> bad = z1;
		bad[Pbkdf2::Z_FIRST] = 1;
		CYBOZU_TEST_ASSERT(!isSatStep(secret, bad));
	}
}

template<class CS>
void testCompressed(const char *name, const PublicParams& pp, const RecursiveSNARK& snark, uint64_t numSteps, const std::vector<F>& z0, const std::vector<F>& zIVC, const KZGSRS *srs = 0)
{
	typename CS::ProverKey pk;
	typename CS::VerifierKey vk;
	CYBOZU_TEST_ASSERT(CS::setup(pk, vk, pp));
	CS cs;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.prove(pp, pk, snark));
	clk.end();
	printf("%s prove %.1f msec", name, msec(clk));
	std::vector<F> zOut;
	clk.clear();
	clk.begin();
	CYBOZU_TEST_ASSERT(cs.verify(zOut, vk, pp, numSteps, z0));
	clk.end();
	printf(", verify %.1f msec, proof %zu bytes\n", msec(clk), cs.getSerializedByteSize());
	CYBOZU_TEST_ASSERT(zOut == zIVC);
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps + 1, z0));
	std::vector<F> badZ0 = z0;
	badZ0[Pbkdf2::Z_BLOCK] += 1;
	CYBOZU_TEST_ASSERT(!cs.verify(zOut, vk, pp, numSteps, badZ0));
	// the verifier makes the keys from the circuit without the secret
	{
		Pbkdf2Sha256StepCircuit vstep;
		PublicParams vpp;
		if (srs) {
			CYBOZU_TEST_ASSERT(vpp.setupKZG(vstep, *srs));
		} else {
			CYBOZU_TEST_ASSERT(vpp.setup(vstep));
		}
		CYBOZU_TEST_EQUAL(vpp.digest1, pp.digest1);
		typename CS::ProverKey pk2;
		typename CS::VerifierKey vk2;
		CYBOZU_TEST_ASSERT(CS::setup(pk2, vk2, vpp));
		std::vector<uint8_t> buf(cs.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(cs.serialize(buf.data(), buf.size()), buf.size());
		CS cs2;
		CYBOZU_TEST_EQUAL(cs2.deserialize(buf.data(), buf.size()), buf.size());
		CYBOZU_TEST_ASSERT(cs2.verify(zOut, vk2, vpp, numSteps, z0));
		CYBOZU_TEST_ASSERT(zOut == zIVC);
	}
}

CYBOZU_TEST_AUTO(ivc)
{
	const char *password = "password";
	const char *salt = "salt";
	const uint64_t numSteps = 3;
	Pbkdf2Sha256StepCircuit step;
	CYBOZU_TEST_ASSERT(step.secret.init(password, strlen(password)));
	F comm;
	step.secret.getCommitment(comm);
	PublicParams pp;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(pp.setup(step));
	clk.end();
	printf("setup %.1f msec, primary numCons=%u numVars=%u, secondary numCons=%u\n", msec(clk), pp.shape1.numCons, pp.shape1.numVars, pp.shape2.numCons);
	// the public parameters do not depend on the secret
	{
		Pbkdf2Sha256StepCircuit vstep;
		PublicParams vpp;
		CYBOZU_TEST_ASSERT(vpp.setup(vstep));
		CYBOZU_TEST_EQUAL(vpp.digest1, pp.digest1);
	}
	std::vector<F> z0;
	CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(z0, salt, strlen(salt), comm));
	RecursiveSNARK snark;
	CYBOZU_TEST_ASSERT(snark.init(pp, step, z0));
	std::vector<F> zOut;
	for (uint64_t i = 0; i < numSteps; i++) {
		clk.clear();
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.proveStep(pp, step));
		clk.end();
		printf("proveStep %d %.1f msec\n", int(i + 1), msec(clk));
		CYBOZU_TEST_ASSERT(snark.verify(zOut, pp, i + 1, z0));
		uint8_t dk[32], expected[32];
		CYBOZU_TEST_ASSERT(Pbkdf2::getDK(dk, zOut));
		CYBOZU_TEST_ASSERT(pbkdf2Sha256(expected, password, strlen(password), salt, strlen(salt), i + 1));
		CYBOZU_TEST_EQUAL_ARRAY(dk, expected, 32);
		CYBOZU_TEST_EQUAL(Pbkdf2::getCommitment(zOut), comm);
	}
	{
		uint8_t dk[32];
		CYBOZU_TEST_ASSERT(Pbkdf2::getDK(dk, zOut));
		CYBOZU_TEST_EQUAL(toHex(dk, 32), "ad35240ac683febfaf3cd49d845473fbbbaa2437f5f82d5a415ae00ac76c6bfc");
	}
	const std::vector<F> zIVC = zOut;
	// another salt, another commitment, another number of steps
	{
		std::vector<F> bad;
		CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(bad, "salu", 4, comm));
		CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps, bad));
		CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(bad, salt, strlen(salt), comm + 1));
		CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps, bad));
		CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(bad, salt, strlen(salt), comm, 2));
		CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps, bad));
		CYBOZU_TEST_ASSERT(!snark.verify(zOut, pp, numSteps - 1, z0));
	}
	// a step with another secret fails or makes a proof which is not accepted
	{
		RecursiveSNARK bad = snark;
		Pbkdf2Sha256StepCircuit other;
		CYBOZU_TEST_ASSERT(other.secret.init("Password", 8));
		const bool b = bad.proveStep(pp, other);
		CYBOZU_TEST_ASSERT(!b || !bad.verify(zOut, pp, numSteps + 1, z0));
	}
	testCompressed<CompressedSNARK>("compressed(IPA)", pp, snark, numSteps, z0, zIVC);
	// HyperKZG
	{
		KZGSRS srs;
		srs.setupInsecure(pp.ck1.size());
		PublicParams ppk;
		CYBOZU_TEST_ASSERT(ppk.setupKZG(step, srs));
		RecursiveSNARK sk;
		CYBOZU_TEST_ASSERT(sk.init(ppk, step, z0));
		for (uint64_t i = 0; i < numSteps; i++) CYBOZU_TEST_ASSERT(sk.proveStep(ppk, step));
		CYBOZU_TEST_ASSERT(sk.verify(zOut, ppk, numSteps, z0));
		CYBOZU_TEST_ASSERT(zOut == zIVC);
		testCompressed<CompressedSNARKKZG>("compressed(HyperKZG)", ppk, sk, numSteps, z0, zIVC, &srs);
	}
}

template<class S>
void testKey(const char *name, const KZGSRS *srs)
{
	// the verifier : the circuit without the secret
	Pbkdf2Sha256KeyCircuit vc;
	DirectPublicParams vpp;
	if (srs) {
		CYBOZU_TEST_ASSERT(vpp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(vpp.setup(vc));
	}
	typename S::ProverKey vpk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(vpk, vk, vpp));
	const char *passwords[] = {
		"", "password",
		"0123456789012345678901234567890123456789012345678901234567890123", // 64 bytes
		"pppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppppp", // hashed
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(passwords); i++) {
		Pbkdf2Sha256KeyCircuit c;
		CYBOZU_TEST_ASSERT(c.secret.init(passwords[i], strlen(passwords[i])));
		F comm;
		c.secret.getCommitment(comm);
		// the public parameters do not depend on the secret
		DirectPublicParams pp;
		if (srs) {
			CYBOZU_TEST_ASSERT(pp.setupKZG(c, *srs));
		} else {
			CYBOZU_TEST_ASSERT(pp.setup(c));
		}
		CYBOZU_TEST_EQUAL_ARRAY(pp.digest, vpp.digest, 32);
		typename S::ProverKey pk;
		typename S::VerifierKey vk0;
		CYBOZU_TEST_ASSERT(S::setup(pk, vk0, pp));
		S snark;
		std::vector<F> X;
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
		clk.end();
		CYBOZU_TEST_EQUAL(X.size(), size_t(1));
		CYBOZU_TEST_EQUAL(X[0], comm);
		std::vector<uint8_t> buf(snark.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(snark.serialize(buf.data(), buf.size()), buf.size());
		S s2;
		CYBOZU_TEST_EQUAL(s2.deserialize(buf.data(), buf.size()), buf.size());
		cybozu::CpuClock vclk;
		vclk.begin();
		CYBOZU_TEST_ASSERT(s2.verify(vk, vpp, X));
		vclk.end();
		if (i == 0) printf("%s numCons=%u numVars=%u prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, pp.numCons(), pp.numVars(), msec(clk), msec(vclk), buf.size());
		std::vector<F> badX = X;
		badX[0] += 1;
		CYBOZU_TEST_ASSERT(!s2.verify(vk, vpp, badX));
		if (i != 1) continue;
		// the commitment is that of the step circuit
		{
			std::vector<F> z0;
			CYBOZU_TEST_ASSERT(Pbkdf2::makeZ0(z0, "salt", 4, comm));
			CYBOZU_TEST_EQUAL(Pbkdf2::getCommitment(z0), X[0]);
		}
		// a key which does not match the states, or states which are not made from a key
		for (int k = 0; k < 6; k++) {
			Pbkdf2Sha256KeyCircuit bad = c;
			switch (k) {
			case 0: bad.secret.key[0] ^= 1; break;
			case 1: bad.secret.key[63] ^= 0x80; break;
			case 2: bad.secret.st.I[0] ^= 1; break;
			case 3: bad.secret.st.O[7] ^= 1; break;
			case 4:
				// the states of another key with the commitment of them
				bad.secret.st.init("Password", 8);
				break;
			default:
				// another key block with the same states
				memset(bad.secret.key, 0, sizeof(bad.secret.key));
				break;
			}
			S t;
			CYBOZU_TEST_ASSERT(!t.prove(pp, pk, bad));
		}
		// the proof of another secret of the same password is not for this commitment
		{
			Pbkdf2Sha256KeyCircuit c2;
			CYBOZU_TEST_ASSERT(c2.secret.init(passwords[i], strlen(passwords[i])));
			S t;
			std::vector<F> X2;
			CYBOZU_TEST_ASSERT(t.prove(pp, pk, c2, &X2));
			CYBOZU_TEST_ASSERT(X2[0] != X[0]);
			CYBOZU_TEST_ASSERT(t.verify(vk, vpp, X2));
			CYBOZU_TEST_ASSERT(!t.verify(vk, vpp, X));
		}
	}
}

CYBOZU_TEST_AUTO(key)
{
	// the key block of Secret
	{
		Secret s;
		CYBOZU_TEST_ASSERT(s.init("password", 8));
		uint8_t k[64] = {};
		memcpy(k, "password", 8);
		CYBOZU_TEST_EQUAL_ARRAY(s.key, k, 64);
		HmacSha256State st;
		st.init("password", 8);
		CYBOZU_TEST_EQUAL_ARRAY(s.st.I, st.I, 8);
		CYBOZU_TEST_EQUAL_ARRAY(s.st.O, st.O, 8);
	}
	testKey<DirectSNARK>("key(IPA)", 0);
	Pbkdf2Sha256KeyCircuit c;
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testKey<DirectSNARKKZG>("key(HyperKZG)", &srs);
}
