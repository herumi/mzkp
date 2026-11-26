#include <mnova/mnova.hpp>
#include <mnova/jpki.hpp>
#include <mnova/hidden.hpp>
#include <mnova/bbs.hpp>
#define CYBOZU_TEST_DISABLE_AUTO_RUN
#include <cybozu/test.hpp>
#include <cybozu/option.hpp>
#include <map>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>
#include "jpki_test_cert.hpp"

using namespace mnova;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef Sha256Gadget<F> Sha;
typedef JpkiGadget<F> Gadget;
typedef BigNumGadget<F> Big;

cybozu::XorShift g_rg;
const size_t g_numCert = CYBOZU_NUM_OF_ARRAY(g_jpkiTestCertTbl);
/*
	-full : all the negative tests for all the certificates and the proofs of all the certificates (slow)
	default : all the kinds of the tests are run once (the negative tests of the circuits and the proofs by IPA for the first certificate,
	the wrong paddings of hashVar for sampled bytes), and the other certificates are tested only for the satisfiability
*/
bool g_full = false;
// the number of the certificates for the proofs
size_t numProofCert() { return g_full ? 3 : 1; }

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(initAll());
}

bool isSat(const ConstraintSystem<F>& cs)
{
	if (!cs.ok) return false;
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	std::vector<F> W, X;
	cs.getWitness(W, X);
	const F one = 1;
	return S.isSatZ(W.data(), one, X.data(), 0);
}

BigUint getCaN()
{
	BigUint n;
	CYBOZU_TEST_ASSERT(n.setStr(g_jpkiTestCaN));
	return n;
}

// the parameters for the test certificates (tbs is at most 1229 bytes)
jpki::Param getParam()
{
	jpki::Param param;
	param.maxBlocks = 20;
	return param;
}

uint8_t getByte(const std::vector<L>& bits, size_t i)
{
	uint8_t c = 0;
	for (size_t j = 0; j < 8; j++) {
		const F& v = bits[8 * i + j].value;
		CYBOZU_TEST_ASSERT(v.isZero() || v.isOne());
		if (v.isOne()) c |= uint8_t(1 << j);
	}
	return c;
}

/*
	hashVar on padded with the hint len
	return true if the constraints are satisfied
*/
bool runHashVar(uint8_t h[32], size_t *numCons, const std::vector<uint8_t>& padded, size_t len)
{
	ConstraintSystem<F> cs(true);
	std::vector<L> bits, digest;
	Sha::allocBytes(cs, bits, padded.data(), padded.size());
	L lenOut;
	Sha::hashVar(cs, digest, lenOut, bits, len);
	if (lenOut.value != F(uint64_t(len))) return false;
	for (size_t i = 0; i < 32; i++) h[i] = getByte(digest, i);
	if (numCons) *numCons = cs.numCons();
	return isSat(cs);
}

CYBOZU_TEST_AUTO(hashVar)
{
	const size_t maxBlocks = 3;
	const size_t lenTbl[] = { 0, 1, 2, 54, 55, 56, 57, 63, 64, 65, 118, 119, 120, 121, 127, 128, 182, 183 };
	size_t numCons0 = 0;
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(lenTbl); i++) {
		const size_t len = lenTbl[i];
		std::vector<uint8_t> m(len), padded;
		for (size_t j = 0; j < len; j++) m[j] = uint8_t(g_rg.get32());
		CYBOZU_TEST_ASSERT(Sha::makePadded(padded, m.data(), len, maxBlocks));
		uint8_t h[32], h2[32];
		size_t numCons = 0;
		CYBOZU_TEST_ASSERT(runHashVar(h, &numCons, padded, len));
		cybozu::Sha256 sha;
		sha.digest(h2, 32, m.data(), len);
		CYBOZU_TEST_EQUAL_ARRAY(h, h2, 32);
		// the shape does not depend on len
		if (i == 0) {
			numCons0 = numCons;
			printf("hashVar maxBlocks=%zu : %zu constraints\n", maxBlocks, numCons);
		}
		CYBOZU_TEST_EQUAL(numCons, numCons0);
		// a wrong length
		CYBOZU_TEST_ASSERT(!runHashVar(h, 0, padded, len + 1));
		if (len > 0) CYBOZU_TEST_ASSERT(!runHashVar(h, 0, padded, len - 1));
		// a wrong padding : each byte after the message (-full), otherwise the first two, the last two and every 13th byte
		for (size_t j = len; j < padded.size(); j++) {
			if (!g_full && j > len + 1 && j + 2 < padded.size() && (j - len) % 13 != 0) continue;
			std::vector<uint8_t> bad = padded;
			bad[j] ^= uint8_t(1 << (g_rg.get32() % 8));
			CYBOZU_TEST_ASSERT(!runHashVar(h, 0, bad, len));
		}
	}
	// too long
	{
		std::vector<uint8_t> m(184), padded;
		CYBOZU_TEST_ASSERT(!Sha::makePadded(padded, m.data(), m.size(), maxBlocks));
	}
	// the padding of an extra block (a valid padding of another number of blocks) is rejected
	{
		const size_t len = 10;
		std::vector<uint8_t> m(len, 'a'), padded;
		CYBOZU_TEST_ASSERT(Sha::makePadded(padded, m.data(), len, maxBlocks));
		std::vector<uint8_t> bad = padded;
		bad[63] = 0;
		bad[127] = len * 8;
		uint8_t h[32];
		CYBOZU_TEST_ASSERT(!runHashVar(h, 0, bad, len));
	}
}

CYBOZU_TEST_AUTO(shift)
{
	const size_t n = 37;
	const size_t outLenTbl[] = { 1, 5, 37, 50 };
	for (size_t t = 0; t < CYBOZU_NUM_OF_ARRAY(outLenTbl); t++) {
		const size_t outLen = outLenTbl[t];
		for (size_t off = 0; off < 64; off++) {
			ConstraintSystem<F> cs(true);
			std::vector<L> in(n), out, ob(6);
			for (size_t i = 0; i < n; i++) in[i] = cs.allocLin(F(uint64_t(i + 1)));
			for (size_t i = 0; i < 6; i++) ob[i] = cs.allocBit((off >> i) & 1);
			Gadget::shift(cs, out, in, ob, outLen);
			CYBOZU_TEST_EQUAL(out.size(), outLen);
			for (size_t i = 0; i < outLen; i++) {
				const uint64_t expected = i + off < n ? i + off + 1 : 0;
				CYBOZU_TEST_EQUAL(out[i].value, F(expected));
			}
			CYBOZU_TEST_ASSERT(isSat(cs));
		}
	}
}

CYBOZU_TEST_AUTO(parse)
{
	const jpki::Param param = getParam();
	for (size_t i = 0; i < g_numCert; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		jpki::Cert cert;
		CYBOZU_TEST_ASSERT(cert.parse(tc.der, tc.size));
		CYBOZU_TEST_EQUAL(cert.sig.size(), jpki::RSA_BYTE);
		for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
			jpki::AttrPos pos;
			CYBOZU_TEST_ASSERT(jpki::findAttr(pos, cert.tbs.data(), cert.tbs.size(), jpki::getOidLast(j), param.tag[j], param.maxLen[j]));
			const std::string v(reinterpret_cast<const char*>(cert.tbs.data()) + pos.valOff, pos.len);
			CYBOZU_TEST_EQUAL(v, std::string(tc.attr[j]));
			// too long
			if (pos.len > 0) CYBOZU_TEST_ASSERT(!jpki::findAttr(pos, cert.tbs.data(), cert.tbs.size(), jpki::getOidLast(j), param.tag[j], pos.len - 1));
			// another tag
			CYBOZU_TEST_ASSERT(!jpki::findAttr(pos, cert.tbs.data(), cert.tbs.size(), jpki::getOidLast(j), 0x13, param.maxLen[j]));
		}
		// truncated
		CYBOZU_TEST_ASSERT(!cert.parse(tc.der, tc.size - 1));
		// the public key and the validity
		size_t off = 0;
		uint64_t notAfter = 0;
		CYBOZU_TEST_ASSERT(jpki::findSpki(off, cert.tbs.data(), cert.tbs.size()));
		CYBOZU_TEST_ASSERT(memcmp(cert.tbs.data() + off, jpki::getSpkiPrefix(), jpki::SPKI_PREFIX_SIZE) == 0);
		CYBOZU_TEST_ASSERT(!jpki::findSpki(off, cert.tbs.data(), off + jpki::SPKI_SIZE - 1));
		CYBOZU_TEST_ASSERT(jpki::findValidity(off, notAfter, cert.tbs.data(), cert.tbs.size()));
		CYBOZU_TEST_EQUAL(notAfter, tc.notAfter);
		CYBOZU_TEST_ASSERT(!jpki::findValidity(off, notAfter, cert.tbs.data(), off + jpki::VALIDITY_SIZE - 1));
	}
}

// getAttr on tbs with the offset off
bool runGetAttr(std::string& v, size_t *numCons, const std::vector<uint8_t>& tbs, size_t off, size_t idx, const jpki::Param& param)
{
	ConstraintSystem<F> cs(true);
	std::vector<L> bits, bytes, val;
	Sha::allocBytes(cs, bits, tbs.data(), tbs.size());
	Gadget::bitsToBytes(bytes, bits);
	L len;
	Gadget::getAttr(cs, len, val, bytes, off, jpki::getOidLast(idx), param.tag[idx], param.maxLen[idx]);
	const size_t n = Gadget::toSize(len.value);
	v.clear();
	bool ok = n <= val.size();
	for (size_t i = 0; i < val.size(); i++) {
		const size_t c = Gadget::toSize(val[i].value);
		if (i < n) {
			v += char(c);
		} else if (c != 0) {
			ok = false;
		}
	}
	// the scalar
	L m;
	Gadget::attrToScalar(cs, m, len, val);
	F m2;
	if (!jpki::attrToScalar(m2, v.data(), v.size(), param.maxLen[idx]) || m.value != m2) ok = false;
	if (numCons) *numCons = cs.numCons();
	return isSat(cs) && ok;
}

CYBOZU_TEST_AUTO(getAttr)
{
	const jpki::Param param = getParam();
	size_t numCons0[jpki::NUM_ATTR] = {};
	for (size_t i = 0; i < g_numCert; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		jpki::Cert cert;
		CYBOZU_TEST_ASSERT(cert.parse(tc.der, tc.size));
		std::vector<uint8_t> tbs = cert.tbs;
		tbs.resize(param.maxBlocks * 64);
		for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
			jpki::AttrPos pos;
			CYBOZU_TEST_ASSERT(jpki::findAttr(pos, cert.tbs.data(), cert.tbs.size(), jpki::getOidLast(j), param.tag[j], param.maxLen[j]));
			std::string v;
			size_t numCons = 0;
			CYBOZU_TEST_ASSERT(runGetAttr(v, &numCons, tbs, pos.off, j, param));
			CYBOZU_TEST_EQUAL(v, std::string(tc.attr[j]));
			if (i == 0) {
				numCons0[j] = numCons;
				printf("getAttr %zu maxLen=%zu : %zu constraints (with the bits of tbs and the scalar)\n", j, param.maxLen[j], numCons);
			}
			CYBOZU_TEST_EQUAL(numCons, numCons0[j]);
			// wrong offsets
			CYBOZU_TEST_ASSERT(!runGetAttr(v, 0, tbs, pos.off + 1, j, param));
			CYBOZU_TEST_ASSERT(!runGetAttr(v, 0, tbs, pos.off - 1, j, param));
			CYBOZU_TEST_ASSERT(!runGetAttr(v, 0, tbs, 0, j, param));
			// the offset of another attribute
			CYBOZU_TEST_ASSERT(!runGetAttr(v, 0, tbs, pos.off, (j + 1) % jpki::NUM_ATTR, param));
			// another tag
			jpki::Param p2 = param;
			p2.tag[j] = 0x13;
			CYBOZU_TEST_ASSERT(!runGetAttr(v, 0, tbs, pos.off, j, p2));
			// the value is longer than maxLen
			if (pos.len > 0) {
				p2 = param;
				p2.maxLen[j] = pos.len - 1;
				CYBOZU_TEST_ASSERT(!runGetAttr(v, 0, tbs, pos.off, j, p2));
			}
			p2 = param;
			p2.maxLen[j] = pos.len;
			CYBOZU_TEST_ASSERT(runGetAttr(v, 0, tbs, pos.off, j, p2));
		}
	}
}

// the expected public input of the circuit
void getExpectedX(std::vector<F>& X, const JpkiCertCircuit& c, const JpkiTestCert& tc, const F& blind)
{
	F m[jpki::NUM_ATTR], com;
	for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
		CYBOZU_TEST_ASSERT(jpki::attrToScalar(m[j], tc.attr[j], strlen(tc.attr[j]), c.param.maxLen[j]));
	}
	jpki::commit(com, m, blind);
	c.makeX(X, getCaN(), com);
}

bool synth(std::vector<F> *X, R1CSShape<F> *S, const JpkiCertCircuit& c)
{
	ConstraintSystem<F> cs(true);
	if (!c.synthesize(cs)) return false;
	if (X) *X = cs.getInputs();
	if (S) CYBOZU_TEST_ASSERT(cs.getShape(*S));
	return isSat(cs);
}

CYBOZU_TEST_AUTO(circuit)
{
	const jpki::Param param = getParam();
	const BigUint n = getCaN();
	// the shape of the circuit without the witness
	R1CSShape<F> S0;
	{
		JpkiCertCircuit c(param);
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(c.synthesize(cs));
		CYBOZU_TEST_ASSERT(cs.getShape(S0));
		printf("JpkiCertCircuit maxBlocks=%zu : %u constraints, %u variables, nnz A %zu B %zu C %zu\n", param.maxBlocks, S0.numCons, S0.numVars, S0.A.nnz(), S0.B.nnz(), S0.C.nnz());
	}
	for (size_t i = 0; i < g_numCert; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		JpkiCertCircuit c(param);
		F blind;
		blind.setByCSPRNG();
		CYBOZU_TEST_ASSERT(c.set(tc.der, tc.size, n, blind));
		for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
			std::string v;
			CYBOZU_TEST_ASSERT(c.getAttr(v, j));
			CYBOZU_TEST_EQUAL(v, std::string(tc.attr[j]));
		}
		std::vector<F> X, X2;
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(synth(&X, &S, c));
		getExpectedX(X2, c, tc, blind);
		CYBOZU_TEST_ASSERT(X == X2);
		// the shape does not depend on the certificate
		CYBOZU_TEST_EQUAL(S.numCons, S0.numCons);
		CYBOZU_TEST_EQUAL(S.numVars, S0.numVars);
		CYBOZU_TEST_EQUAL(S.numIO, S0.numIO);
		CYBOZU_TEST_EQUAL(S.A.nnz(), S0.A.nnz());
		CYBOZU_TEST_EQUAL(S.B.nnz(), S0.B.nnz());
		CYBOZU_TEST_EQUAL(S.C.nnz(), S0.C.nnz());
		// the witness without the shape
		{
			ConstraintSystem<F> cs(false);
			CYBOZU_TEST_ASSERT(c.synthesize(cs));
			CYBOZU_TEST_ASSERT(cs.ok);
			CYBOZU_TEST_ASSERT(cs.getInputs() == X);
		}
		if (!g_full && i > 0) continue;
		// a wrong signature
		{
			JpkiCertCircuit bad = c;
			bad.s += 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// another modulus
		{
			JpkiCertCircuit bad = c;
			bad.n += 2;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// a modified tbs : a byte of each attribute and some other bytes
		for (size_t j = 0; j < jpki::NUM_ATTR + 4; j++) {
			JpkiCertCircuit bad = c;
			size_t pos = g_rg.get32() % bad.tbs.size();
			if (j < jpki::NUM_ATTR) {
				jpki::AttrPos ap;
				CYBOZU_TEST_ASSERT(jpki::findAttr(ap, c.tbs.data(), c.tbs.size(), jpki::getOidLast(j), param.tag[j], param.maxLen[j]));
				pos = ap.valOff;
			}
			bad.tbs[pos] ^= 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// a truncated / extended tbs
		{
			JpkiCertCircuit bad = c;
			bad.tbs.pop_back();
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.tbs.push_back(0);
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// wrong offsets
		for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
			JpkiCertCircuit bad = c;
			bad.off[j]++;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.off[j] = c.off[(j + 1) % jpki::NUM_ATTR];
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// another blind gives another commitment
		{
			JpkiCertCircuit c2 = c;
			c2.blind += 1;
			std::vector<F> X3;
			CYBOZU_TEST_ASSERT(synth(&X3, 0, c2));
			CYBOZU_TEST_ASSERT(X3.back() != X.back());
			X3.back() = X.back();
			CYBOZU_TEST_ASSERT(X3 == X);
		}
	}
	// a certificate which does not fit
	{
		jpki::Param small = param;
		small.maxBlocks = 14;
		JpkiCertCircuit c(small);
		CYBOZU_TEST_ASSERT(!c.set(g_jpkiTestCertTbl[0].der, g_jpkiTestCertTbl[0].size, n, F(1)));
		small = param;
		small.maxLen[jpki::ATTR_ADDRESS] = 100;
		JpkiCertCircuit c2(small);
		CYBOZU_TEST_ASSERT(c2.set(g_jpkiTestCertTbl[0].der, g_jpkiTestCertTbl[0].size, n, F(1)));
		CYBOZU_TEST_ASSERT(!c2.set(g_jpkiTestCertTbl[2].der, g_jpkiTestCertTbl[2].size, n, F(1)));
	}
}

const uint64_t g_now = jpki::makeTime(2026, 11, 23, 3, 0, 0);

bool setIssue(JpkiIssueCircuit& c, const JpkiTestCert& tc, const F& blind, uint64_t now)
{
	return c.set(tc.der, tc.size, getCaN(), blind, tc.msg, strlen(tc.msg), tc.sig, now);
}

void getExpectedIssueX(std::vector<F>& X, const JpkiIssueCircuit& c, const JpkiTestCert& tc, const F& blind, uint64_t now)
{
	F m[jpki::NUM_ATTR], com;
	for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
		CYBOZU_TEST_ASSERT(jpki::attrToScalar(m[j], tc.attr[j], strlen(tc.attr[j]), c.param.maxLen[j]));
	}
	jpki::commit(com, m, blind);
	F serial;
	CYBOZU_TEST_ASSERT(c.getSerial(serial));
	c.makeX(X, getCaN(), com, tc.msg, strlen(tc.msg), now, serial);
}

bool synthIssue(std::vector<F> *X, R1CSShape<F> *S, const JpkiIssueCircuit& c)
{
	ConstraintSystem<F> cs(true);
	if (!c.synthesize(cs)) return false;
	if (X) *X = cs.getInputs();
	if (S) CYBOZU_TEST_ASSERT(cs.getShape(*S));
	return isSat(cs);
}

CYBOZU_TEST_AUTO(makeTime)
{
	CYBOZU_TEST_EQUAL(jpki::makeTime(2031, 1, 1), 310101000000ull);
	CYBOZU_TEST_EQUAL(jpki::makeTime(2049, 12, 31, 23, 59, 59), 491231235959ull);
	CYBOZU_TEST_EQUAL(jpki::makeTime(2000, 1, 2, 3, 4, 5), 102030405ull);
}

// getNotAfter and assertValid on a window of Validity
bool runValidity(uint64_t *t, const std::vector<uint8_t>& v, size_t off, uint64_t now)
{
	ConstraintSystem<F> cs(true);
	std::vector<L> bits, bytes;
	Sha::allocBytes(cs, bits, v.data(), v.size());
	Gadget::bitsToBytes(bytes, bits);
	L notAfter;
	Gadget::getNotAfter(cs, notAfter, bytes, off);
	Gadget::assertValid(cs, notAfter, cs.allocInputLin(F(now)));
	if (t) *t = Gadget::toSize(notAfter.value);
	return isSat(cs);
}

CYBOZU_TEST_AUTO(validity)
{
	const size_t off = 5;
	std::vector<uint8_t> v(64);
	const char *s = "\x30\x1e\x17\x0d" "260101000000Z" "\x17\x0d" "310203040506Z";
	memcpy(&v[off], s, jpki::VALIDITY_SIZE);
	const uint64_t na = 310203040506ull;
	uint64_t t = 0;
	CYBOZU_TEST_ASSERT(runValidity(&t, v, off, g_now));
	CYBOZU_TEST_EQUAL(t, na);
	CYBOZU_TEST_ASSERT(runValidity(0, v, off, 0));
	CYBOZU_TEST_ASSERT(runValidity(0, v, off, na));
	CYBOZU_TEST_ASSERT(!runValidity(0, v, off, na + 1));
	CYBOZU_TEST_ASSERT(!runValidity(0, v, off, jpki::TIME_END));
	CYBOZU_TEST_ASSERT(!runValidity(0, v, off + 1, g_now));
	CYBOZU_TEST_ASSERT(!runValidity(0, v, off - 1, g_now));
	// each byte of the fixed part and non-digits
	const size_t fixedPos[] = { 0, 1, 2, 3, 16, 17, 18, 31 };
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(fixedPos); i++) {
		for (int b = 0; b < 8; b++) {
			std::vector<uint8_t> bad = v;
			bad[off + fixedPos[i]] ^= uint8_t(1 << b);
			CYBOZU_TEST_ASSERT(!runValidity(0, bad, off, 0));
		}
	}
	for (size_t i = 0; i < jpki::TIME_DIGITS; i++) {
		for (int c = 0; c < 256; c++) {
			std::vector<uint8_t> x = v;
			x[off + jpki::NOT_AFTER_POS + i] = uint8_t(c);
			const bool digit = '0' <= c && c <= '9';
			// the year must be less than 50
			const bool expected = digit && !(i == 0 && c >= '5');
			CYBOZU_TEST_EQUAL(runValidity(0, x, off, 0), expected);
		}
	}
	// the boundary of the year
	memcpy(&v[off + jpki::NOT_AFTER_POS], "491231235959", 12);
	CYBOZU_TEST_ASSERT(runValidity(&t, v, off, 491231235959ull));
	CYBOZU_TEST_EQUAL(t, jpki::TIME_END - 1 - 8768764040ull);
	memcpy(&v[off + jpki::NOT_AFTER_POS], "500101000000", 12);
	CYBOZU_TEST_ASSERT(!runValidity(0, v, off, 0));
}

// getSerial on the head of tbs
bool runSerial(F *serial, const std::vector<uint8_t>& v)
{
	ConstraintSystem<F> cs(true);
	std::vector<L> bits, bytes;
	Sha::allocBytes(cs, bits, v.data(), v.size());
	Gadget::bitsToBytes(bytes, bits);
	L x;
	Gadget::getSerial(cs, x, bytes);
	if (serial) *serial = x.value;
	return isSat(cs);
}

CYBOZU_TEST_AUTO(serial)
{
	const uint8_t head[] = { 0x30, 0x82, 0x04, 0x56, 0xa0, 0x03, 0x02, 0x01, 0x02, 0x02 };
	for (size_t len = 0; len <= jpki::SERIAL_MAX + 2; len++) {
		std::vector<uint8_t> v(64);
		memcpy(v.data(), head, sizeof(head));
		v[jpki::SERIAL_POS + 1] = uint8_t(len);
		F expected = 0;
		for (size_t i = 0; i < 30; i++) {
			const uint8_t b = uint8_t(0x81 + 7 * i);
			v[jpki::SERIAL_POS + 2 + i] = b;
			if (i < len) expected = expected * F(256) + F(b);
		}
		const bool ok = 1 <= len && len <= jpki::SERIAL_MAX;
		F x, y;
		CYBOZU_TEST_EQUAL(jpki::getSerial(x, v.data(), v.size()), ok);
		CYBOZU_TEST_EQUAL(runSerial(&y, v), ok);
		if (!ok) continue;
		CYBOZU_TEST_EQUAL(x, expected);
		CYBOZU_TEST_EQUAL(y, expected);
		// the buffer is short
		CYBOZU_TEST_ASSERT(!jpki::getSerial(x, v.data(), jpki::SERIAL_POS + 2 + len - 1));
		CYBOZU_TEST_ASSERT(jpki::getSerial(x, v.data(), jpki::SERIAL_POS + 2 + len));
		if (len != 3) continue;
		// each bit of the fixed part
		const size_t fixedPos[] = { 0, 1, 4, 5, 6, 7, 8, 9 };
		for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(fixedPos); i++) {
			for (int b = 0; b < 8; b++) {
				std::vector<uint8_t> bad = v;
				bad[fixedPos[i]] ^= uint8_t(1 << b);
				CYBOZU_TEST_ASSERT(!jpki::getSerial(x, bad.data(), bad.size()));
				CYBOZU_TEST_ASSERT(!runSerial(0, bad));
			}
		}
		// the length of tbs is free
		v[2] ^= 0xff;
		v[3] ^= 0xff;
		CYBOZU_TEST_ASSERT(runSerial(&y, v));
		CYBOZU_TEST_EQUAL(y, expected);
	}
	// the test certificates
	for (size_t i = 0; i < g_numCert; i++) {
		jpki::Cert cert;
		CYBOZU_TEST_ASSERT(cert.parse(g_jpkiTestCertTbl[i].der, g_jpkiTestCertTbl[i].size));
		F x;
		CYBOZU_TEST_ASSERT(jpki::getSerial(x, cert.tbs.data(), cert.tbs.size()));
		CYBOZU_TEST_EQUAL(x, F(uint64_t(0x1000 + i)));
	}
}

CYBOZU_TEST_AUTO(issue)
{
	const jpki::Param param = getParam();
	R1CSShape<F> S0;
	{
		JpkiIssueCircuit c(param);
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(c.synthesize(cs));
		CYBOZU_TEST_ASSERT(cs.getShape(S0));
		printf("JpkiIssueCircuit maxBlocks=%zu : %u constraints, %u variables, nnz A %zu B %zu C %zu\n", param.maxBlocks, S0.numCons, S0.numVars, S0.A.nnz(), S0.B.nnz(), S0.C.nnz());
	}
	for (size_t i = 0; i < g_numCert; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		JpkiIssueCircuit c(param);
		F blind;
		blind.setByCSPRNG();
		CYBOZU_TEST_ASSERT(setIssue(c, tc, blind, g_now));
		uint64_t notAfter = 0;
		CYBOZU_TEST_ASSERT(c.getNotAfter(notAfter));
		CYBOZU_TEST_EQUAL(notAfter, tc.notAfter);
		if (tc.notAfter >= jpki::TIME_END) {
			// expired in 19xx : rejected for any time
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, c));
			c.now = 0;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, c));
			c.now = tc.notAfter;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, c));
			continue;
		}
		std::vector<F> X, X2;
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(synthIssue(&X, &S, c));
		getExpectedIssueX(X2, c, tc, blind, g_now);
		CYBOZU_TEST_ASSERT(X == X2);
		CYBOZU_TEST_EQUAL(S.numCons, S0.numCons);
		CYBOZU_TEST_EQUAL(S.numVars, S0.numVars);
		CYBOZU_TEST_EQUAL(S.numIO, S0.numIO);
		CYBOZU_TEST_EQUAL(S.A.nnz(), S0.A.nnz());
		CYBOZU_TEST_EQUAL(S.B.nnz(), S0.B.nnz());
		CYBOZU_TEST_EQUAL(S.C.nnz(), S0.C.nnz());
		{
			ConstraintSystem<F> cs(false);
			CYBOZU_TEST_ASSERT(c.synthesize(cs));
			CYBOZU_TEST_ASSERT(cs.ok);
			CYBOZU_TEST_ASSERT(cs.getInputs() == X);
		}
		// the serial number
		{
			F serial;
			CYBOZU_TEST_ASSERT(c.getSerial(serial));
			CYBOZU_TEST_EQUAL(serial, F(uint64_t(0x1000 + i)));
			CYBOZU_TEST_EQUAL(X.back(), serial);
		}
		if (!g_full && i > 0) continue;
		// a modified serial number
		{
			JpkiIssueCircuit bad = c;
			bad.tbs[jpki::SERIAL_POS] ^= 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			bad = c;
			bad.tbs[jpki::SERIAL_POS + 2] ^= 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
		}
		// the time
		{
			JpkiIssueCircuit t = c;
			t.now = tc.notAfter;
			CYBOZU_TEST_ASSERT(synthIssue(0, 0, t));
			t.now = tc.notAfter + 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, t));
			t.now = jpki::makeTime(2049, 12, 31, 23, 59, 59) + 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, t));
		}
		// the signature of the card : a wrong one, that of another card, another message
		{
			JpkiIssueCircuit bad = c;
			bad.sig += 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			const JpkiTestCert& other = g_jpkiTestCertTbl[(i + 1) % g_numCert];
			bad = c;
			bad.sig = jpki::toBigUint(other.sig, jpki::RSA_BYTE);
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			CYBOZU_TEST_ASSERT(bad.set(tc.der, tc.size, getCaN(), blind, other.msg, strlen(other.msg), tc.sig, g_now));
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			CYBOZU_TEST_ASSERT(bad.set(tc.der, tc.size, getCaN(), blind, other.msg, strlen(other.msg), other.sig, g_now));
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
		}
		// the offsets
		{
			JpkiIssueCircuit bad = c;
			bad.spkiOff++;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			bad = c;
			bad.spkiOff = c.validityOff;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			bad = c;
			bad.validityOff--;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			bad = c;
			bad.validityOff = c.off[0];
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
		}
		// the errors of the certificate part
		{
			JpkiIssueCircuit bad = c;
			bad.s += 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			bad = c;
			bad.tbs[c.spkiOff + jpki::SPKI_PREFIX_SIZE + 100] ^= 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
			bad = c;
			bad.tbs[c.validityOff + jpki::NOT_AFTER_POS + 1] ^= 1;
			CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
		}
	}
	// w must be a multiple of 8
	{
		jpki::Param p2 = param;
		p2.w = 100;
		JpkiIssueCircuit c(p2);
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(!c.synthesize(cs));
	}
}

template<class S>
void testIssueSnark(const char *name, const KZGSRS *srs)
{
	const jpki::Param param = getParam();
	JpkiIssueCircuit vc(param);
	DirectPublicParams pp;
	cybozu::CpuClock sclk;
	sclk.begin();
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	sclk.end();
	for (size_t i = 0; i < g_numCert; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		JpkiIssueCircuit c(param);
		F blind;
		blind.setByCSPRNG();
		CYBOZU_TEST_ASSERT(setIssue(c, tc, blind, g_now));
		S snark;
		if (tc.notAfter >= jpki::TIME_END) {
			CYBOZU_TEST_ASSERT(!snark.prove(pp, pk, c));
			continue;
		}
		if (i >= numProofCert()) continue;
		std::vector<F> X, X2;
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
		clk.end();
		getExpectedIssueX(X2, c, tc, blind, g_now);
		CYBOZU_TEST_ASSERT(X == X2);
		cybozu::CpuClock vclk;
		vclk.begin();
		CYBOZU_TEST_ASSERT(snark.verify(vk, pp, X2));
		vclk.end();
		printf("%s cert %zu (tbs %zu bytes) numCons=%u setup %.1f msec, prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, i, c.tbs.size(), pp.numCons(), msec(sclk), msec(clk), msec(vclk), snark.getSerializedByteSize());
		// another serial number, another time, another message, another commitment
		for (size_t k = 1; k <= 5; k++) {
			X2 = X;
			X2[X.size() - k] += 1;
			CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, X2));
		}
		if (i > 0) continue;
		// expired
		c.now = tc.notAfter + 1;
		S bad;
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, c));
	}
}

CYBOZU_TEST_AUTO(issueSnark)
{
	testIssueSnark<DirectSNARK>("jpkiIssue(IPA)", 0);
	if (!g_full) return; // HyperKZG is tested by -full (the circuit is the same)
	JpkiIssueCircuit c(getParam());
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testIssueSnark<DirectSNARKKZG>("jpkiIssue(HyperKZG)", &srs);
}

jpki::Param getHiddenParam()
{
	jpki::Param param = getParam();
	param.hiddenAttr = true;
	param.birthAsInt = true;
	return param;
}

// birthToScalar on the bytes v[0..len) (the bound is 16 bytes)
bool runBirth(F *m, const char *v, size_t len)
{
	ConstraintSystem<F> cs(true);
	std::vector<uint8_t> buf(16);
	memcpy(buf.data(), v, len);
	std::vector<L> bits, bytes;
	Sha::allocBytes(cs, bits, buf.data(), buf.size());
	Gadget::bitsToBytes(bytes, bits);
	L x;
	Gadget::birthToScalar(cs, x, cs.allocLin(F(uint64_t(len))), bytes);
	if (m) *m = x.value;
	return isSat(cs);
}

CYBOZU_TEST_AUTO(birth)
{
	const struct {
		const char *s;
		uint64_t v; // 0 : invalid
	} tbl[] = {
		{ "19800229", 19800229 },
		{ "20001231", 20001231 },
		{ "00010101", 10101 },
		{ "99999999", 99999999 },
		{ "1980022", 0 },
		{ "198002290", 0 },
		{ "", 0 },
		{ "1980022a", 0 },
		{ "1980-2-9", 0 },
		{ "19800:29", 0 },
		{ "/9800229", 0 },
		{ "S5502290", 0 },
	};
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		const size_t len = strlen(tbl[i].s);
		F m, m2;
		const bool ok = jpki::birthToScalar(m, tbl[i].s, len);
		CYBOZU_TEST_EQUAL(ok, tbl[i].v != 0);
		CYBOZU_TEST_EQUAL(runBirth(&m2, tbl[i].s, len), ok);
		if (ok) {
			CYBOZU_TEST_EQUAL(m, F(tbl[i].v));
			CYBOZU_TEST_EQUAL(m2, m);
		}
	}
	// each byte of a digit
	for (int c = 0; c < 256; c++) {
		char s[9] = "19800229";
		s[3] = char(c);
		CYBOZU_TEST_EQUAL(runBirth(0, s, 8), '0' <= c && c <= '9');
	}
	// toScalar
	jpki::Param param = getParam();
	F m, m2;
	CYBOZU_TEST_ASSERT(jpki::toScalar(m, param, jpki::ATTR_BIRTH, "19800229", 8));
	CYBOZU_TEST_ASSERT(jpki::attrToScalar(m2, "19800229", 8, param.maxLen[jpki::ATTR_BIRTH]));
	CYBOZU_TEST_EQUAL(m, m2);
	param.birthAsInt = true;
	CYBOZU_TEST_ASSERT(jpki::toScalar(m, param, jpki::ATTR_BIRTH, "19800229", 8));
	CYBOZU_TEST_EQUAL(m, F(19800229));
	CYBOZU_TEST_ASSERT(!jpki::toScalar(m, param, jpki::ATTR_BIRTH, "1980", 4));
	CYBOZU_TEST_ASSERT(jpki::toScalar(m, param, jpki::ATTR_NAME, "1980", 4));
	CYBOZU_TEST_ASSERT(!jpki::toScalar(m, param, jpki::NUM_ATTR, "1980", 4));
	// birthAsInt with the public commitment
	{
		const JpkiTestCert& tc = g_jpkiTestCertTbl[0];
		JpkiCertCircuit c(param);
		CYBOZU_TEST_ASSERT(c.set(tc.der, tc.size, getCaN(), F(7)));
		std::vector<F> X, X2;
		CYBOZU_TEST_ASSERT(synth(&X, 0, c));
		F ms[jpki::NUM_ATTR], com;
		CYBOZU_TEST_ASSERT(c.getScalars(ms));
		CYBOZU_TEST_EQUAL(ms[jpki::ATTR_BIRTH], F(19800229));
		jpki::commit(com, ms, F(7));
		c.makeX(X2, getCaN(), com);
		CYBOZU_TEST_ASSERT(X == X2);
	}
}

// the circuit whose attributes are the hidden public inputs
CYBOZU_TEST_AUTO(hiddenAttr)
{
	const jpki::Param param = getHiddenParam();
	// JpkiCertCircuit does not have this mode
	{
		JpkiCertCircuit c(param);
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(!c.synthesize(cs));
	}
	R1CSShape<F> S0;
	{
		JpkiIssueCircuit c(param);
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(c.synthesize(cs));
		CYBOZU_TEST_ASSERT(cs.getShape(S0));
		printf("JpkiIssueCircuit(hiddenAttr) maxBlocks=%zu : %u constraints, %u variables, %u public inputs\n", param.maxBlocks, S0.numCons, S0.numVars, S0.numIO);
	}
	for (size_t i = 0; i < numProofCert(); i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		JpkiIssueCircuit c(param);
		CYBOZU_TEST_ASSERT(setIssue(c, tc, F(0), g_now));
		std::vector<F> X, X2;
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(synthIssue(&X, &S, c));
		CYBOZU_TEST_EQUAL(S.numCons, S0.numCons);
		CYBOZU_TEST_EQUAL(S.numVars, S0.numVars);
		CYBOZU_TEST_EQUAL(S.numIO, S0.numIO);
		// X = (the public part, m)
		c.makePublicX(X2, getCaN(), tc.msg, strlen(tc.msg), g_now, F(uint64_t(0x1000 + i)));
		CYBOZU_TEST_EQUAL(X2.size() + jpki::NUM_ATTR, X.size());
		F m[jpki::NUM_ATTR];
		CYBOZU_TEST_ASSERT(c.getScalars(m));
		for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
			F m2;
			CYBOZU_TEST_ASSERT(jpki::toScalar(m2, param, j, tc.attr[j], strlen(tc.attr[j])));
			CYBOZU_TEST_EQUAL(m[j], m2);
			X2.push_back(m[j]);
		}
		CYBOZU_TEST_ASSERT(X == X2);
		// the date of birth is an integer
		CYBOZU_TEST_EQUAL(m[jpki::ATTR_BIRTH], F(uint64_t(atol(tc.attr[jpki::ATTR_BIRTH]))));
		// the blind is not used
		c.blind = 5;
		std::vector<F> X3;
		CYBOZU_TEST_ASSERT(synthIssue(&X3, 0, c));
		CYBOZU_TEST_ASSERT(X3 == X);
		JpkiIssueCircuit bad = c;
		bad.off[1]++;
		CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
		bad = c;
		bad.sig += 1;
		CYBOZU_TEST_ASSERT(!synthIssue(0, 0, bad));
	}
}

/*
	the parameters of the predicates on the hidden messages
	g_pred[0] : the range of one hidden input (the expiration date)
	g_pred[1] : the ranges of two hidden inputs (the date of birth and the expiration date)
*/
struct Pred {
	CommitmentKey<mcl::G1> key;
	DirectPublicParams pp;
	HiddenInputSNARK::ProverKey pk;
	HiddenInputSNARK::VerifierKey vk;
	bool setup(size_t n)
	{
		key.setup("mnova.jpki.pred", n);
		RangeCircuit vc(jpki::BIRTH_BIT, n);
		if (!pp.setup(vc)) return false;
		return HiddenInputSNARK::setup(pk, vk, pp);
	}
} g_pred[2];

CYBOZU_TEST_AUTO(predSetup)
{
	CYBOZU_TEST_ASSERT(g_pred[0].setup(1));
	CYBOZU_TEST_ASSERT(g_pred[1].setup(2));
	printf("RangeCircuit n=1 : %u constraints, n=2 : %u constraints\n", g_pred[0].pp.numCons(), g_pred[1].pp.numCons());
	CYBOZU_TEST_EQUAL(jpki::birthLimit(20261123, 20), 20061123u);
}

// the messages of BBS : the attributes and the expiration date (YYYYMMDD) which the issuer sets
const size_t MSG_EXPIRY = jpki::NUM_ATTR;
const size_t NUM_MSG = jpki::NUM_ATTR + 1;

/*
	the issuer of the credential : it does not see the attributes
	the ledger : the serial number -> the expiration date of the credential (one valid credential for a certificate)
*/
template<class S>
struct Issuer {
	bbs::Params bp;
	CommitmentKey<mcl::G1> hk; // the key of the commitment of the holder
	bbs::SecretKey sec;
	bbs::PublicKey pub;
	DirectPublicParams pp;
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	jpki::Param param;
	std::map<std::string, uint64_t> ledger;
	bool setup(const jpki::Param& _param, const KZGSRS *srs)
	{
		param = _param;
		bp.setup(NUM_MSG);
		if (!bp.getSubKey(hk, jpki::NUM_ATTR)) return false;
		sec.init();
		sec.getPublicKey(pub, bp);
		JpkiIssueCircuit vc(param);
		if (!(srs ? pp.setupKZG(vc, *srs) : pp.setup(vc))) return false;
		return S::setup(pk, vk, pp);
	}
	/*
		issue the credential which expires on `expiry` for the commitment C of the attributes
		serial is given by the holder and is bound by the proof (the revocation is checked by it : not implemented).
	*/
	bool issue(bbs::Signature& sig, const S& proof, const mcl::G1& C, const F& serial, const char *msg, uint64_t now, uint64_t today, uint64_t expiry)
	{
		std::vector<F> X;
		JpkiIssueCircuit(param).makePublicX(X, getCaN(), msg, strlen(msg), now, serial);
		if (!proof.verify(vk, pp, hk, X, C)) return false;
		const std::string key = serial.getStr(16);
		std::map<std::string, uint64_t>::const_iterator i = ledger.find(key);
		if (i != ledger.end() && i->second >= today) return false;
		const F e = expiry;
		if (!sig.blindSign(bp, sec, C, &e, 1)) return false;
		ledger[key] = expiry;
		return true;
	}
};

/*
	the blind issuance of BBS :
	the holder proves the statement of JpkiIssueCircuit for the committed scalars C of the attributes,
	the issuer verifies it and signs (C, the expiration date), and the holder gets the signature of the scalars.
*/
template<class S>
void testBbs(const char *name, const KZGSRS *srs)
{
	const jpki::Param param = getHiddenParam();
	const uint64_t today = 20261123, expiry = 20261223;
	Issuer<S> issuer;
	CYBOZU_TEST_ASSERT(issuer.setup(param, srs));
	// the public parameters
	const bbs::Params& bp = issuer.bp;
	const bbs::PublicKey& pub = issuer.pub;
	const CommitmentKey<mcl::G1>& hk = issuer.hk;
	const DirectPublicParams& pp = issuer.pp;
	const typename S::ProverKey& pk = issuer.pk;
	for (size_t i = 0; i < numProofCert(); i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		// the holder
		JpkiIssueCircuit c(param);
		CYBOZU_TEST_ASSERT(setIssue(c, tc, F(0), g_now));
		F m[NUM_MSG], s, serial;
		CYBOZU_TEST_ASSERT(c.getScalars(m));
		CYBOZU_TEST_ASSERT(c.getSerial(serial));
		s.setByCSPRNG();
		S snark;
		mcl::G1 C, C2;
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.prove(pp, pk, hk, c, s, 0, &C));
		clk.end();
		CYBOZU_TEST_ASSERT(hk.commit(C2, m, jpki::NUM_ATTR, s));
		CYBOZU_TEST_EQUAL(C, C2);
		std::vector<uint8_t> buf(snark.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(snark.serialize(buf.data(), buf.size()), buf.size());
		// the issuer rejects : another commitment, another serial number, another time, another message
		S proof;
		CYBOZU_TEST_EQUAL(proof.deserialize(buf.data(), buf.size()), buf.size());
		bbs::Signature sig;
		{
			F m2[jpki::NUM_ATTR];
			for (size_t k = 0; k < jpki::NUM_ATTR; k++) m2[k] = m[k];
			m2[jpki::ATTR_BIRTH] = 20100101;
			CYBOZU_TEST_ASSERT(hk.commit(C2, m2, jpki::NUM_ATTR, s));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C2, serial, tc.msg, g_now, today, expiry));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial + 1, tc.msg, g_now, today, expiry));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial, tc.msg, g_now + 1, today, expiry));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial, "another message", g_now, today, expiry));
			CYBOZU_TEST_ASSERT(issuer.ledger.find(serial.getStr(16)) == issuer.ledger.end());
		}
		// the issuer
		cybozu::CpuClock vclk;
		vclk.begin();
		CYBOZU_TEST_ASSERT(issuer.issue(sig, proof, C, serial, tc.msg, g_now, today, expiry));
		vclk.end();
		// the holder
		m[MSG_EXPIRY] = expiry;
		CYBOZU_TEST_ASSERT(sig.verify(bp, pub, m, NUM_MSG, s));
		printf("%s cert %zu numCons=%u prove %.1f msec, issue %.1f msec, proof %zu bytes\n", name, i, pp.numCons(), msec(clk), msec(vclk), buf.size());
		// the double issuance is rejected while the credential is valid
		{
			bbs::Signature sig2;
			CYBOZU_TEST_ASSERT(!issuer.issue(sig2, proof, C, serial, tc.msg, g_now, today, expiry));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig2, proof, C, serial, tc.msg, g_now, expiry, expiry + 100));
			if (i + 1 == numProofCert()) {
				// after the expiration
				CYBOZU_TEST_ASSERT(issuer.issue(sig2, proof, C, serial, tc.msg, g_now, expiry + 1, expiry + 100));
				m[MSG_EXPIRY] = expiry + 100;
				CYBOZU_TEST_ASSERT(sig2.verify(bp, pub, m, NUM_MSG, s));
				CYBOZU_TEST_ASSERT(!sig.verify(bp, pub, m, NUM_MSG, s));
				m[MSG_EXPIRY] = expiry;
			}
		}
		/*
			the presentation : the name and the gender are disclosed (the verifier makes the scalars from the strings),
			the expiration date is hidden and "today <= the expiration date" is proved
		*/
		{
			const Pred& pred = g_pred[0];
			const char *nonce = "presentation nonce";
			const size_t disc[] = { jpki::ATTR_NAME, jpki::ATTR_GENDER };
			const size_t com[] = { MSG_EXPIRY };
			const F hi = jpki::DATE_MAX;
			// the holder
			F t;
			t.setByCSPRNG();
			bbs::Proof prf;
			HiddenInputSNARK valid;
			cybozu::CpuClock pclk;
			pclk.begin();
			CYBOZU_TEST_ASSERT(prf.proveWithCommitment(bp, pub, sig, m, NUM_MSG, s, disc, 2, nonce, strlen(nonce), pred.key, com, 1, t));
			CYBOZU_TEST_ASSERT(valid.prove(pred.pp, pred.pk, pred.key, RangeCircuit(jpki::BIRTH_BIT, F(today), hi, m[MSG_EXPIRY]), t));
			pclk.end();
			// the verifier
			F dm[2];
			CYBOZU_TEST_ASSERT(jpki::attrToScalar(dm[0], tc.attr[jpki::ATTR_NAME], strlen(tc.attr[jpki::ATTR_NAME]), param.maxLen[jpki::ATTR_NAME]));
			CYBOZU_TEST_ASSERT(jpki::attrToScalar(dm[1], tc.attr[jpki::ATTR_GENDER], strlen(tc.attr[jpki::ATTR_GENDER]), param.maxLen[jpki::ATTR_GENDER]));
			std::vector<F> Xr;
			RangeCircuit::makeX(Xr, F(today), hi);
			cybozu::CpuClock pvclk;
			pvclk.begin();
			CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(bp, pub, dm, disc, 2, nonce, strlen(nonce), pred.key, com, 1));
			CYBOZU_TEST_ASSERT(valid.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
			pvclk.end();
			if (i == 0 && srs == 0) printf("the name and the gender : prove %.1f msec, verify %.1f msec, the BBS proof %zu bytes + the range proof %zu bytes\n", msec(pclk), msec(pvclk), prf.getSerializedByteSize(), valid.getSerializedByteSize());
			// the last day and the next day
			RangeCircuit::makeX(Xr, F(expiry), hi);
			CYBOZU_TEST_ASSERT(!valid.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
			CYBOZU_TEST_ASSERT(valid.prove(pred.pp, pred.pk, pred.key, RangeCircuit(jpki::BIRTH_BIT, F(expiry), hi, m[MSG_EXPIRY]), t));
			CYBOZU_TEST_ASSERT(valid.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
			CYBOZU_TEST_ASSERT(!valid.prove(pred.pp, pred.pk, pred.key, RangeCircuit(jpki::BIRTH_BIT, F(expiry + 1), hi, m[MSG_EXPIRY]), t));
			// another name
			CYBOZU_TEST_ASSERT(jpki::attrToScalar(dm[0], "x", 1, param.maxLen[jpki::ATTR_NAME]));
			CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(bp, pub, dm, disc, 2, nonce, strlen(nonce), pred.key, com, 1));
			// only the date of birth is disclosed as an integer (without the check of the expiration)
			const size_t disc2[] = { jpki::ATTR_BIRTH };
			CYBOZU_TEST_ASSERT(prf.prove(bp, pub, sig, m, NUM_MSG, s, disc2, 1, nonce, strlen(nonce)));
			F birth = uint64_t(atol(tc.attr[jpki::ATTR_BIRTH]));
			CYBOZU_TEST_ASSERT(prf.verify(bp, pub, &birth, disc2, 1, nonce, strlen(nonce)));
			birth += 1;
			CYBOZU_TEST_ASSERT(!prf.verify(bp, pub, &birth, disc2, 1, nonce, strlen(nonce)));
		}
		/*
			the presentation of the age : nothing is disclosed and
			"at least `years` years old today" and "today <= the expiration date" are proved by a circuit
		*/
		{
			const Pred& pred = g_pred[1];
			const char *nonce = "age nonce";
			const size_t com[] = { jpki::ATTR_BIRTH, MSG_EXPIRY };
			const uint64_t birth = uint64_t(atol(tc.attr[jpki::ATTR_BIRTH]));
			const F x[] = { m[jpki::ATTR_BIRTH], m[MSG_EXPIRY] };
			for (uint64_t years = 20; years <= 80; years += 30) {
				const F lo[] = { F(0), F(today) };
				F hi[] = { F(jpki::birthLimit(today, years)), F(jpki::DATE_MAX) };
				const bool expected = birth <= today - years * 10000;
				// the holder
				F t;
				t.setByCSPRNG();
				bbs::Proof prf;
				cybozu::CpuClock pclk;
				pclk.begin();
				CYBOZU_TEST_ASSERT(prf.proveWithCommitment(bp, pub, sig, m, NUM_MSG, s, 0, 0, nonce, strlen(nonce), pred.key, com, 2, t));
				HiddenInputSNARK age;
				const bool ok = age.prove(pred.pp, pred.pk, pred.key, RangeCircuit(jpki::BIRTH_BIT, lo, hi, x, 2), t);
				pclk.end();
				CYBOZU_TEST_EQUAL(ok, expected);
				if (!ok) continue;
				// the verifier
				std::vector<F> Xr;
				RangeCircuit::makeX(Xr, lo, hi, 2);
				cybozu::CpuClock pvclk;
				pvclk.begin();
				CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(bp, pub, 0, 0, 0, nonce, strlen(nonce), pred.key, com, 2));
				CYBOZU_TEST_ASSERT(age.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
				pvclk.end();
				if (srs == 0) printf("age >= %d (birth %s) : prove %.1f msec, verify %.1f msec, the BBS proof %zu bytes + the range proof %zu bytes\n", int(years), tc.attr[jpki::ATTR_BIRTH], msec(pclk), msec(pvclk), prf.getSerializedByteSize(), age.getSerializedByteSize());
				// a larger age with the same proof
				hi[0] = jpki::birthLimit(today, years + 1);
				RangeCircuit::makeX(Xr, lo, hi, 2);
				CYBOZU_TEST_ASSERT(!age.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
				hi[0] = jpki::birthLimit(today, years);
				// the verifier of the next day of the expiration
				const F lo2[] = { F(0), F(expiry + 1) };
				RangeCircuit::makeX(Xr, lo2, hi, 2);
				CYBOZU_TEST_ASSERT(!age.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
				CYBOZU_TEST_ASSERT(!age.prove(pred.pp, pred.pk, pred.key, RangeCircuit(jpki::BIRTH_BIT, lo2, hi, x, 2), t));
				// the order of the committed messages is fixed
				const size_t com2[] = { jpki::ATTR_ADDRESS, MSG_EXPIRY };
				CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(bp, pub, 0, 0, 0, nonce, strlen(nonce), pred.key, com2, 2));
			}
		}
		// the signature is not that of other messages
		for (size_t j = 0; j < NUM_MSG; j++) {
			F m2[NUM_MSG];
			for (size_t k = 0; k < NUM_MSG; k++) m2[k] = m[k];
			m2[j] += 1;
			CYBOZU_TEST_ASSERT(!sig.verify(bp, pub, m2, NUM_MSG, s));
		}
		if (i > 0) continue;
		// the holder can not prove with a modified certificate or after the expiration
		{
			JpkiIssueCircuit bad = c;
			jpki::AttrPos ap;
			CYBOZU_TEST_ASSERT(jpki::findAttr(ap, c.tbs.data(), c.tbs.size(), jpki::getOidLast(jpki::ATTR_BIRTH), param.tag[jpki::ATTR_BIRTH], param.maxLen[jpki::ATTR_BIRTH]));
			bad.tbs[ap.valOff] ^= 1;
			S s2;
			CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk, bad, s));
			bad = c;
			bad.now = tc.notAfter + 1;
			CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk, bad, s));
		}
	}
}

CYBOZU_TEST_AUTO(bbs)
{
	testBbs<HiddenInputSNARK>("jpkiBbs(IPA)", 0);
	if (!g_full) return; // HyperKZG is tested by -full (the circuit is the same)
	JpkiIssueCircuit c(getHiddenParam());
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testBbs<HiddenInputSNARKKZG>("jpkiBbs(HyperKZG)", &srs);
}

template<class S>
void testSnark(const char *name, const KZGSRS *srs)
{
	const jpki::Param param = getParam();
	const BigUint n = getCaN();
	// the setup needs only the parameters
	JpkiCertCircuit vc(param);
	DirectPublicParams pp;
	cybozu::CpuClock sclk;
	sclk.begin();
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	sclk.end();
	for (size_t i = 0; i < 1; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		JpkiCertCircuit c(param);
		F blind;
		blind.setByCSPRNG();
		CYBOZU_TEST_ASSERT(c.set(tc.der, tc.size, n, blind));
		S snark;
		std::vector<F> X, X2;
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
		clk.end();
		// the verifier makes X by the modulus of the CA and the commitment
		getExpectedX(X2, c, tc, blind);
		CYBOZU_TEST_ASSERT(X == X2);
		cybozu::CpuClock vclk;
		vclk.begin();
		CYBOZU_TEST_ASSERT(snark.verify(vk, pp, X2));
		vclk.end();
		printf("%s cert %zu (tbs %zu bytes) numCons=%u setup %.1f msec, prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, i, c.tbs.size(), pp.numCons(), msec(sclk), msec(clk), msec(vclk), snark.getSerializedByteSize());
		// another commitment, another modulus
		X2.back() += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, X2));
		X2 = X;
		X2[0] += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, X2));
		if (i > 0) continue;
		// a modified certificate
		c.tbs[c.tbs.size() / 2] ^= 1;
		S bad;
		CYBOZU_TEST_ASSERT(!bad.prove(pp, pk, c));
	}
}

CYBOZU_TEST_AUTO(snark)
{
	testSnark<DirectSNARK>("jpki(IPA)", 0);
	if (!g_full) return; // HyperKZG is tested by -full (the circuit is the same)
	JpkiCertCircuit c(getParam());
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testSnark<DirectSNARKKZG>("jpki(HyperKZG)", &srs);
}

int main(int argc, char *argv[])
{
	cybozu::Option opt;
	opt.appendBoolOpt(&g_full, "full", ": all the negative tests and the proofs (IPA and HyperKZG) for all the certificates (slow)");
	opt.appendHelp("h", ": show this message");
	if (!opt.parse(argc, argv)) {
		opt.usage();
		return 1;
	}
	return cybozu::test::autoRun.run(argc, argv);
}
