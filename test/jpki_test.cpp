#include <mzkp/mzkp.hpp>
#include <mzkp/jpki.hpp>
#include <mzkp/hidden.hpp>
// the BBS signature is available only for BLS12-381
#if MZKP_CURVE == 3
#include <mzkp/bbs.hpp>
#endif
#define CYBOZU_TEST_DISABLE_AUTO_RUN
#include <cybozu/test.hpp>
#include <cybozu/option.hpp>
#include <map>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>
#include "jpki_test_cert.hpp"

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef Sha256Gadget<F> Sha;
typedef JpkiGadget<F> Gadget;
typedef BigNumGadget<F> Big;

cybozu::XorShift g_rg;
const size_t g_numCert = CYBOZU_NUM_OF_ARRAY(g_jpkiTestCertTbl);
/*
	-full : all the negative tests for all the certificates and the proofs of all the certificates (slow)
	default :
	- the negative tests of the circuits are run for the first certificate, and the others are tested only for the satisfiability
	- the wrong paddings of hashVar are sampled
	- the matrices are recorded only for JpkiIssueCircuit (with and without addrChunks), which contains the constraints of JpkiCertCircuit
	- the proofs are only by IPA : testBbs on BLS12-381, testIssueSnark on the other curves
	- no proof of the circuits without NDEBUG (make test DEBUG=1), because it takes minutes for -O0 with the sanitizer
	  (the proof systems are tested by direct_test and hidden_test for small circuits)
*/
bool g_full = false;
bool useProof()
{
#ifdef NDEBUG
	return true;
#else
	return g_full;
#endif
}
// the number of the certificates for the proofs
size_t numProofCert() { return g_full ? 3 : 1; }

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
}

/*
	recordShape of the ConstraintSystem of a test
	The matrices are recorded only if they are needed (or -full), because it is much slower than computing the values.
	A wrong witness is detected by cs.ok (the check of each constraint on the values) in both modes.
*/
bool needShape(bool need) { return g_full || need; }

bool isSat(const ConstraintSystem<F>& cs)
{
	if (!cs.ok) return false;
	if (!cs.recordShape) return true;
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
	return true if the constraints are satisfied (the matrices are also checked if record is true)
*/
bool runHashVar(uint8_t h[32], size_t *numCons, const std::vector<uint8_t>& padded, size_t len, bool record = false)
{
	ConstraintSystem<F> cs(needShape(record));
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
		CYBOZU_TEST_ASSERT(runHashVar(h, &numCons, padded, len, i == 0 || i + 1 == CYBOZU_NUM_OF_ARRAY(lenTbl)));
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
		// a wrong padding : each byte after the message (-full), otherwise the first two, the last two and every 37th byte
		for (size_t j = len; j < padded.size(); j++) {
			if (!g_full && j > len + 1 && j + 2 < padded.size() && (j - len) % 37 != 0) continue;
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
	ConstraintSystem<F> cs(needShape(numCons != 0));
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

// the size of a circuit (nnz is set only if the matrices are recorded)
struct CircuitSize {
	uint32_t numCons, numVars, numIO;
	bool recorded;
	size_t nnz[3];
	CircuitSize() : numCons(0), numVars(0), numIO(0), recorded(false), nnz() {}
	void set(const ConstraintSystem<F>& cs)
	{
		numCons = cs.numCons();
		numVars = cs.numVars();
		numIO = cs.numIO();
		recorded = cs.recordShape;
		if (!recorded) return;
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(cs.getShape(S));
		nnz[0] = S.A.nnz();
		nnz[1] = S.B.nnz();
		nnz[2] = S.C.nnz();
	}
	void put(const char *name) const
	{
		printf("%s : %u constraints, %u variables, %u public inputs", name, numCons, numVars, numIO);
		if (recorded) printf(", nnz A %zu B %zu C %zu", nnz[0], nnz[1], nnz[2]);
		printf("\n");
	}
};

void checkSameSize(const CircuitSize& a, const CircuitSize& b)
{
	CYBOZU_TEST_EQUAL(a.numCons, b.numCons);
	CYBOZU_TEST_EQUAL(a.numVars, b.numVars);
	CYBOZU_TEST_EQUAL(a.numIO, b.numIO);
	if (a.recorded && b.recorded) CYBOZU_TEST_EQUAL_ARRAY(a.nnz, b.nnz, 3);
}

// the size of the circuit without the witness
template<class Circuit>
void getSizeWithoutWitness(CircuitSize& size, const Circuit& c, bool record)
{
	ConstraintSystem<F> cs(needShape(record));
	cs.checkSat = false;
	CYBOZU_TEST_ASSERT(c.synthesize(cs));
	size.set(cs);
}

// return true if c is satisfied (the matrices are also checked if record is true)
template<class Circuit>
bool synth(std::vector<F> *X, CircuitSize *size, const Circuit& c, bool record = false)
{
	ConstraintSystem<F> cs(needShape(record));
	if (!c.synthesize(cs)) return false;
	if (X) *X = cs.getInputs();
	if (size) size->set(cs);
	return isSat(cs);
}

CYBOZU_TEST_AUTO(circuit)
{
	const jpki::Param param = getParam();
	const BigUint n = getCaN();
	CircuitSize size0;
	getSizeWithoutWitness(size0, JpkiCertCircuit(param), false);
	size0.put("JpkiCertCircuit");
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
		CircuitSize size;
		CYBOZU_TEST_ASSERT(synth(&X, &size, c, false));
		getExpectedX(X2, c, tc, blind);
		CYBOZU_TEST_ASSERT(X == X2);
		// the shape does not depend on the certificate
		checkSameSize(size, size0);
		// the witness without the shape
		if (size.recorded) {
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

/*
	the last second (UTC) of the date YYYYMMDD in the form of jpki::makeTime
	the public time of JpkiIssueCircuit for a credential which expires on the date:
	"the time <= notAfter" then means that the certificate is valid until the end of the date
*/
uint64_t dateToEndTime(uint64_t date)
{
	return jpki::makeTime(int(date / 10000), int(date / 100 % 100), int(date % 100), 23, 59, 59);
}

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

CYBOZU_TEST_AUTO(makeTime)
{
	CYBOZU_TEST_EQUAL(jpki::makeTime(2031, 1, 1), 310101000000ull);
	CYBOZU_TEST_EQUAL(jpki::makeTime(2049, 12, 31, 23, 59, 59), 491231235959ull);
	CYBOZU_TEST_EQUAL(jpki::makeTime(2000, 1, 2, 3, 4, 5), 102030405ull);
}

// getNotAfter and assertValid on a window of Validity
bool runValidity(uint64_t *t, const std::vector<uint8_t>& v, size_t off, uint64_t now)
{
	ConstraintSystem<F> cs(needShape(t != 0));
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
	ConstraintSystem<F> cs(needShape(serial != 0));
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
	CircuitSize size0;
	getSizeWithoutWitness(size0, JpkiIssueCircuit(param), true);
	size0.put("JpkiIssueCircuit");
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
			CYBOZU_TEST_ASSERT(!synth(0, 0, c));
			c.now = 0;
			CYBOZU_TEST_ASSERT(!synth(0, 0, c));
			c.now = tc.notAfter;
			CYBOZU_TEST_ASSERT(!synth(0, 0, c));
			continue;
		}
		std::vector<F> X, X2;
		CircuitSize size;
		CYBOZU_TEST_ASSERT(synth(&X, &size, c, i == 0));
		getExpectedIssueX(X2, c, tc, blind, g_now);
		CYBOZU_TEST_ASSERT(X == X2);
		checkSameSize(size, size0);
		if (size.recorded) {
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
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.tbs[jpki::SERIAL_POS + 2] ^= 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// the time
		{
			JpkiIssueCircuit t = c;
			t.now = tc.notAfter;
			CYBOZU_TEST_ASSERT(synth(0, 0, t));
			t.now = tc.notAfter + 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, t));
			t.now = jpki::makeTime(2049, 12, 31, 23, 59, 59) + 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, t));
		}
		// the signature of the card : a wrong one, that of another card, another message
		{
			JpkiIssueCircuit bad = c;
			bad.sig += 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			const JpkiTestCert& other = g_jpkiTestCertTbl[(i + 1) % g_numCert];
			bad = c;
			bad.sig = jpki::toBigUint(other.sig, jpki::RSA_BYTE);
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			CYBOZU_TEST_ASSERT(bad.set(tc.der, tc.size, getCaN(), blind, other.msg, strlen(other.msg), tc.sig, g_now));
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			CYBOZU_TEST_ASSERT(bad.set(tc.der, tc.size, getCaN(), blind, other.msg, strlen(other.msg), other.sig, g_now));
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// the offsets
		{
			JpkiIssueCircuit bad = c;
			bad.spkiOff++;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.spkiOff = c.validityOff;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.validityOff--;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.validityOff = c.off[0];
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		}
		// the errors of the certificate part
		{
			JpkiIssueCircuit bad = c;
			bad.s += 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.tbs[c.spkiOff + jpki::SPKI_PREFIX_SIZE + 100] ^= 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
			bad = c;
			bad.tbs[c.validityOff + jpki::NOT_AFTER_POS + 1] ^= 1;
			CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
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
#if MZKP_CURVE == 3
	if (!g_full) return; // the proof of JpkiIssueCircuit is tested by testBbs
#endif
	if (!useProof()) return;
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

// the prefecture (at most 4 characters) and the municipality (at most 10 characters) are in the chunks
const size_t ADDR_CHUNKS = 14;

// getHiddenParam + the address is split into the chunks and the rest
jpki::Param getChunkParam()
{
	jpki::Param param = getHiddenParam();
	param.addrChunks = ADDR_CHUNKS;
	return param;
}

// birthToScalar on the bytes v[0..len) (the bound is 16 bytes)
bool runBirth(F *m, const char *v, size_t len)
{
	ConstraintSystem<F> cs(needShape(m != 0));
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
void testHiddenAttr(const jpki::Param& param)
{
	// JpkiCertCircuit does not have this mode
	{
		JpkiCertCircuit c(param);
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(!c.synthesize(cs));
	}
	const bool record = param.addrChunks > 0;
	CircuitSize size0;
	getSizeWithoutWitness(size0, JpkiIssueCircuit(param), false);
	size0.put(record ? "JpkiIssueCircuit(hiddenAttr, addrChunks)" : "JpkiIssueCircuit(hiddenAttr)");
	// all the certificates if the address is split (the lengths of the addresses are 37, 126 and 198 bytes)
	const size_t numCert = param.addrChunks > 0 ? 3 : numProofCert();
	for (size_t i = 0; i < numCert; i++) {
		const JpkiTestCert& tc = g_jpkiTestCertTbl[i];
		JpkiIssueCircuit c(param);
		CYBOZU_TEST_ASSERT(setIssue(c, tc, F(0), g_now));
		std::vector<F> X, X2;
		CircuitSize size;
		CYBOZU_TEST_ASSERT(synth(&X, &size, c, record && i == 0));
		checkSameSize(size, size0);
		// X = (the public part, m)
		c.makePublicX(X2, getCaN(), tc.msg, strlen(tc.msg), g_now, F(uint64_t(0x1000 + i)));
		CYBOZU_TEST_EQUAL(X2.size() + param.numScalars(), X.size());
		std::vector<F> m(param.numScalars());
		CYBOZU_TEST_ASSERT(c.getScalars(m.data()));
		for (size_t j = 0; j < jpki::NUM_ATTR; j++) {
			F m2;
			CYBOZU_TEST_ASSERT(jpki::toScalar(m2, param, j, tc.attr[j], strlen(tc.attr[j])));
			CYBOZU_TEST_EQUAL(m[j], m2);
		}
		if (param.addrChunks > 0) {
			// the chunks and the rest by the definition
			const uint8_t *addr = reinterpret_cast<const uint8_t*>(tc.attr[jpki::ATTR_ADDRESS]);
			const size_t len = strlen(tc.attr[jpki::ATTR_ADDRESS]);
			const size_t skip = jpki::ADDR_CHUNK_BYTE * param.addrChunks;
			CYBOZU_TEST_EQUAL(param.addrSkip(), skip);
			for (size_t j = 0; j < param.addrChunks; j++) {
				uint64_t x = 0;
				for (size_t k = 0; k < 3; k++) {
					if (3 * j + k < len) x += uint64_t(addr[3 * j + k]) << (8 * k);
				}
				CYBOZU_TEST_EQUAL(m[jpki::NUM_ATTR + j], F(x));
				F m2;
				jpki::addrChunkToScalar(m2, addr, len, j);
				CYBOZU_TEST_EQUAL(m2, F(x));
				// the chunks of a prefix of the address are those of the address
				if (3 * (j + 1) <= len) {
					jpki::addrChunkToScalar(m2, addr, 3 * (j + 1), j);
					CYBOZU_TEST_EQUAL(m2, F(x));
				}
			}
			// the rest is the scalar of the string after the chunks
			const std::string rest = len > skip ? std::string(tc.attr[jpki::ATTR_ADDRESS] + skip) : std::string();
			F m2, m3;
			CYBOZU_TEST_ASSERT(jpki::attrToScalar(m2, rest.data(), rest.size(), param.maxLen[jpki::ATTR_ADDRESS] - skip));
			CYBOZU_TEST_EQUAL(m[jpki::ATTR_ADDRESS], m2);
			// it is not the scalar of the whole address
			CYBOZU_TEST_ASSERT(jpki::attrToScalar(m3, addr, len, param.maxLen[jpki::ATTR_ADDRESS]));
			CYBOZU_TEST_ASSERT(m2 != m3);
			// a modified byte of the address changes only its chunk or the rest
			jpki::AttrPos ap;
			CYBOZU_TEST_ASSERT(jpki::findAttr(ap, c.tbs.data(), c.tbs.size(), jpki::getOidLast(jpki::ATTR_ADDRESS), param.tag[jpki::ATTR_ADDRESS], param.maxLen[jpki::ATTR_ADDRESS]));
			CYBOZU_TEST_EQUAL(ap.len, len);
			// -full : each byte, otherwise the bytes around the boundaries of the last certificate (the longest address)
			for (size_t pos = 0; pos < len; pos++) {
				if (!g_full && i + 1 != numCert) break;
				if (!g_full && pos != 0 && pos != 4 && pos + 1 != skip && pos != skip && pos + 1 != len) continue;
				JpkiIssueCircuit c2 = c;
				c2.tbs[ap.valOff + pos] ^= 1;
				std::vector<F> X3;
				// the signature is wrong, but the hidden inputs are computed
				ConstraintSystem<F> cs(false);
				c2.synthesize(cs);
				X3 = cs.getInputs();
				CYBOZU_TEST_EQUAL(X3.size(), X.size());
				const size_t base = X.size() - param.numScalars();
				const size_t changed = pos < skip ? base + jpki::NUM_ATTR + pos / 3 : base + jpki::ATTR_ADDRESS;
				for (size_t k = base; k < X.size(); k++) {
					CYBOZU_TEST_EQUAL(X3[k] != X[k], k == changed);
				}
			}
		}
		for (size_t j = 0; j < m.size(); j++) X2.push_back(m[j]);
		CYBOZU_TEST_ASSERT(X == X2);
		// the date of birth is an integer
		CYBOZU_TEST_EQUAL(m[jpki::ATTR_BIRTH], F(uint64_t(atol(tc.attr[jpki::ATTR_BIRTH]))));
		// the blind is not used
		c.blind = 5;
		std::vector<F> X3;
		CYBOZU_TEST_ASSERT(synth(&X3, 0, c));
		CYBOZU_TEST_ASSERT(X3 == X);
		JpkiIssueCircuit bad = c;
		bad.off[1]++;
		CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
		bad = c;
		bad.sig += 1;
		CYBOZU_TEST_ASSERT(!synth(0, 0, bad));
	}
}

CYBOZU_TEST_AUTO(hiddenAttr)
{
	testHiddenAttr(getHiddenParam());
}

// the address is split into the chunks and the rest
CYBOZU_TEST_AUTO(addrChunks)
{
	const jpki::Param param = getChunkParam();
	CYBOZU_TEST_EQUAL(param.numScalars(), jpki::NUM_ATTR + ADDR_CHUNKS);
	CYBOZU_TEST_ASSERT(param.isValid());
	testHiddenAttr(param);
	const JpkiTestCert& tc = g_jpkiTestCertTbl[0];
	// the chunks need hiddenAttr
	{
		jpki::Param bad = param;
		bad.hiddenAttr = false;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		JpkiIssueCircuit c(bad);
		CYBOZU_TEST_ASSERT(!setIssue(c, tc, F(0), g_now));
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(!c.synthesize(cs));
	}
	// the sizes
	{
		CYBOZU_TEST_ASSERT(jpki::Param().isValid());
		jpki::Param bad;
		bad.maxBlocks = 0;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		bad = jpki::Param();
		bad.w = 0;
		CYBOZU_TEST_ASSERT(!bad.isValid());
		for (size_t i = 0; i < jpki::NUM_ATTR; i++) {
			bad = jpki::Param();
			bad.maxLen[i] = 255;
			CYBOZU_TEST_ASSERT(bad.isValid());
			bad.maxLen[i] = 256;
			CYBOZU_TEST_ASSERT(!bad.isValid());
		}
	}
	// the chunks are in the bound of the address
	{
		jpki::Param p2 = param;
		p2.maxLen[jpki::ATTR_ADDRESS] = 42;
		CYBOZU_TEST_ASSERT(p2.isValid());
		p2.maxLen[jpki::ATTR_ADDRESS] = 41;
		CYBOZU_TEST_ASSERT(!p2.isValid());
		JpkiIssueCircuit c(p2);
		CYBOZU_TEST_ASSERT(!setIssue(c, tc, F(0), g_now));
		ConstraintSystem<F> cs(true);
		cs.checkSat = false;
		CYBOZU_TEST_ASSERT(!c.synthesize(cs));
		F m;
		CYBOZU_TEST_ASSERT(!jpki::toScalar(m, p2, jpki::ATTR_ADDRESS, "abc", 3));
	}
	// the address is just the chunks (37 bytes in 13 chunks) : the rest is empty
	{
		jpki::Param p2 = param;
		p2.addrChunks = 13;
		p2.maxLen[jpki::ATTR_ADDRESS] = 39;
		JpkiIssueCircuit c(p2);
		CYBOZU_TEST_ASSERT(setIssue(c, tc, F(0), g_now));
		std::vector<F> X;
		CYBOZU_TEST_ASSERT(synth(&X, 0, c));
		std::vector<F> m(p2.numScalars());
		CYBOZU_TEST_ASSERT(c.getScalars(m.data()));
		for (size_t j = 0; j < m.size(); j++) CYBOZU_TEST_EQUAL(X[X.size() - m.size() + j], m[j]);
		F m2;
		CYBOZU_TEST_ASSERT(jpki::attrToScalar(m2, "", 0, 0));
		CYBOZU_TEST_EQUAL(m[jpki::ATTR_ADDRESS], m2);
		// the last chunk has one byte
		CYBOZU_TEST_EQUAL(m.back(), F(uint64_t(uint8_t(tc.attr[jpki::ATTR_ADDRESS][36]))));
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
		key.setup("mzkp.jpki.pred", n);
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

#if MZKP_CURVE == 3

// the messages of BBS : the scalars of the attributes and the expiration date (YYYYMMDD) which the issuer sets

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
		if (!bp.setup(param.numScalars() + 1)) return false;
		if (!bp.getSubKey(hk, param.numScalars())) return false;
		if (!sec.init() || !sec.getPublicKey(pub, bp)) return false;
		JpkiIssueCircuit vc(param);
		if (!(srs ? pp.setupKZG(vc, *srs) : pp.setup(vc))) return false;
		return S::setup(pk, vk, pp);
	}
	/*
		issue the credential which expires on `expiry` (YYYYMMDD) for the commitment C of the attributes
		The issuer decides expiry (today + 30 days) and tells it to the holder before the proof.
		The public time of the proof is the end of expiry instead of the current time,
		so the credential does not live longer than the certificate (the issuer does not see notAfter).
		serial is given by the holder and is bound by the proof (the revocation is checked by it: not implemented).
	*/
	bool issue(bbs::Signature& sig, const S& proof, const mcl::G1& C, const F& serial, const char *msg, uint64_t today, uint64_t expiry)
	{
		if (expiry < today) return false;
		std::vector<F> X;
		JpkiIssueCircuit(param).makePublicX(X, getCaN(), msg, strlen(msg), dateToEndTime(expiry), serial);
		if (!proof.verify(vk, pp, hk, X, C)) return false;
		const std::string key = serial.getStr(16);
		std::map<std::string, uint64_t>::const_iterator i = ledger.find(key);
		if (i != ledger.end() && i->second >= today) return false;
		const F e = expiry;
		if (!sig.blindSign(bp, sec, pub, C, &e, 1)) return false;
		ledger[key] = expiry;
		return true;
	}
};

/*
	the blind issuance of BBS :
	the issuer tells the expiration date of the credential (today + 30 days) to the holder,
	the holder proves the statement of JpkiIssueCircuit for the committed scalars C of the attributes
	with the end of the expiration date as the public time (the certificate is valid until then),
	the issuer verifies it and signs (C, the expiration date), and the holder gets the signature of the scalars.
*/
template<class S>
void testBbs(const char *name, const KZGSRS *srs, const jpki::Param& param)
{
	const size_t NUM_HIDDEN = param.numScalars();
	const size_t MSG_EXPIRY = NUM_HIDDEN;
	const size_t NUM_MSG = NUM_HIDDEN + 1;
	const uint64_t today = 20261123, expiry = 20261223; // expiry = today + 30 days
	const uint64_t expiry2 = 20270122; // expiry + 30 days (the second issuance)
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
		CYBOZU_TEST_ASSERT(setIssue(c, tc, F(0), dateToEndTime(expiry)));
		std::vector<F> mv(NUM_MSG);
		F *const m = mv.data();
		F s, serial;
		CYBOZU_TEST_ASSERT(c.getScalars(m));
		CYBOZU_TEST_ASSERT(c.getSerial(serial));
		s.setByCSPRNG();
		S snark;
		mcl::G1 C, C2;
		cybozu::CpuClock clk;
		clk.begin();
		CYBOZU_TEST_ASSERT(snark.prove(pp, pk, hk, c, s, 0, &C));
		clk.end();
		CYBOZU_TEST_ASSERT(hk.commit(C2, m, NUM_HIDDEN, s));
		CYBOZU_TEST_EQUAL(C, C2);
		std::vector<uint8_t> buf(snark.getSerializedByteSize());
		CYBOZU_TEST_EQUAL(snark.serialize(buf.data(), buf.size()), buf.size());
		// the issuer rejects: another commitment, another serial number, another expiration date (the proof is bound to it), another message
		S proof;
		CYBOZU_TEST_ASSERT(proof.deserialize(buf.data(), buf.size()));
		bbs::Signature sig;
		{
			std::vector<F> m2(m, m + NUM_HIDDEN);
			m2[jpki::ATTR_BIRTH] = 20100101;
			CYBOZU_TEST_ASSERT(hk.commit(C2, m2.data(), NUM_HIDDEN, s));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C2, serial, tc.msg, today, expiry));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial + 1, tc.msg, today, expiry));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial, tc.msg, today, expiry + 1));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial, tc.msg, today, expiry - 1));
			CYBOZU_TEST_ASSERT(!issuer.issue(sig, proof, C, serial, "another message", today, expiry));
			CYBOZU_TEST_ASSERT(issuer.ledger.find(serial.getStr(16)) == issuer.ledger.end());
		}
		// the issuer
		cybozu::CpuClock vclk;
		vclk.begin();
		CYBOZU_TEST_ASSERT(issuer.issue(sig, proof, C, serial, tc.msg, today, expiry));
		vclk.end();
		// the holder
		m[MSG_EXPIRY] = expiry;
		CYBOZU_TEST_ASSERT(sig.verify(bp, pub, m, NUM_MSG, s));
		printf("%s cert %zu numCons=%u prove %.1f msec, issue %.1f msec, proof %zu bytes\n", name, i, pp.numCons(), msec(clk), msec(vclk), buf.size());
		// the double issuance is rejected while the credential is valid
		{
			bbs::Signature sig2;
			CYBOZU_TEST_ASSERT(!issuer.issue(sig2, proof, C, serial, tc.msg, today, expiry));
			if (i + 1 == numProofCert()) {
				// the second issuance needs a new proof for the new expiration date
				JpkiIssueCircuit c2(param);
				CYBOZU_TEST_ASSERT(setIssue(c2, tc, F(0), dateToEndTime(expiry2)));
				S proof2;
				CYBOZU_TEST_ASSERT(proof2.prove(pp, pk, hk, c2, s, 0, &C2));
				CYBOZU_TEST_EQUAL(C, C2);
				// the credential is still valid on the last day
				CYBOZU_TEST_ASSERT(!issuer.issue(sig2, proof2, C, serial, tc.msg, expiry, expiry2));
				// after the expiration: the old proof is not accepted for the new expiration date
				CYBOZU_TEST_ASSERT(!issuer.issue(sig2, proof, C, serial, tc.msg, expiry + 1, expiry2));
				CYBOZU_TEST_ASSERT(issuer.issue(sig2, proof2, C, serial, tc.msg, expiry + 1, expiry2));
				m[MSG_EXPIRY] = expiry2;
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
			CYBOZU_TEST_ASSERT(RangeCircuit::makeX(Xr, jpki::BIRTH_BIT, F(today), hi));
			cybozu::CpuClock pvclk;
			pvclk.begin();
			CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(bp, pub, dm, disc, 2, nonce, strlen(nonce), pred.key, com, 1));
			CYBOZU_TEST_ASSERT(valid.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
			pvclk.end();
			if (i == 0 && srs == 0) printf("the name and the gender : prove %.1f msec, verify %.1f msec, the BBS proof %zu bytes + the range proof %zu bytes\n", msec(pclk), msec(pvclk), prf.getSerializedByteSize(), valid.getSerializedByteSize());
			// the last day and the next day
			CYBOZU_TEST_ASSERT(RangeCircuit::makeX(Xr, jpki::BIRTH_BIT, F(expiry), hi));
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
				CYBOZU_TEST_ASSERT(RangeCircuit::makeX(Xr, jpki::BIRTH_BIT, lo, hi, 2));
				cybozu::CpuClock pvclk;
				pvclk.begin();
				CYBOZU_TEST_ASSERT(prf.verifyWithCommitment(bp, pub, 0, 0, 0, nonce, strlen(nonce), pred.key, com, 2));
				CYBOZU_TEST_ASSERT(age.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
				pvclk.end();
				if (srs == 0) printf("age >= %d (birth %s) : prove %.1f msec, verify %.1f msec, the BBS proof %zu bytes + the range proof %zu bytes\n", int(years), tc.attr[jpki::ATTR_BIRTH], msec(pclk), msec(pvclk), prf.getSerializedByteSize(), age.getSerializedByteSize());
				// a larger age with the same proof
				hi[0] = jpki::birthLimit(today, years + 1);
				CYBOZU_TEST_ASSERT(RangeCircuit::makeX(Xr, jpki::BIRTH_BIT, lo, hi, 2));
				CYBOZU_TEST_ASSERT(!age.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
				hi[0] = jpki::birthLimit(today, years);
				// the verifier of the next day of the expiration
				const F lo2[] = { F(0), F(expiry + 1) };
				CYBOZU_TEST_ASSERT(RangeCircuit::makeX(Xr, jpki::BIRTH_BIT, lo2, hi, 2));
				CYBOZU_TEST_ASSERT(!age.verify(pred.vk, pred.pp, pred.key, Xr, prf.commX));
				CYBOZU_TEST_ASSERT(!age.prove(pred.pp, pred.pk, pred.key, RangeCircuit(jpki::BIRTH_BIT, lo2, hi, x, 2), t));
				// the order of the committed messages is fixed
				const size_t com2[] = { jpki::ATTR_ADDRESS, MSG_EXPIRY };
				CYBOZU_TEST_ASSERT(!prf.verifyWithCommitment(bp, pub, 0, 0, 0, nonce, strlen(nonce), pred.key, com2, 2));
			}
		}
		/*
			the presentation of a prefix of the address : the first k chunks are disclosed
			(the verifier makes the scalars from the string of 3 k bytes) and the others are hidden.
			k = 3 is the prefecture and k = 7 is the municipality of the first certificate.
		*/
		for (size_t k = 3; k <= 7 && k <= param.addrChunks; k += 4) {
			const char *nonce = "address nonce";
			const char *addr = tc.attr[jpki::ATTR_ADDRESS];
			const std::string prefix(addr, jpki::ADDR_CHUNK_BYTE * k);
			std::vector<size_t> disc(k);
			for (size_t j = 0; j < k; j++) disc[j] = jpki::NUM_ATTR + j;
			// the holder
			bbs::Proof prf;
			cybozu::CpuClock pclk;
			pclk.begin();
			CYBOZU_TEST_ASSERT(prf.prove(bp, pub, sig, m, NUM_MSG, s, disc.data(), k, nonce, strlen(nonce)));
			pclk.end();
			// the verifier
			std::vector<F> dm(k);
			for (size_t j = 0; j < k; j++) jpki::addrChunkToScalar(dm[j], prefix.data(), prefix.size(), j);
			cybozu::CpuClock pvclk;
			pvclk.begin();
			CYBOZU_TEST_ASSERT(prf.verify(bp, pub, dm.data(), disc.data(), k, nonce, strlen(nonce)));
			pvclk.end();
			if (srs == 0) printf("the first %zu characters of the address (%s) : prove %.1f msec, verify %.1f msec, the BBS proof %zu bytes\n", k, prefix.c_str(), msec(pclk), msec(pvclk), prf.getSerializedByteSize());
			// another prefix : each byte
			for (size_t j = 0; j < prefix.size(); j++) {
				std::string bad = prefix;
				bad[j] ^= 1;
				for (size_t t = 0; t < k; t++) jpki::addrChunkToScalar(dm[t], bad.data(), bad.size(), t);
				CYBOZU_TEST_ASSERT(!prf.verify(bp, pub, dm.data(), disc.data(), k, nonce, strlen(nonce)));
			}
			// a shorter prefix with the same proof, the chunks at other positions
			for (size_t j = 0; j < k; j++) jpki::addrChunkToScalar(dm[j], prefix.data(), prefix.size(), j);
			CYBOZU_TEST_ASSERT(!prf.verify(bp, pub, dm.data(), disc.data(), k - 1, nonce, strlen(nonce)));
			disc[k - 1]++;
			CYBOZU_TEST_ASSERT(!prf.verify(bp, pub, dm.data(), disc.data(), k, nonce, strlen(nonce)));
			// the next chunk is disclosed : the scalar of the previous chunk is accepted only if they are the same
			CYBOZU_TEST_ASSERT(prf.prove(bp, pub, sig, m, NUM_MSG, s, disc.data(), k, nonce, strlen(nonce)));
			CYBOZU_TEST_EQUAL(prf.verify(bp, pub, dm.data(), disc.data(), k, nonce, strlen(nonce)), m[disc[k - 1]] == dm[k - 1]);
		}
		// the signature is not that of other messages
		for (size_t j = 0; j < NUM_MSG; j++) {
			std::vector<F> m2(m, m + NUM_MSG);
			m2[j] += 1;
			CYBOZU_TEST_ASSERT(!sig.verify(bp, pub, m2.data(), NUM_MSG, s));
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
			// a credential can not expire after the certificate: notAfter of the cert 0 is 2031/1/1 00:00:00, so the last expiration date is 2030/12/31
			CYBOZU_TEST_EQUAL(tc.notAfter, jpki::makeTime(2031, 1, 1));
			bad.now = dateToEndTime(20310101);
			CYBOZU_TEST_ASSERT(!s2.prove(pp, pk, hk, bad, s));
			bad.now = dateToEndTime(20301231);
			CYBOZU_TEST_ASSERT(s2.prove(pp, pk, hk, bad, s));
		}
	}
}

CYBOZU_TEST_AUTO(bbs)
{
	if (!useProof()) return;
	// the address is split into the chunks. The single scalar of the address and HyperKZG are tested by -full.
	testBbs<HiddenInputSNARK>("jpkiBbs(IPA, addrChunks)", 0, getChunkParam());
	if (!g_full) return;
	testBbs<HiddenInputSNARK>("jpkiBbs(IPA)", 0, getHiddenParam());
	JpkiIssueCircuit c(getChunkParam());
	DirectPublicParams pp;
	CYBOZU_TEST_ASSERT(pp.setup(c));
	KZGSRS srs;
	srs.setupInsecure(pp.keySize(false));
	testBbs<HiddenInputSNARKKZG>("jpkiBbs(HyperKZG, addrChunks)", &srs, getChunkParam());
}

#endif // MZKP_CURVE == 3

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
	if (!g_full) return; // the proof of JpkiIssueCircuit, which contains this circuit, is tested by testIssueSnark or testBbs
	testSnark<DirectSNARK>("jpki(IPA)", 0);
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
