#pragma once
/**
	@file
	@brief the circuit of "I have a certificate signed by the CA whose four basic attributes are committed to c"
	for the certificate for digital signature of JPKI (the Individual Number Card)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The certificate is X.509 signed by RSA-2048 / SHA-256 (PKCS #1 v1.5).
	The four basic attributes (name, address, the date of birth, gender) are otherName of subjectAltName:
	  [0] { OID 1.2.392.200149.8.5.5.k, [0] { UTF8String value } }  (k = 1, 5, 4, 3)

	statement: X = (the limbs of the modulus N of the CA, c)
	witness:   TBSCertificate (the length is secret, at most maxBlocks SHA-256 blocks), the signature s, the offsets of the attributes, blind
	  1. s^65537 = EM(SHA-256(tbs)) mod N
	  2. v_i = the value of the i-th attribute in tbs
	  3. c = Poseidon(m_0, m_1, m_2, m_3, blind) for m_i = attrToScalar(v_i)
	     (if Param::birthAsInt, the date of birth must be 8 digits YYYYMMDD and its scalar is the decimal integer)

	The attribute is found by a secret offset at which the bytes
	  06 0a <OID> a0 <len> <tag> <len> value
	are checked (len is the short form or 81 xx). The whole TLV structure from the root is not walked,
	so the soundness assumes that this pattern does not appear at another place of a certificate signed by the CA
	(it is not valid UTF-8, so it does not appear in the strings).

	JpkiIssueCircuit adds the possession of the private key and the validity period:
	statement: X = (N, c, h (2 elements), now, serial)
	witness:   + the signature sig of the card, the offsets of the public key and the validity
	  4. n' = the modulus of subjectPublicKeyInfo in tbs (RSA-2048, e = 65537)
	  5. sig^65537 = EM(h) mod n' where h = SHA-256(msg) is computed out of the circuit (msg is public)
	  6. now <= notAfter < 2050 (UTCTime, YYMMDDHHMMSS as a decimal integer)
	  7. serial = serialNumber of tbs (public: the verifier checks the revocation and the double issuance by it)
	msg should contain the nonce of the verifier and c so that the signature is bound to the session.
	notAfter is kept secret (it may be related to the birthday). notBefore is not compared.

	If Param::addrChunks = k > 0 (with Param::hiddenAttr), the address is split into k + 1 scalars
	for the disclosure of a prefix of the address by the selective disclosure of BBS:
	  chunk_j = sum_{i < 3} 256^i v[3 j + i] (j < k, zeros after the length): appended after the four scalars
	  m_1 = attrToScalar(v[3 k..]): the rest of the address
	A full-width character is 3 bytes in UTF-8, so chunk_j is the j-th character if the address consists of them.
	The circuit does not parse UTF-8: the chunks are those of the bytes for any address.

	The OIDs, the tags and the formats of the values are not verified against a real card.
	The revocation is not treated here.
*/
#include <mzkp/sha256.hpp>
#include <mzkp/bignum.hpp>
#include <mzkp/gadget.hpp>

namespace mzkp {

namespace jpki {

const size_t NUM_ATTR = 4;
enum {
	ATTR_NAME = 0,
	ATTR_ADDRESS = 1,
	ATTR_BIRTH = 2,
	ATTR_GENDER = 3
};
const size_t RSA_BIT = 2048;
const size_t RSA_BYTE = RSA_BIT / 8;
const size_t OID_TLV_SIZE = 12; // 06 0a + 10 bytes
const size_t PATTERN_SIZE = OID_TLV_SIZE + 1; // + a0
const size_t PACK_BYTE = 31; // the bytes packed in an element of the field
const size_t ADDR_CHUNK_BYTE = 3; // the bytes of a chunk of the address (a full-width character of UTF-8)

// the last arc of the OID of the attribute
inline uint8_t getOidLast(size_t idx)
{
	static const uint8_t tbl[NUM_ATTR] = { 1, 5, 4, 3 };
	return tbl[idx];
}

// 06 0a (1.2.392.200149.8.5.5.last) a0
inline void getPattern(uint8_t pat[PATTERN_SIZE], uint8_t last)
{
	static const uint8_t oid[OID_TLV_SIZE] = { 0x06, 0x0a, 0x2a, 0x83, 0x08, 0x8c, 0x9b, 0x55, 0x08, 0x05, 0x05, 0x00 };
	memcpy(pat, oid, OID_TLV_SIZE);
	pat[OID_TLV_SIZE - 1] = last;
	pat[OID_TLV_SIZE] = 0xa0;
}

struct Param {
	size_t maxBlocks; // the bound of the SHA-256 blocks of tbs
	size_t w; // the bits of a limb of RSA
	size_t maxLen[NUM_ATTR]; // the bounds of the bytes of the values (at most 255)
	uint8_t tag[NUM_ATTR]; // the tags of the values
	/*
		false: the commitment c = Poseidon(m, blind) is a public input
		true (JpkiIssueCircuit only): the scalars m[0..NUM_ATTR) are the last public inputs, which are hidden by HiddenInputSNARK
	*/
	bool hiddenAttr;
	/*
		false: the scalar of the date of birth is attrToScalar of the string as the other attributes
		true: the string must be 8 digits YYYYMMDD and the scalar is the decimal integer (for the predicates on the age)
	*/
	bool birthAsInt;
	/*
		0: the scalar of the address is attrToScalar of the whole string
		k > 0 (JpkiIssueCircuit with hiddenAttr only): the first ADDR_CHUNK_BYTE k bytes of the address are k scalars of
		ADDR_CHUNK_BYTE bytes, which are the hidden inputs after m[0..NUM_ATTR), and m[ATTR_ADDRESS] is attrToScalar of the rest
	*/
	size_t addrChunks;
	Param()
		: maxBlocks(32)
		, w(32)
		, hiddenAttr(false)
		, birthAsInt(false)
		, addrChunks(0)
	{
		maxLen[ATTR_NAME] = 124;
		maxLen[ATTR_ADDRESS] = 248;
		maxLen[ATTR_BIRTH] = 16;
		maxLen[ATTR_GENDER] = 4;
		for (size_t i = 0; i < NUM_ATTR; i++) tag[i] = 0x0c; // UTF8String
	}
	size_t maxTbsSize() const { return maxBlocks * 64 - 9; }
	// the number of the scalars of the attributes
	size_t numScalars() const { return NUM_ATTR + addrChunks; }
	// the bytes of the address which are split into the chunks
	size_t addrSkip() const { return ADDR_CHUNK_BYTE * addrChunks; }
	bool isValid() const
	{
		if (maxBlocks == 0 || w == 0) return false;
		for (size_t i = 0; i < NUM_ATTR; i++) {
			if (maxLen[i] > 255) return false;
		}
		return (addrChunks == 0 || hiddenAttr) && addrSkip() <= maxLen[ATTR_ADDRESS];
	}
};

/*
	read the tag and the length of DER at p[0..n)
	hdr: the size of the header, len: the size of the content
*/
inline bool readTL(uint8_t& tag, size_t& hdr, size_t& len, const uint8_t *p, size_t n)
{
	if (n < 2) return false;
	tag = p[0];
	if (p[1] < 0x80) {
		hdr = 2;
		len = p[1];
	} else {
		const size_t k = p[1] & 0x7f;
		if (k == 0 || k > 3 || n < 2 + k) return false;
		len = 0;
		for (size_t i = 0; i < k; i++) len = (len << 8) | p[2 + i];
		hdr = 2 + k;
	}
	return len <= n - hdr;
}

struct AttrPos {
	size_t off; // the offset of the OID in tbs
	size_t valOff; // the offset of the value in tbs
	size_t len; // the size of the value
};

/*
	find the attribute in tbs
	return false if the pattern is not found, is found twice or the value is longer than maxLen
*/
inline bool findAttr(AttrPos& pos, const uint8_t *tbs, size_t n, uint8_t last, uint8_t tag, size_t maxLen)
{
	uint8_t pat[PATTERN_SIZE];
	getPattern(pat, last);
	size_t found = 0;
	for (size_t i = 0; i + PATTERN_SIZE <= n; i++) {
		if (memcmp(tbs + i, pat, PATTERN_SIZE) != 0) continue;
		if (found++) return false;
		pos.off = i;
	}
	if (found != 1) return false;
	// [0] { tag value }
	uint8_t t;
	size_t hdr, len;
	size_t p = pos.off + OID_TLV_SIZE;
	if (!readTL(t, hdr, len, tbs + p, n - p) || hdr > 3) return false;
	p += hdr;
	size_t hdr2, len2;
	if (!readTL(t, hdr2, len2, tbs + p, len) || t != tag || hdr2 > 3 || hdr2 + len2 != len) return false;
	if (len2 > maxLen) return false;
	pos.valOff = p + hdr2;
	pos.len = len2;
	return true;
}

/*
	the parts of a certificate: Certificate ::= SEQUENCE { tbsCertificate, signatureAlgorithm, signatureValue }
	tbs is the whole TLV of tbsCertificate (the signed bytes)
*/
struct Cert {
	std::vector<uint8_t> tbs;
	std::vector<uint8_t> sig; // RSA_BYTE bytes (big endian)
	bool parse(const uint8_t *der, size_t n)
	{
		uint8_t tag;
		size_t hdr, len;
		if (!readTL(tag, hdr, len, der, n) || tag != 0x30) return false;
		const uint8_t *p = der + hdr;
		size_t rest = len;
		if (!readTL(tag, hdr, len, p, rest) || tag != 0x30) return false;
		tbs.assign(p, p + hdr + len);
		p += hdr + len;
		rest -= hdr + len;
		// sha256WithRSAEncryption
		static const uint8_t alg[] = { 0x30, 0x0d, 0x06, 0x09, 0x2a, 0x86, 0x48, 0x86, 0xf7, 0x0d, 0x01, 0x01, 0x0b, 0x05, 0x00 };
		if (rest < sizeof(alg) || memcmp(p, alg, sizeof(alg)) != 0) return false;
		p += sizeof(alg);
		rest -= sizeof(alg);
		// BIT STRING with no unused bits
		if (!readTL(tag, hdr, len, p, rest) || tag != 0x03 || len != RSA_BYTE + 1 || p[hdr] != 0) return false;
		sig.assign(p + hdr + 1, p + hdr + len);
		return true;
	}
};

/*
	subjectPublicKeyInfo of RSA-2048 with e = 65537:
	  30 82 01 22 (30 0d 06 09 rsaEncryption 05 00) 03 82 01 0f 00 30 82 01 0a 02 82 01 01 00 | modulus (256 bytes) | 02 03 01 00 01
*/
const size_t SPKI_PREFIX_SIZE = 33;
const size_t SPKI_SUFFIX_SIZE = 5;
const size_t SPKI_SIZE = SPKI_PREFIX_SIZE + RSA_BYTE + SPKI_SUFFIX_SIZE;
inline const uint8_t *getSpkiPrefix()
{
	static const uint8_t tbl[SPKI_PREFIX_SIZE] = {
		0x30, 0x82, 0x01, 0x22, 0x30, 0x0d, 0x06, 0x09, 0x2a, 0x86, 0x48, 0x86, 0xf7, 0x0d, 0x01, 0x01, 0x01, 0x05, 0x00,
		0x03, 0x82, 0x01, 0x0f, 0x00, 0x30, 0x82, 0x01, 0x0a, 0x02, 0x82, 0x01, 0x01, 0x00,
	};
	return tbl;
}
inline const uint8_t *getSpkiSuffix()
{
	static const uint8_t tbl[SPKI_SUFFIX_SIZE] = { 0x02, 0x03, 0x01, 0x00, 0x01 };
	return tbl;
}
/*
	Validity of two UTCTime:
	  30 1e 17 0d | notBefore (YYMMDDHHMMSS Z) | 17 0d | notAfter (YYMMDDHHMMSS Z)
*/
const size_t VALIDITY_SIZE = 32;
const size_t TIME_DIGITS = 12;
const size_t NOT_AFTER_POS = 19; // the position of the digits of notAfter
const size_t TIME_BIT = 40; // 10^12 < 2^40
const uint64_t TIME_END = 500000000000ull; // the year 50 of UTCTime is 1950

inline bool isValidity(const uint8_t *p)
{
	if (p[0] != 0x30 || p[1] != 0x1e || p[2] != 0x17 || p[3] != 0x0d) return false;
	if (p[16] != 'Z' || p[17] != 0x17 || p[18] != 0x0d || p[31] != 'Z') return false;
	for (size_t i = 0; i < TIME_DIGITS; i++) {
		if (p[NOT_AFTER_POS + i] < '0' || p[NOT_AFTER_POS + i] > '9') return false;
	}
	return true;
}

// off = the offset of subjectPublicKeyInfo in tbs (false if it is not found or is found twice)
inline bool findSpki(size_t& off, const uint8_t *tbs, size_t n)
{
	size_t found = 0;
	for (size_t i = 0; i + SPKI_SIZE <= n; i++) {
		if (memcmp(tbs + i, getSpkiPrefix(), SPKI_PREFIX_SIZE) != 0) continue;
		if (memcmp(tbs + i + SPKI_PREFIX_SIZE + RSA_BYTE, getSpkiSuffix(), SPKI_SUFFIX_SIZE) != 0) continue;
		if (found++) return false;
		off = i;
	}
	return found == 1;
}

// off = the offset of Validity in tbs, notAfter = YYMMDDHHMMSS (false if it is not found or is found twice)
inline bool findValidity(size_t& off, uint64_t& notAfter, const uint8_t *tbs, size_t n)
{
	size_t found = 0;
	for (size_t i = 0; i + VALIDITY_SIZE <= n; i++) {
		if (!isValidity(tbs + i)) continue;
		if (found++) return false;
		off = i;
	}
	if (found != 1) return false;
	notAfter = 0;
	for (size_t i = 0; i < TIME_DIGITS; i++) notAfter = notAfter * 10 + (tbs[off + NOT_AFTER_POS + i] - '0');
	return true;
}

/*
	the head of tbsCertificate of v3 whose length is 256 or more:
	  30 82 xx xx | a0 03 02 01 02 (version) | 02 len | serialNumber (len bytes, 1 <= len <= SERIAL_MAX)
*/
const size_t SERIAL_POS = 9; // the position of the tag of serialNumber
const size_t SERIAL_MAX = 20;

/*
	serial = the content of serialNumber of tbs as an unsigned big endian integer (less than 2^160)
	false if the head of tbs is not the form above
*/
template<class F>
bool getSerial(F& serial, const uint8_t *tbs, size_t n)
{
	static const uint8_t ver[] = { 0xa0, 0x03, 0x02, 0x01, 0x02, 0x02 };
	if (n < SERIAL_POS + 2 || tbs[0] != 0x30 || tbs[1] != 0x82 || memcmp(tbs + 4, ver, sizeof(ver)) != 0) return false;
	const size_t len = tbs[SERIAL_POS + 1];
	if (len == 0 || len > SERIAL_MAX || n < SERIAL_POS + 2 + len) return false;
	serial = 0;
	for (size_t i = 0; i < len; i++) {
		serial *= F(256);
		serial += F(tbs[SERIAL_POS + 2 + i]);
	}
	return true;
}

// YYMMDDHHMMSS (UTC) of the time for 2000 <= year < 2050
inline uint64_t makeTime(int year, int month, int day, int hour = 0, int min = 0, int sec = 0)
{
	return ((((uint64_t(year - 2000) * 100 + month) * 100 + day) * 100 + hour) * 100 + min) * 100 + sec;
}

// the big endian bytes p[0..n) as an integer
inline BigUint toBigUint(const uint8_t *p, size_t n)
{
	std::vector<uint8_t> le(n);
	for (size_t i = 0; i < n; i++) le[i] = p[n - 1 - i];
	BigUint x;
	x.setBytes(le.data(), n);
	return x;
}

// the number of the elements which pack maxLen bytes
inline size_t getNumPack(size_t maxLen) { return (maxLen + PACK_BYTE - 1) / PACK_BYTE; }

/*
	the scalar of the value v[0..len) of an attribute whose bound is maxLen
	m = Poseidon(len, e_0, e_1, ...), e_k = sum_{i < 31} 256^i v[31 k + i] (zeros after len)
	m depends on maxLen only through the number of e_k.
*/
template<class F>
bool attrToScalar(F& m, const void *v, size_t len, size_t maxLen)
{
	if (len > maxLen) return false;
	const uint8_t *p = static_cast<const uint8_t*>(v);
	const size_t np = getNumPack(maxLen);
	std::vector<F> in(1 + np);
	in[0] = uint64_t(len);
	for (size_t k = 0; k < np; k++) {
		uint8_t buf[PACK_BYTE];
		memset(buf, 0, sizeof(buf));
		for (size_t i = 0; i < PACK_BYTE && PACK_BYTE * k + i < len; i++) buf[i] = p[PACK_BYTE * k + i];
		in[1 + k].setLittleEndianMod(buf, sizeof(buf));
	}
	PoseidonOf<F>::type::hash(m, in.data(), in.size());
	return true;
}

const size_t BIRTH_DIGITS = 8;

// m = the decimal integer of v[0..len) (false if it is not 8 digits)
template<class F>
bool birthToScalar(F& m, const void *v, size_t len)
{
	if (len != BIRTH_DIGITS) return false;
	const uint8_t *p = static_cast<const uint8_t*>(v);
	uint64_t x = 0;
	for (size_t i = 0; i < len; i++) {
		if (p[i] < '0' || p[i] > '9') return false;
		x = x * 10 + (p[i] - '0');
	}
	m = x;
	return true;
}

const size_t BIRTH_BIT = 27; // 10^8 < 2^27
const uint64_t DATE_MAX = 99999999; // the maximum of a date YYYYMMDD

/*
	the latest date of birth (YYYYMMDD) of a person who is at least `years` years old on the day today (YYYYMMDD)
	"the age >= years" is "the date of birth <= birthLimit(today, years)" (the same month and day are compared as integers)
*/
inline uint64_t birthLimit(uint64_t today, uint64_t years)
{
	return today - years * 10000;
}

// m = sum_{i < ADDR_CHUNK_BYTE} 256^i v[ADDR_CHUNK_BYTE j + i]: the j-th chunk of the address v[0..len) (zeros after len)
template<class F>
void addrChunkToScalar(F& m, const void *v, size_t len, size_t j)
{
	const uint8_t *p = static_cast<const uint8_t*>(v);
	uint64_t x = 0;
	for (size_t i = 0; i < ADDR_CHUNK_BYTE; i++) {
		const size_t pos = ADDR_CHUNK_BYTE * j + i;
		if (pos < len) x |= uint64_t(p[pos]) << (8 * i);
	}
	m = x;
}

/*
	the scalar of the value v[0..len) of the idx-th attribute for param
	If param.addrChunks > 0, the scalar of the address is that of the rest v[param.addrSkip()..len) (see addrChunkToScalar for the chunks).
*/
template<class F>
bool toScalar(F& m, const Param& param, size_t idx, const void *v, size_t len)
{
	if (idx >= NUM_ATTR || len > param.maxLen[idx]) return false;
	if (idx == ATTR_BIRTH && param.birthAsInt) return birthToScalar(m, v, len);
	if (idx == ATTR_ADDRESS && param.addrChunks > 0) {
		const size_t skip = param.addrSkip();
		if (skip > param.maxLen[idx]) return false;
		const uint8_t *p = static_cast<const uint8_t*>(v);
		if (len <= skip) return attrToScalar(m, p, 0, param.maxLen[idx] - skip);
		return attrToScalar(m, p + skip, len - skip, param.maxLen[idx] - skip);
	}
	return attrToScalar(m, v, len, param.maxLen[idx]);
}

// c = Poseidon(m[0], m[1], m[2], m[3], blind)
template<class F>
void commit(F& c, const F m[NUM_ATTR], const F& blind)
{
	F in[NUM_ATTR + 1];
	for (size_t i = 0; i < NUM_ATTR; i++) in[i] = m[i];
	in[NUM_ATTR] = blind;
	PoseidonOf<F>::type::hash(c, in, NUM_ATTR + 1);
}

} // jpki

template<class F>
struct JpkiGadget {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	typedef Sha256Gadget<F> Sha;
	typedef BigNumGadget<F> Big;
	typedef typename Big::Int Int;

	// the value of a small element
	static size_t toSize(const F& x)
	{
		uint8_t buf[FIELD_BYTE];
		memset(buf, 0, sizeof(buf));
		x.getLittleEndian(buf, sizeof(buf));
		size_t v = 0;
		for (size_t i = 0; i < sizeof(size_t); i++) v |= size_t(buf[i]) << (8 * i);
		return v;
	}
	// bytes[i] = sum_j 2^j bits[8 i + j]
	static void bitsToBytes(std::vector<L>& bytes, const std::vector<L>& bits)
	{
		assert(bits.size() % 8 == 0);
		bytes.assign(bits.size() / 8, L());
		for (size_t i = 0; i < bytes.size(); i++) {
			F pw = 1;
			for (size_t j = 0; j < 8; j++) {
				bytes[i].addMul(bits[8 * i + j], pw);
				pw += pw;
			}
		}
	}
	/*
		out[i] = in[i + off] for i < outLen (zero out of the range), off = sum_j 2^j offBits[j] (boolean)
		The barrel shifter from the top bit: the layer of 2^j keeps outLen + 2^j - 1 elements,
		so it costs about in.size() + outLen (the number of the bits) constraints.
	*/
	static void shift(CS& cs, std::vector<L>& out, const std::vector<L>& in, const std::vector<L>& offBits, size_t outLen)
	{
		std::vector<L> cur = in;
		for (size_t j = offBits.size(); j > 0; ) {
			j--;
			const size_t s = size_t(1) << j;
			size_t n = outLen + s - 1;
			if (n > cur.size()) n = cur.size();
			std::vector<L> next(n);
			for (size_t i = 0; i < n; i++) {
				if (i + s < cur.size()) {
					cs.select(next[i], offBits[j], cur[i + s], cur[i]);
				} else {
					cs.select(next[i], offBits[j], CS::zero(), cur[i]);
				}
			}
			cur.swap(next);
		}
		cur.resize(outLen);
		out.swap(cur);
	}
	// w = tbs[off..off + len) for the secret off (the bits of off are allocated)
	static void getWindow(CS& cs, std::vector<L>& w, const std::vector<L>& tbs, size_t off, size_t len)
	{
		size_t offBits = 0;
		while ((size_t(1) << offBits) < tbs.size()) offBits++;
		std::vector<L> ob(offBits);
		for (size_t i = 0; i < offBits; i++) ob[i] = cs.allocBit((off >> i) & 1);
		shift(cs, w, tbs, ob, len);
	}
	// assert sum_i 256^i w[pos[i]] = sum_i 256^i val[i] for the bytes w (n <= 31)
	static void assertBytesAt(CS& cs, const std::vector<L>& w, const size_t *pos, const uint8_t *val, size_t n)
	{
		assert(n <= jpki::PACK_BYTE);
		L x;
		F expected = 0, pw = 1;
		for (size_t i = 0; i < n; i++) {
			x.addMul(w[pos[i]], pw);
			expected += pw * F(val[i]);
			pw *= F(256);
		}
		cs.assertEqual(x, L(expected));
	}
	// assert w[from..from + n) = val[0..n) for the bytes w
	static void assertBytes(CS& cs, const std::vector<L>& w, size_t from, const uint8_t *val, size_t n)
	{
		for (size_t i = 0; i < n; i += jpki::PACK_BYTE) {
			size_t pos[jpki::PACK_BYTE];
			const size_t m = n - i < jpki::PACK_BYTE ? n - i : jpki::PACK_BYTE;
			for (size_t j = 0; j < m; j++) pos[j] = from + i + j;
			assertBytesAt(cs, w, pos, val + i, m);
		}
	}
	/*
		the value of the attribute at the offset off of tbs (the bytes)
		val[0..maxLen): the bytes of the value (zeros after len)
		The window w = tbs[off..] is checked to be
		  pat (06 0a OID a0) | len1 | tag | len2 | value
		where len1 and len2 are the short form (< 0x80) or the long form of one byte (81 xx).
		len1 is not compared with len2 (the certificate is well-formed because it is signed).
		eqOut (optional): the one-hot of len (maxLen + 1 bits)
	*/
	static void getAttr(CS& cs, L& len, std::vector<L>& val, const std::vector<L>& tbs, size_t off, uint8_t last, uint8_t tag, size_t maxLen, std::vector<L> *eqOut = 0)
	{
		assert(maxLen <= 255);
		const size_t P = jpki::PATTERN_SIZE;
		std::vector<L> w;
		getWindow(cs, w, tbs, off, P + 5 + maxLen);
		// the pattern (13 bytes are packed in an element)
		{
			uint8_t pat[jpki::PATTERN_SIZE];
			jpki::getPattern(pat, last);
			assertBytes(cs, w, 0, pat, P);
		}
		// a = (len1 is the long form): the top bit of w[P], which is 0x81 if a = 1
		std::vector<L> hb;
		cs.toBits(hb, w[P], 8);
		const L a = hb[7];
		cs.enforce(a, w[P] - L(F(0x81)), CS::zero());
		// y = (w[P + 1..]) or (w[P + 2..]) = tag | len2 | value
		std::vector<L> y(3 + maxLen);
		for (size_t i = 0; i < y.size(); i++) cs.select(y[i], a, w[P + 2 + i], w[P + 1 + i]);
		cs.assertEqual(y[0], L(F(tag)));
		cs.toBits(hb, y[1], 8);
		const L b = hb[7];
		cs.enforce(b, y[1] - L(F(0x81)), CS::zero());
		// z = (y[1..]) or (y[2..]) = the length | value
		std::vector<L> z(1 + maxLen);
		for (size_t i = 0; i < z.size(); i++) cs.select(z[i], b, y[2 + i], y[1 + i]);
		len = z[0];
		// the one-hot of len (len <= maxLen) and the mask
		const size_t vLen = toSize(len.value);
		L sum, idx, ge; // ge = (i >= len) = sum_{j <= i} eq_j
		val.resize(maxLen);
		if (eqOut) eqOut->clear();
		for (size_t i = 0; i <= maxLen; i++) {
			const L eq = cs.allocBit(i == vLen);
			if (eqOut) eqOut->push_back(eq);
			sum += eq;
			idx.addMul(eq, F(uint64_t(i)));
			ge += eq;
			if (i < maxLen) cs.mul(val[i], CS::one() - ge, z[1 + i]);
		}
		cs.assertEqual(sum, CS::one());
		cs.assertEqual(idx, len);
	}
	// d = the byte - '0' which is asserted to be in [0, 9]: 4 bits and not (b3 and (b2 or b1))
	static L toDigit(CS& cs, const L& byte)
	{
		const L d = byte - L(F('0'));
		std::vector<L> b;
		cs.toBits(b, d, 4);
		cs.enforce(b[3], b[2] + b[1], CS::zero());
		return d;
	}
	// m = the decimal integer of the value, which is asserted to be 8 digits (see jpki::birthToScalar)
	static void birthToScalar(CS& cs, L& m, const L& len, const std::vector<L>& val)
	{
		assert(val.size() >= jpki::BIRTH_DIGITS);
		cs.assertEqual(len, L(F(uint64_t(jpki::BIRTH_DIGITS))));
		m.clear();
		for (size_t i = 0; i < jpki::BIRTH_DIGITS; i++) {
			m *= F(10);
			m += toDigit(cs, val[i]);
		}
	}
	// m = attrToScalar(the value) (see jpki::attrToScalar)
	static void attrToScalar(CS& cs, L& m, const L& len, const std::vector<L>& val)
	{
		const size_t np = jpki::getNumPack(val.size());
		std::vector<L> in(1 + np);
		in[0] = len;
		for (size_t k = 0; k < np; k++) {
			F pw = 1;
			for (size_t i = 0; i < jpki::PACK_BYTE && jpki::PACK_BYTE * k + i < val.size(); i++) {
				in[1 + k].addMul(val[jpki::PACK_BYTE * k + i], pw);
				pw *= F(256);
			}
		}
		PoseidonGadget<F>::hash(cs, m, in);
	}
	/*
		the scalars of the address which is split (see jpki::addrChunkToScalar and jpki::toScalar)
		chunk[j] = the j-th chunk (j < n), rest = attrToScalar(val[skip..]) for skip = ADDR_CHUNK_BYTE n
		val: the bytes of the address (zeros after the length), eq: the one-hot of the length (see getAttr)
		The chunks and the length of the rest max(len - skip, 0) are linear, so the cost is that of attrToScalar.
	*/
	static void addrToScalars(CS& cs, L& rest, L *chunk, size_t n, const std::vector<L>& eq, const std::vector<L>& val)
	{
		const size_t skip = jpki::ADDR_CHUNK_BYTE * n;
		assert(skip <= val.size() && eq.size() == val.size() + 1);
		for (size_t j = 0; j < n; j++) {
			chunk[j].clear();
			F pw = 1;
			for (size_t i = 0; i < jpki::ADDR_CHUNK_BYTE; i++) {
				chunk[j].addMul(val[jpki::ADDR_CHUNK_BYTE * j + i], pw);
				pw *= F(256);
			}
		}
		L restLen;
		for (size_t t = skip + 1; t < eq.size(); t++) restLen.addMul(eq[t], F(uint64_t(t - skip)));
		const std::vector<L> restVal(val.begin() + skip, val.end());
		attrToScalar(cs, rest, restLen, restVal);
	}
	/*
		N = the modulus of subjectPublicKeyInfo at the offset off of tbs (the bytes)
		The window is checked to be the fixed form of RSA-2048 with e = 65537 (see jpki::getSpkiPrefix).
		The limbs of N are linear combinations of the bytes. w must be a multiple of 8.
	*/
	static bool getPublicKey(CS& cs, Int& N, const std::vector<L>& tbs, size_t off, size_t w)
	{
		if (w == 0 || w % 8 != 0) return false;
		std::vector<L> win;
		getWindow(cs, win, tbs, off, jpki::SPKI_SIZE);
		assertBytes(cs, win, 0, jpki::getSpkiPrefix(), jpki::SPKI_PREFIX_SIZE);
		assertBytes(cs, win, jpki::SPKI_PREFIX_SIZE + jpki::RSA_BYTE, jpki::getSpkiSuffix(), jpki::SPKI_SUFFIX_SIZE);
		const size_t n = jpki::RSA_BYTE, wb = w / 8;
		const size_t nl = (n + wb - 1) / wb;
		N.v.assign(nl, L());
		for (size_t i = 0; i < nl; i++) {
			F pw = 1;
			// k: the position from the bottom
			for (size_t k = i * wb; k < (i + 1) * wb && k < n; k++) {
				N.v[i].addMul(win[jpki::SPKI_PREFIX_SIZE + n - 1 - k], pw);
				pw *= F(256);
			}
		}
		N.w = w;
		N.c = false;
		N.bits.clear();
		N.limbMax = Big::pow2(w < 8 * n ? w : 8 * n) - 1;
		N.maxVal = Big::pow2(8 * n) - 1;
		return true;
	}
	/*
		t = notAfter (YYMMDDHHMMSS as a decimal integer) of Validity at the offset off of tbs (the bytes)
		The window is checked to be two UTCTime (see jpki::isValidity) and the 12 bytes of notAfter are checked to be digits.
	*/
	static void getNotAfter(CS& cs, L& t, const std::vector<L>& tbs, size_t off)
	{
		std::vector<L> win;
		getWindow(cs, win, tbs, off, jpki::VALIDITY_SIZE);
		static const size_t pos[] = { 0, 1, 2, 3, 16, 17, 18, 31 };
		static const uint8_t val[] = { 0x30, 0x1e, 0x17, 0x0d, 'Z', 0x17, 0x0d, 'Z' };
		assertBytesAt(cs, win, pos, val, sizeof(val));
		t.clear();
		for (size_t i = 0; i < jpki::TIME_DIGITS; i++) {
			t *= F(10);
			t += toDigit(cs, win[jpki::NOT_AFTER_POS + i]);
		}
	}
	// assert now <= notAfter < jpki::TIME_END for notAfter made by getNotAfter
	static void assertValid(CS& cs, const L& notAfter, const L& now)
	{
		std::vector<L> b;
		cs.toBits(b, notAfter - now, jpki::TIME_BIT);
		cs.toBits(b, L(F(jpki::TIME_END - 1)) - notAfter, jpki::TIME_BIT);
	}
	/*
		serial = serialNumber at the head of tbs (the bytes) (see jpki::getSerial)
		The position is fixed, so no offset is necessary. The length is selected by its one-hot.
	*/
	static void getSerial(CS& cs, L& serial, const std::vector<L>& tbs)
	{
		assert(tbs.size() >= jpki::SERIAL_POS + 2 + jpki::SERIAL_MAX);
		static const size_t pos[] = { 0, 1, 4, 5, 6, 7, 8, 9 };
		static const uint8_t val[] = { 0x30, 0x82, 0xa0, 0x03, 0x02, 0x01, 0x02, 0x02 };
		assertBytesAt(cs, tbs, pos, val, sizeof(val));
		const L& len = tbs[jpki::SERIAL_POS + 1];
		const size_t vLen = toSize(len.value);
		L sum, idx, prefix;
		serial.clear();
		for (size_t k = 1; k <= jpki::SERIAL_MAX; k++) {
			prefix *= F(256);
			prefix += tbs[jpki::SERIAL_POS + 1 + k];
			const L eq = cs.allocBit(k == vLen);
			sum += eq;
			idx.addMul(eq, F(uint64_t(k)));
			L t;
			cs.mul(t, eq, prefix);
			serial += t;
		}
		cs.assertEqual(sum, CS::one());
		cs.assertEqual(idx, len);
	}
	/*
		the bits of the digest of the two elements h[0], h[1] (see Sha256Gadget::pack)
		digest[8 i + j] = the j-th bit of the i-th byte
	*/
	static void unpackDigest(CS& cs, std::vector<L>& digest, const L h[2])
	{
		digest.resize(8 * Sha::DIGEST_BYTE);
		for (size_t k = 0; k < 2; k++) {
			std::vector<L> bits;
			cs.toBits(bits, h[k], 128);
			for (size_t t = 0; t < 128; t++) digest[8 * (16 * k + 15 - t / 8) + t % 8] = bits[t];
		}
	}
	// assert s^65537 = EM(digest) mod N
	static bool verifyRsaDigest(CS& cs, const std::vector<L>& digest, const Int& N, const Int& S)
	{
		Int EM;
		makeEM(cs, EM, digest, N.w);
		return Big::assertPowMod(cs, S, 65537, N, EM);
	}
	/*
		EM = 00 01 ff ... ff 00 DigestInfo(SHA-256) digest as an integer (PKCS #1 v1.5)
		digest[8 i + j] = the j-th bit of the i-th byte
	*/
	static void makeEM(CS& cs, Int& EM, const std::vector<L>& digest, size_t w)
	{
		static const uint8_t prefix[19] = { 0x30, 0x31, 0x30, 0x0d, 0x06, 0x09, 0x60, 0x86, 0x48, 0x01, 0x65, 0x03, 0x04, 0x02, 0x01, 0x05, 0x00, 0x04, 0x20 };
		const size_t n = jpki::RSA_BYTE;
		std::vector<L> bits(8 * n);
		// k: the position from the top
		for (size_t k = 0; k < n; k++) {
			const size_t pos = 8 * (n - 1 - k);
			if (k >= n - 32) {
				for (size_t j = 0; j < 8; j++) bits[pos + j] = digest[8 * (k - (n - 32)) + j];
				continue;
			}
			uint8_t c = 0xff;
			if (k == 0) {
				c = 0;
			} else if (k == 1) {
				c = 1;
			} else if (k == n - 32 - sizeof(prefix) - 1) {
				c = 0;
			} else if (k >= n - 32 - sizeof(prefix)) {
				c = prefix[k - (n - 32 - sizeof(prefix))];
			}
			for (size_t j = 0; j < 8; j++) bits[pos + j] = L(F((c >> j) & 1));
		}
		Big::fromBits(cs, EM, bits.data(), bits.size(), w);
	}
	/*
		assert s^65537 = EM(SHA-256(the first len bytes of the message)) mod N
		padded: the bits of the padded message (see Sha256Gadget::hashVar)
		return the length as a linear combination by lenOut
	*/
	static bool verifyRsaSha256(CS& cs, L& lenOut, const std::vector<L>& padded, size_t len, const Int& N, const Int& S)
	{
		std::vector<L> digest;
		Sha::hashVar(cs, digest, lenOut, padded, len);
		return verifyRsaDigest(cs, digest, N, S);
	}
};

/*
	the circuit for DirectSNARK
	X = (the limbs of N (RSA_BIT / w elements), c)
	The shape depends only on param.
*/
template<class F>
struct JpkiCertCircuitT : Circuit<F> {
	typedef JpkiGadget<F> Gadget;
	typedef BigNumGadget<F> Big;
	typedef typename Big::Int Int;
	jpki::Param param;
	BigUint n; // the modulus of the CA (public)
	// the witness
	std::vector<uint8_t> tbs;
	BigUint s;
	size_t off[jpki::NUM_ATTR];
	F blind;

	JpkiCertCircuitT() { clearWitness(); }
	explicit JpkiCertCircuitT(const jpki::Param& _param) : param(_param) { clearWitness(); }
	void clearWitness()
	{
		tbs.clear();
		s = BigUint();
		for (size_t i = 0; i < jpki::NUM_ATTR; i++) off[i] = 0;
		blind.clear();
	}
	size_t numLimbs() const { return (jpki::RSA_BIT + param.w - 1) / param.w; }
	/*
		set the witness by the certificate (DER) and the modulus of the CA
		The signature is not verified here (prove fails if it is wrong).
		blind must be secret, uniformly random and new for each c which must not be linked (the same blind gives the same c)
		return false if the certificate does not fit the parameters or the attributes are not found
	*/
	bool set(const uint8_t *der, size_t size, const BigUint& caN, const F& _blind)
	{
		jpki::Cert cert;
		if (!param.isValid()) return false;
		if (!cert.parse(der, size)) return false;
		if (cert.tbs.size() > param.maxTbsSize()) return false;
		for (size_t i = 0; i < jpki::NUM_ATTR; i++) {
			jpki::AttrPos pos;
			if (!jpki::findAttr(pos, cert.tbs.data(), cert.tbs.size(), jpki::getOidLast(i), param.tag[i], param.maxLen[i])) return false;
			off[i] = pos.off;
			F m;
			if (!jpki::toScalar(m, param, i, cert.tbs.data() + pos.valOff, pos.len)) return false;
		}
		tbs.swap(cert.tbs);
		s = jpki::toBigUint(cert.sig.data(), cert.sig.size());
		n = caN;
		blind = _blind;
		return true;
	}
	// the value of the i-th attribute
	bool getAttr(std::string& v, size_t i) const
	{
		jpki::AttrPos pos;
		if (!jpki::findAttr(pos, tbs.data(), tbs.size(), jpki::getOidLast(i), param.tag[i], param.maxLen[i])) return false;
		v.assign(reinterpret_cast<const char*>(tbs.data()) + pos.valOff, pos.len);
		return true;
	}
	// the scalars of the attributes: m[0..param.numScalars()) (the chunks of the address are after the four scalars)
	bool getScalars(F *m) const
	{
		for (size_t i = 0; i < jpki::NUM_ATTR; i++) {
			std::string v;
			if (!getAttr(v, i)) return false;
			if (!jpki::toScalar(m[i], param, i, v.data(), v.size())) return false;
			if (i != jpki::ATTR_ADDRESS) continue;
			for (size_t j = 0; j < param.addrChunks; j++) jpki::addrChunkToScalar(m[jpki::NUM_ATTR + j], v.data(), v.size(), j);
		}
		return true;
	}
	// the public input for the modulus caN and the commitment c
	void makeX(std::vector<F>& X, const BigUint& caN, const F& c) const
	{
		Int N;
		Big::setConst(N, caN, param.w, numLimbs());
		X.clear();
		for (size_t i = 0; i < numLimbs(); i++) X.push_back(N.v[i].value);
		X.push_back(c);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		if (param.hiddenAttr || param.addrChunks > 0) return false;
		std::vector<Lin<F> > bytes, m;
		const bool ok = synthesizeCert(cs, bytes, m);
		allocCommitment(cs, m.data());
		return ok;
	}
	// the public input c = Poseidon(m, blind)
	void allocCommitment(ConstraintSystem<F>& cs, const Lin<F> m[jpki::NUM_ATTR]) const
	{
		typedef Lin<F> L;
		L in[jpki::NUM_ATTR + 1];
		for (size_t i = 0; i < jpki::NUM_ATTR; i++) in[i] = m[i];
		in[jpki::NUM_ATTR] = cs.allocLin(blind);
		L c;
		PoseidonGadget<F>::hash(cs, c, in, jpki::NUM_ATTR + 1);
		const L x = cs.allocInputLin(c.value);
		cs.assertEqual(c, x);
	}
	/*
		the public inputs N, the signature of the CA and the attributes
		bytes: the bytes of the padded tbs, m: the scalars of the attributes (param.numScalars() elements)
	*/
	bool synthesizeCert(ConstraintSystem<F>& cs, std::vector<Lin<F> >& bytes, std::vector<Lin<F> >& m) const
	{
		typedef Lin<F> L;
		typedef Sha256Gadget<F> Sha;
		if (param.addrSkip() > param.maxLen[jpki::ATTR_ADDRESS]) return false;
		m.assign(param.numScalars(), L());
		const size_t w = param.w;
		const size_t nl = numLimbs();
		// the modulus
		Int N, S;
		{
			Int t;
			Big::setConst(t, n.lowBits(jpki::RSA_BIT), w, nl);
			std::vector<L> x(nl);
			for (size_t i = 0; i < nl; i++) x[i] = cs.allocInputLin(t.v[i].value);
			Big::fromLimbs(cs, N, x.data(), nl, jpki::RSA_BIT, w);
		}
		Big::alloc(cs, S, s, jpki::RSA_BIT, w);
		// tbs and the signature
		std::vector<uint8_t> padded;
		const bool fit = Sha::makePadded(padded, tbs.data(), tbs.size(), param.maxBlocks);
		std::vector<L> bits;
		Sha::allocBytes(cs, bits, padded.data(), padded.size());
		L tbsLen;
		if (!Gadget::verifyRsaSha256(cs, tbsLen, bits, tbs.size(), N, S)) return false;
		// the attributes
		Gadget::bitsToBytes(bytes, bits);
		for (size_t i = 0; i < jpki::NUM_ATTR; i++) {
			L len;
			std::vector<L> val, eq;
			const bool split = i == jpki::ATTR_ADDRESS && param.addrChunks > 0;
			Gadget::getAttr(cs, len, val, bytes, off[i], jpki::getOidLast(i), param.tag[i], param.maxLen[i], split ? &eq : 0);
			if (i == jpki::ATTR_BIRTH && param.birthAsInt) {
				if (param.maxLen[i] < jpki::BIRTH_DIGITS) return false;
				Gadget::birthToScalar(cs, m[i], len, val);
			} else if (split) {
				Gadget::addrToScalars(cs, m[i], &m[jpki::NUM_ATTR], param.addrChunks, eq, val);
			} else {
				Gadget::attrToScalar(cs, m[i], len, val);
			}
		}
		return fit;
	}
};

typedef JpkiCertCircuitT<mcl::Fr> JpkiCertCircuit;

/*
	JpkiCertCircuit + the possession of the private key + the validity period
	X = (the limbs of N, c, h[0], h[1], now, serial)
	h = Sha256Gadget::digestToX(SHA-256(msg)), now = jpki::makeTime(...) (UTC), serial = jpki::getSerial(tbs)
	The serial number is public: the verifier (the issuer of a credential) checks the revocation and the double issuance by it.

	If param.hiddenAttr, X = (the limbs of N, h[0], h[1], now, serial, m[0], ..., m[param.numScalars() - 1]) without c and blind.
	The scalars m are hidden by HiddenInputSNARK with the generators of BBS (param.numScalars() hidden inputs),
	then the commitment of m which the verifier gets is that of the blind issuance of BBS.
*/
template<class F>
struct JpkiIssueCircuitT : JpkiCertCircuitT<F> {
	typedef JpkiCertCircuitT<F> Base;
	typedef JpkiGadget<F> Gadget;
	typedef BigNumGadget<F> Big;
	typedef typename Big::Int Int;
	uint8_t msgDigest[32]; // SHA-256(msg) (public)
	uint64_t now; // (public)
	// the witness
	BigUint sig;
	size_t spkiOff;
	size_t validityOff;

	JpkiIssueCircuitT() { clearIssue(); }
	explicit JpkiIssueCircuitT(const jpki::Param& _param) : Base(_param) { clearIssue(); }
	void clearIssue()
	{
		memset(msgDigest, 0, sizeof(msgDigest));
		now = 0;
		sig = BigUint();
		spkiOff = 0;
		validityOff = 0;
	}
	/*
		set the witness by the certificate (DER), the modulus of the CA and
		the signature _sig[0..RSA_BYTE) (big endian) of msg by the private key of the certificate
		The signatures and the validity are not verified here (prove fails if they are wrong).
	*/
	bool set(const uint8_t *der, size_t size, const BigUint& caN, const F& _blind, const void *msg, size_t msgSize, const uint8_t *_sig, uint64_t _now)
	{
		if (!Base::set(der, size, caN, _blind)) return false;
		uint64_t notAfter;
		F serial;
		if (!getSerial(serial)) return false;
		if (!jpki::findSpki(spkiOff, this->tbs.data(), this->tbs.size())) return false;
		if (!jpki::findValidity(validityOff, notAfter, this->tbs.data(), this->tbs.size())) return false;
		cybozu::Sha256 sha;
		sha.digest(msgDigest, sizeof(msgDigest), msg, msgSize);
		sig = jpki::toBigUint(_sig, jpki::RSA_BYTE);
		now = _now;
		return true;
	}
	bool getNotAfter(uint64_t& notAfter) const
	{
		size_t off;
		return jpki::findValidity(off, notAfter, this->tbs.data(), this->tbs.size());
	}
	// the serial number of the certificate
	bool getSerial(F& serial) const
	{
		return jpki::getSerial(serial, this->tbs.data(), this->tbs.size());
	}
	// the public input without the hidden ones for param.hiddenAttr
	void makePublicX(std::vector<F>& X, const BigUint& caN, const void *msg, size_t msgSize, uint64_t _now, const F& serial) const
	{
		makeX(X, caN, F(0), msg, msgSize, _now, serial);
		X.erase(X.begin() + this->numLimbs());
	}
	// the public input for the modulus caN, the commitment c, the message, the time and the serial number
	void makeX(std::vector<F>& X, const BigUint& caN, const F& c, const void *msg, size_t msgSize, uint64_t _now, const F& serial) const
	{
		Base::makeX(X, caN, c);
		uint8_t h[32];
		cybozu::Sha256 sha;
		sha.digest(h, sizeof(h), msg, msgSize);
		std::vector<F> hx;
		Sha256Gadget<F>::digestToX(hx, h);
		X.push_back(hx[0]);
		X.push_back(hx[1]);
		X.push_back(F(_now));
		X.push_back(serial);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		const bool hidden = this->param.hiddenAttr;
		if (!this->param.isValid()) return false;
		std::vector<L> bytes, m;
		const bool ok = this->synthesizeCert(cs, bytes, m);
		if (!hidden) this->allocCommitment(cs, m.data());
		std::vector<F> hx;
		Sha256Gadget<F>::digestToX(hx, msgDigest);
		L h[2];
		h[0] = cs.allocInputLin(hx[0]);
		h[1] = cs.allocInputLin(hx[1]);
		const L t = cs.allocInputLin(F(now));
		// the serial number
		{
			L serial;
			Gadget::getSerial(cs, serial, bytes);
			const L x = cs.allocInputLin(serial.value);
			cs.assertEqual(serial, x);
		}
		// the signature of the card
		Int N, S;
		if (!Gadget::getPublicKey(cs, N, bytes, spkiOff, this->param.w)) return false;
		Big::alloc(cs, S, sig, jpki::RSA_BIT, this->param.w);
		std::vector<L> digest;
		Gadget::unpackDigest(cs, digest, h);
		if (!Gadget::verifyRsaDigest(cs, digest, N, S)) return false;
		// the validity
		L notAfter;
		Gadget::getNotAfter(cs, notAfter, bytes, validityOff);
		Gadget::assertValid(cs, notAfter, t);
		if (hidden) {
			for (size_t i = 0; i < m.size(); i++) {
				const L x = cs.allocInputLin(m[i].value);
				cs.assertEqual(m[i], x);
			}
		}
		return ok;
	}
};

typedef JpkiIssueCircuitT<mcl::Fr> JpkiIssueCircuit;

} // mzkp
