#pragma once
/**
	@file
	@brief the step circuit of PBKDF2-HMAC-SHA256 for the IVC (one iteration per step)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	This header is not included by mnova.hpp.

	PBKDF2 (RFC 8018) with HMAC-SHA256, one block of the derived key (32 bytes) :
	  U_1 = HMAC(P, S || INT(i)), U_j = HMAC(P, U_{j-1}), DK = U_1 xor ... xor U_c
	The key P of HMAC is fixed, so the states of SHA-256 after the blocks (P xor ipad) and (P xor opad) are computed once :
	  I = compress(IV, P xor ipad), O = compress(IV, P xor opad)
	and one iteration is two compressions : U = compress(O, compress(I, block) || pad) where block is the padded message (one block).
	The step circuit has about 53k constraints.

	The state z (8 elements). A 128-bit string is an element as a big endian integer :
	  z[0..4) : the block of the next inner hash (512 bits). z[0], z[1] are masked (see below) if z[7] = 0
	  z[4..6) : T = the xor of U_1, ..., U_j (256 bits)
	  z[6]    : the commitment c = Poseidon(I (2 elements), O (2 elements), mask[0], mask[1], blind)
	  z[7]    : 1 for the first step, 0 after that
	z_0 = (the padded block of S || INT(i), 0, 0, c, 1) is made by makeZ0, and the DK is T of z_c (getDK) where c is the number of the steps.

	The secret (I, O, mask, blind) is the witness of each step, and c binds the steps to the same secret.
	z_0 and z_c are public even for the (zero-knowledge) compressed SNARK, so
	- c is hiding by blind,
	- U_c in z_c is masked : z[k] = (the element of U) + mask[k] for k = 0, 1 (the masks are uniformly random elements).
	The intermediate states are hidden by the compressed SNARK (the IVC proof itself is not zero-knowledge).

	Note : the steps prove "I know I, O such that DK is derived from them", not "I know P".
	Pbkdf2Sha256KeyCircuit (for DirectSNARK, two compressions, about 53k constraints) proves for the same c that
	"I know the key block K (64 bytes) such that I = compress(IV, K xor ipad), O = compress(IV, K xor opad) and c is the commitment of (I, O, ...)".
	K is the password padded with zeros (or SHA-256(password) padded with zeros if the password is longer than 64 bytes), that is the key of HMAC.
	The verifier checks the two proofs (the compressed SNARK of the steps and the DirectSNARK of the key) with the same c.

	The length of the salt is at most 51 bytes (S || INT(i) and the padding must be in one block).
*/
#include <mnova/nova.hpp>
#include <mnova/direct.hpp>
#include <mnova/sha256.hpp>
#include <mnova/random.hpp>

namespace mnova {

namespace local {

inline uint32_t sha256Rotr(uint32_t x, int r) { return (x >> r) | (x << (32 - r)); }

// the compression function of SHA-256 (native)
inline void sha256Compress(uint32_t H[8], const uint8_t block[64])
{
	const uint32_t *K = Sha256Gadget<mcl::Fr>::getK();
	uint32_t W[64];
	for (size_t t = 0; t < 16; t++) {
		W[t] = (uint32_t(block[4 * t]) << 24) | (uint32_t(block[4 * t + 1]) << 16) | (uint32_t(block[4 * t + 2]) << 8) | uint32_t(block[4 * t + 3]);
	}
	for (size_t t = 16; t < 64; t++) {
		const uint32_t s0 = sha256Rotr(W[t - 15], 7) ^ sha256Rotr(W[t - 15], 18) ^ (W[t - 15] >> 3);
		const uint32_t s1 = sha256Rotr(W[t - 2], 17) ^ sha256Rotr(W[t - 2], 19) ^ (W[t - 2] >> 10);
		W[t] = s1 + W[t - 7] + s0 + W[t - 16];
	}
	uint32_t a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
	for (size_t t = 0; t < 64; t++) {
		const uint32_t S1 = sha256Rotr(e, 6) ^ sha256Rotr(e, 11) ^ sha256Rotr(e, 25);
		const uint32_t ch = (e & f) ^ (~e & g);
		const uint32_t T1 = h + S1 + ch + K[t] + W[t];
		const uint32_t S0 = sha256Rotr(a, 2) ^ sha256Rotr(a, 13) ^ sha256Rotr(a, 22);
		const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
		const uint32_t T2 = S0 + maj;
		h = g;
		g = f;
		f = e;
		e = d + T1;
		d = c;
		c = b;
		b = a;
		a = T1 + T2;
	}
	H[0] += a;
	H[1] += b;
	H[2] += c;
	H[3] += d;
	H[4] += e;
	H[5] += f;
	H[6] += g;
	H[7] += h;
}

inline void sha256WordsToBytes(uint8_t *out, const uint32_t *w, size_t n)
{
	for (size_t i = 0; i < n; i++) {
		out[4 * i] = uint8_t(w[i] >> 24);
		out[4 * i + 1] = uint8_t(w[i] >> 16);
		out[4 * i + 2] = uint8_t(w[i] >> 8);
		out[4 * i + 3] = uint8_t(w[i]);
	}
}

} // mnova::local

/*
	the native computation of HMAC-SHA256 with a fixed key and messages of one block
	I, O : the states after the blocks (key xor ipad), (key xor opad)
*/
struct HmacSha256State {
	static const size_t BLOCK_BYTES = 64;
	static const size_t DIGEST_BYTES = 32;
	// the longest message such that the inner hash is two blocks (the key block and one block)
	static const size_t MAX_MSG_BYTES = BLOCK_BYTES - 1 - 8;
	uint32_t I[8], O[8];
	HmacSha256State() { clear(); }
	void clear()
	{
		memset(I, 0, sizeof(I));
		memset(O, 0, sizeof(O));
	}
	// k = the key block of HMAC : key || 0... or SHA-256(key) || 0... if keyLen > BLOCK_BYTES
	static void makeKeyBlock(uint8_t k[BLOCK_BYTES], const void *key, size_t keyLen)
	{
		memset(k, 0, BLOCK_BYTES);
		if (keyLen > BLOCK_BYTES) {
			cybozu::Sha256 sha;
			sha.digest(k, DIGEST_BYTES, key, keyLen);
		} else if (keyLen > 0) {
			memcpy(k, key, keyLen);
		}
	}
	void init(const void *key, size_t keyLen)
	{
		uint8_t k[BLOCK_BYTES];
		makeKeyBlock(k, key, keyLen);
		initByKeyBlock(k);
	}
	void initByKeyBlock(const uint8_t k[BLOCK_BYTES])
	{
		uint8_t blk[BLOCK_BYTES];
		const uint32_t *IV = Sha256Gadget<mcl::Fr>::getIV();
		for (size_t i = 0; i < BLOCK_BYTES; i++) blk[i] = k[i] ^ 0x36;
		memcpy(I, IV, sizeof(I));
		local::sha256Compress(I, blk);
		for (size_t i = 0; i < BLOCK_BYTES; i++) blk[i] = k[i] ^ 0x5c;
		memcpy(O, IV, sizeof(O));
		local::sha256Compress(O, blk);
	}
	// block = msg || 0x80 || 0... || the bit length of (the key block || msg) (big endian). msgLen <= MAX_MSG_BYTES
	static bool makeBlock(uint8_t block[BLOCK_BYTES], const void *msg, size_t msgLen)
	{
		if (msgLen > MAX_MSG_BYTES) return false;
		memset(block, 0, BLOCK_BYTES);
		if (msgLen > 0) memcpy(block, msg, msgLen);
		block[msgLen] = 0x80;
		const uint64_t bitLen = uint64_t(BLOCK_BYTES + msgLen) * 8;
		for (size_t i = 0; i < 8; i++) block[BLOCK_BYTES - 1 - i] = uint8_t(bitLen >> (8 * i));
		return true;
	}
	// U = HMAC(key, msg) where block = makeBlock(msg)
	void hmacBlock(uint32_t U[8], const uint8_t block[BLOCK_BYTES]) const
	{
		uint32_t H[8];
		memcpy(H, I, sizeof(H));
		local::sha256Compress(H, block);
		uint8_t d[DIGEST_BYTES], blk[BLOCK_BYTES];
		local::sha256WordsToBytes(d, H, 8);
		makeBlock(blk, d, DIGEST_BYTES);
		memcpy(U, O, sizeof(O));
		local::sha256Compress(U, blk);
	}
};

/*
	DK = the blockIndex-th block (32 bytes) of PBKDF2-HMAC-SHA256(password, salt, numIter) by the native computation
	return false if saltLen > 51 or numIter = 0
*/
inline bool pbkdf2Sha256(uint8_t dk[32], const void *password, size_t passwordLen, const void *salt, size_t saltLen, uint64_t numIter, uint32_t blockIndex = 1)
{
	if (saltLen + 4 > HmacSha256State::MAX_MSG_BYTES || numIter == 0) return false;
	HmacSha256State st;
	st.init(password, passwordLen);
	uint8_t msg[HmacSha256State::BLOCK_BYTES], block[HmacSha256State::BLOCK_BYTES];
	if (saltLen > 0) memcpy(msg, salt, saltLen);
	for (size_t i = 0; i < 4; i++) msg[saltLen + i] = uint8_t(blockIndex >> (8 * (3 - i)));
	HmacSha256State::makeBlock(block, msg, saltLen + 4);
	uint32_t U[8], T[8];
	memset(T, 0, sizeof(T));
	for (uint64_t j = 0; j < numIter; j++) {
		st.hmacBlock(U, block);
		for (size_t i = 0; i < 8; i++) T[i] ^= U[i];
		uint8_t d[32];
		local::sha256WordsToBytes(d, U, 8);
		HmacSha256State::makeBlock(block, d, 32);
	}
	local::sha256WordsToBytes(dk, T, 8);
	return true;
}

template<class F>
struct Pbkdf2Sha256 {
	typedef ConstraintSystem<F> CS;
	typedef Lin<F> L;
	typedef Sha256Gadget<F> Gadget;
	typedef typename Gadget::Word Word;
	typedef typename Gadget::T T;
	static const size_t ARITY = 8;
	static const size_t MAX_SALT_BYTES = HmacSha256State::MAX_MSG_BYTES - 4;
	enum {
		Z_BLOCK = 0, // 4 elements
		Z_T = 4, // 2 elements
		Z_COMM = 6,
		Z_FIRST = 7
	};
	// x = the big endian integer of b[0..16)
	static void bytesToElem(F& x, const uint8_t b[16])
	{
		uint8_t le[16];
		for (size_t i = 0; i < 16; i++) le[i] = b[15 - i];
		x.setLittleEndianMod(le, sizeof(le));
	}
	// the inverse of bytesToElem. return false if x >= 2^128
	static bool elemToBytes(uint8_t b[16], const F& x)
	{
		uint8_t le[32];
		memset(le, 0, sizeof(le));
		x.getLittleEndian(le, sizeof(le));
		for (size_t i = 16; i < 32; i++) {
			if (le[i]) return false;
		}
		for (size_t i = 0; i < 16; i++) b[i] = le[15 - i];
		return true;
	}
	// x = the element of the words w[0..4) (w[0] is the top)
	static void wordsToElem(F& x, const uint32_t w[4])
	{
		uint8_t b[16];
		local::sha256WordsToBytes(b, w, 4);
		bytesToElem(x, b);
	}
	// the secret of the prover
	struct Secret {
		uint8_t key[HmacSha256State::BLOCK_BYTES]; // the key block of HMAC (used only by the key circuit)
		HmacSha256State st;
		F mask[2];
		F blind;
		Secret() { clear(); }
		void clear()
		{
			memset(key, 0, sizeof(key));
			st.clear();
			mask[0].clear();
			mask[1].clear();
			blind.clear();
		}
		// the states of the password and new random mask and blind
		bool init(const void *password, size_t passwordLen)
		{
			HmacSha256State::makeKeyBlock(key, password, passwordLen);
			st.initByKeyBlock(key);
			F r[3];
			if (!local::fillRandom(r, 3)) return false;
			mask[0] = r[0];
			mask[1] = r[1];
			blind = r[2];
			return true;
		}
		// in = (I, O, mask, blind) as 7 elements
		void getElems(F in[7]) const
		{
			wordsToElem(in[0], st.I);
			wordsToElem(in[1], st.I + 4);
			wordsToElem(in[2], st.O);
			wordsToElem(in[3], st.O + 4);
			in[4] = mask[0];
			in[5] = mask[1];
			in[6] = blind;
		}
		void getCommitment(F& c) const
		{
			F in[7];
			getElems(in);
			PoseidonOf<F>::type::hash(c, in, 7);
		}
	};
	/*
		z0 for the salt, the commitment of the secret and the index of the block of the DK (1, 2, ...)
		return false if saltLen > MAX_SALT_BYTES
	*/
	static bool makeZ0(std::vector<F>& z0, const void *salt, size_t saltLen, const F& comm, uint32_t blockIndex = 1)
	{
		if (saltLen > MAX_SALT_BYTES) return false;
		uint8_t msg[HmacSha256State::BLOCK_BYTES], block[HmacSha256State::BLOCK_BYTES];
		if (saltLen > 0) memcpy(msg, salt, saltLen);
		for (size_t i = 0; i < 4; i++) msg[saltLen + i] = uint8_t(blockIndex >> (8 * (3 - i)));
		if (!HmacSha256State::makeBlock(block, msg, saltLen + 4)) return false;
		z0.resize(ARITY);
		for (size_t k = 0; k < 4; k++) bytesToElem(z0[Z_BLOCK + k], block + 16 * k);
		z0[Z_T].clear();
		z0[Z_T + 1].clear();
		z0[Z_COMM] = comm;
		z0[Z_FIRST] = 1;
		return true;
	}
	// the DK of the state z after the steps. return false if z is not a valid state
	static bool getDK(uint8_t dk[32], const std::vector<F>& z)
	{
		if (z.size() != ARITY) return false;
		return elemToBytes(dk, z[Z_T]) && elemToBytes(dk + 16, z[Z_T + 1]);
	}
	// the commitment of the state z
	static const F& getCommitment(const std::vector<F>& z) { return z[Z_COMM]; }

	// w[0..4) = the words of x (x must be less than 2^128) : 129 constraints
	static void unpack(CS& cs, Word *w, const L& x)
	{
		std::vector<L> bits;
		cs.toBits(bits, x, 128);
		for (size_t q = 0; q < 4; q++) {
			for (size_t b = 0; b < 32; b++) w[q][b] = T(bits[32 * (3 - q) + b]);
		}
	}
	// the element of the words w[0..4)
	static L pack(const Word *w)
	{
		L x;
		F pw = 1;
		for (size_t i = 0; i < 128; i++) {
			x.addMul(w[3 - i / 32][i % 32].v, pw);
			pw += pw;
		}
		return x;
	}
	static L constElem(const uint32_t w[4])
	{
		F v;
		wordsToElem(v, w);
		L x;
		x.setConst(v);
		return x;
	}
	// one iteration
	static void step(CS& cs, const Secret& secret, const L *zIn, L *zOut)
	{
		// the secret and its commitment
		F sv[7];
		secret.getElems(sv);
		L s[7];
		for (size_t i = 0; i < 7; i++) s[i] = cs.allocLin(sv[i]);
		Word I[8], O[8];
		unpack(cs, I, s[0]);
		unpack(cs, I + 4, s[1]);
		unpack(cs, O, s[2]);
		unpack(cs, O + 4, s[3]);
		L c;
		PoseidonGadget<F>::hash(cs, c, s, 7);
		cs.assertEqual(c, zIn[Z_COMM]);
		// the block : remove the masks if it is not the first step
		Word M[16];
		const L notFirst = CS::one() - zIn[Z_FIRST];
		for (size_t k = 0; k < 4; k++) {
			L b = zIn[Z_BLOCK + k];
			if (k < 2) {
				L t;
				cs.mul(t, notFirst, s[4 + k]);
				b -= t;
			}
			unpack(cs, M + 4 * k, b);
		}
		// the inner hash
		Word H[8];
		for (size_t i = 0; i < 8; i++) H[i] = I[i];
		Gadget::compress(cs, H, M);
		// the outer hash : the digest (32 bytes) || 0x80 || 0... || the bit length of 64 + 32 bytes
		const uint32_t pad0[4] = { 0x80000000, 0, 0, 0 };
		const uint32_t pad1[4] = { 0, 0, 0, (64 + 32) * 8 };
		Word M2[16], U[8];
		for (size_t i = 0; i < 8; i++) M2[i] = H[i];
		for (size_t i = 0; i < 4; i++) {
			Gadget::setConst(M2[8 + i], pad0[i]);
			Gadget::setConst(M2[12 + i], pad1[i]);
		}
		for (size_t i = 0; i < 8; i++) U[i] = O[i];
		Gadget::compress(cs, U, M2);
		// T ^= U
		Word Tw[8];
		unpack(cs, Tw, zIn[Z_T]);
		unpack(cs, Tw + 4, zIn[Z_T + 1]);
		for (size_t i = 0; i < 8; i++) {
			for (size_t b = 0; b < 32; b++) Tw[i][b] = Gadget::bitXor(cs, Tw[i][b], U[i][b]);
		}
		// the next block is U with the same padding as the outer hash (the masks are added to U)
		zOut[Z_BLOCK] = pack(U) + s[4];
		zOut[Z_BLOCK + 1] = pack(U + 4) + s[5];
		zOut[Z_BLOCK + 2] = constElem(pad0);
		zOut[Z_BLOCK + 3] = constElem(pad1);
		zOut[Z_T] = pack(Tw);
		zOut[Z_T + 1] = pack(Tw + 4);
		zOut[Z_COMM] = zIn[Z_COMM];
		zOut[Z_FIRST] = CS::zero();
	}
	/*
		the key circuit : I, O are computed from the key block, and c is the commitment of (I, O, mask, blind)
		two compressions (the states start from the constant IV)
	*/
	static void keyToCommitment(CS& cs, const Secret& secret, const L& c)
	{
		std::vector<L> bits;
		Gadget::allocBytes(cs, bits, secret.key, HmacSha256State::BLOCK_BYTES);
		Word MI[16], MO[16];
		for (size_t i = 0; i < HmacSha256State::BLOCK_BYTES; i++) {
			for (size_t j = 0; j < 8; j++) {
				const T b(bits[8 * i + j]);
				const size_t pos = 8 * (3 - i % 4) + j;
				MI[i / 4][pos] = ((0x36 >> j) & 1) ? Gadget::bitNot(b) : b;
				MO[i / 4][pos] = ((0x5c >> j) & 1) ? Gadget::bitNot(b) : b;
			}
		}
		Word I[8], O[8];
		Gadget::setIV(I);
		Gadget::compress(cs, I, MI);
		Gadget::setIV(O);
		Gadget::compress(cs, O, MO);
		L s[7];
		s[0] = pack(I);
		s[1] = pack(I + 4);
		s[2] = pack(O);
		s[3] = pack(O + 4);
		s[4] = cs.allocLin(secret.mask[0]);
		s[5] = cs.allocLin(secret.mask[1]);
		s[6] = cs.allocLin(secret.blind);
		L h;
		PoseidonGadget<F>::hash(cs, h, s, 7);
		cs.assertEqual(h, c);
	}
};

/*
	the step circuit of one iteration of PBKDF2-HMAC-SHA256
	The prover sets secret (Secret::init). The verifier uses the default one (only the shape is used).
*/
template<class F>
struct Pbkdf2Sha256StepCircuitT : StepCircuit<F> {
	typedef Pbkdf2Sha256<F> Pbkdf2;
	typename Pbkdf2::Secret secret;
	size_t arity() const override { return Pbkdf2::ARITY; }
	bool synthesize(ConstraintSystem<F>& cs, const Lin<F> *zIn, Lin<F> *zOut) const override
	{
		Pbkdf2::step(cs, secret, zIn, zOut);
		return true;
	}
};

typedef Pbkdf2Sha256StepCircuitT<mcl::Fr> Pbkdf2Sha256StepCircuit;

/*
	"I know the key block of HMAC whose states I, O are committed to c with (mask, blind)" for DirectSNARK
	X = (c) where c is the commitment of the step circuit (z[Z_COMM]).
	The prover sets the same secret as the step circuit. The verifier uses the default one (only the shape is used).
*/
template<class F>
struct Pbkdf2Sha256KeyCircuitT : Circuit<F> {
	typedef Pbkdf2Sha256<F> Pbkdf2;
	typename Pbkdf2::Secret secret;
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		F cv;
		secret.getCommitment(cv);
		const Lin<F> c = cs.allocInputLin(cv);
		Pbkdf2::keyToCommitment(cs, secret, c);
		return true;
	}
};

typedef Pbkdf2Sha256KeyCircuitT<mcl::Fr> Pbkdf2Sha256KeyCircuit;

} // mnova
