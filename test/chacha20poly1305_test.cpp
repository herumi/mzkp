#include <mzkp/mzkp.hpp>
#include <mzkp/chacha20poly1305.hpp>
#include <mzkp/direct.hpp>
#include <cybozu/test.hpp>
#define CYBOZU_BENCH_CHRONO
#include <cybozu/benchmark.hpp>
#include <cybozu/xorshift.hpp>
#include <string>

using namespace mzkp;
typedef mcl::Fr F;
typedef Lin<F> L;
typedef ChaCha20Poly1305Gadget<F> Aead;
typedef Aead::ChaCha ChaCha;
typedef Aead::Poly Poly;
typedef Aead::Word Word;

cybozu::XorShift g_rg;

double msec(const cybozu::CpuClock& clk) { return clk.getClock() / 1e6; }

CYBOZU_TEST_AUTO(init)
{
	CYBOZU_TEST_ASSERT(init());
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

std::vector<uint8_t> fromHex(const std::string& s)
{
	std::vector<uint8_t> v(s.size() / 2);
	for (size_t i = 0; i < v.size(); i++) v[i] = uint8_t(strtol(s.substr(i * 2, 2).c_str(), 0, 16));
	return v;
}

// made by ChaCha20Poly1305 of cryptography (Python). The first is RFC 8439 2.8.2
const struct Vec { const char *key, *nonce, *pt, *aad, *ct, *tag; } g_vec[] = {
	{
		"808182838485868788898a8b8c8d8e8f909192939495969798999a9b9c9d9e9f", "070000004041424344454647",
		"4c616469657320616e642047656e746c656d656e206f662074686520636c617373206f66202739393a204966204920636f756c64206f6666657220796f75206f6e6c79206f6e652074697020666f7220746865206675747572652c2073756e73637265656e20776f756c642062652069742e",
		"50515253c0c1c2c3c4c5c6c7",
		"d31a8d34648e60db7b86afbc53ef7ec2a4aded51296e08fea9e2b5a736ee62d63dbea45e8ca9671282fafb69da92728b1a71de0a9e060b2905d6a5b67ecd3b3692ddbd7f2d778b8c9803aee328091b58fab324e4fad675945585808b4831d7bc3ff4def08e4b7a9de576d26586cec64b6116",
		"1ae10b594f09e26a7e902ecbd0600691"
	},
	{
		"d1a5ac9a015fac2ef7b341673635512a1511f41fe37d111b267f039eec5d4f58", "820d5d8baf762ec66dcd56fe",
		"",
		"",
		"",
		"6b0715925d97b261153badf78fdeda22"
	},
	{
		"6ab9f1eb8f7d3388f4f9d586f66e99fd54080df2c446f0e58668b09c08a16dd0", "676b8bb84ce7267dd520deca",
		"",
		"f55ff16f66",
		"",
		"d15cd00861b3a2da13b1d5f2b81eacaf"
	},
	{
		"015f7e6bc5aeaf483724089e9252cc13b50951a6b69412522765cff4d780306e", "0480a93d2e9b094b89e08e01",
		"39",
		"",
		"47",
		"3c0e7301829ef009f4f517d7a4d3b771"
	},
	{
		"2f5052c9fd15b19a18c584d01363568198613f0c34e84409ef7938709a159ec2", "8721d664ef60096aa559e1aa",
		"43bb00d0ce7790a53b91256b370c887b",
		"f46dd28a5499d8efef0b8fb8ee1ec1c5",
		"0519d7b1f9dc65cd2b0e76f98caccee7",
		"2478778f2b00570c56bcac5e992b983f"
	},
	{
		"94091dd64a21ffe94214bc6d17deeb43873a5cf2f0a71b4b5caa9a5c81b6967d", "88450b082ec4df2fdccd3a62",
		"ab71fc4c8a1c4d62b9202b36ee7c07dd398a0907a37037bd8c3959d6af573608ab71fc4c8a1c4d62b9202b36ee7c07dd398a0907a37037bd8c3959d6af5736",
		"4539e4b4889079c2a00afeae",
		"0f9c1436e82922e65edd9ea256af81289f1b71bc779358c96a3da702e6e7c3cbce0f746160124bdea6716c34ab27256dfdc16aa1b08a19848ba33920c5dcd3",
		"3c35ae022e5a74963f19d93270fdcb46"
	},
	{
		"88dbf612972c594a2c2f6dde493ef1c4cd27adba8c36e6ebd00b89ff143aba61", "4a8456f10e37689778cef532",
		"536c351ae15e5f5e3dc37bcc5dea8ab641e70fc0431a088a1d684aef2ebf3e5b536c351ae15e5f5e3dc37bcc5dea8ab641e70fc0431a088a1d684aef2ebf3e5b",
		"",
		"75093411fe26ee5bf16447974cb7796ab8b5061730fa49ae9a7466764b4199608a3e8e1bccde379618764e6ebee89a5f57efc9d205bc2b8e78ff13c34980a19b",
		"7acb69a02bbfab77b651b6a0d19218e8"
	},
	{
		"1d92ad4b6987fa0347cc5d2fb6cf9e47c83f4f6caeb3b5ef6f629730528921c3", "2d8e452e1634cae42e17cc9e",
		"7d087a2e212c110e851c7b6fdc2853a41e7db1690beef7a9c11b3a26ee77e8537d087a2e212c110e851c7b6fdc2853a41e7db1690beef7a9c11b3a26ee77e8537d",
		"730bea4ff16f200fb931b06cae08a5da8e",
		"c85a32c4ecb2c8d0304848b37ec7802945dafdd97a0d910e047b37b33fec0c17848fe33b68115cdde6265e4331574b911036b9c803e36cb733b23610bc00e88071",
		"a5a8d0aed31e66fb07eed0a65d217eac"
	},
	{
		"fb848c99b9a43ec7866a23ea000c1939a168f5ff17314a0b88c7be711d7ef7d0", "6f5eba2319bd7584711fc21c",
		"03fbd36c05856bca596b0bcb4466f4f30f0119a41be2b9fcebfa71d68178b11603fbd36c05856bca596b0bcb4466f4f30f0119a41be2b9fcebfa71d68178b11603fbd36c05856bca596b0bcb4466f4f30f0119a41be2b9fcebfa71d68178b11603fbd36c05856bca596b0bcb4466f4f30f0119a41be2b9fcebfa71d68178b116",
		"20377cec9f51f6bf5ba1fa64649f3b1614e4eee833fd0fc5893f24f6e0accbaf",
		"dc4c3aaa80df69d5d7e6ff8436267c8eb5a4e16f0cd978582bf17ef014d6a650cce15d5e1428cdda9cfe4c6820f1b11aee525719e678ca0be4ed40ab0e06a0afa1580c139167dbd36170ddec481c5ade1b7dc2216df70c1838b91a2ff96a893e7c0126f0775d9a32ae563bba8ca7ed7ecd209c73c62601ad61fd2a605f5170d6",
		"3752b5b9ce5573e8d7bd4ca5b68da719"
	},
	{
		"5a3df89da7bf23d71ec63f111d9171c3f05047380a17812f20248e63cfded4fb", "104e736cd8917d320576a48e",
		"9b85c0828dcfbc883726fc200c987baa9826da6ba6a358643a69a52d8698d72e9b85c0828dcfbc883726fc200c987baa9826da6ba6a358643a69a52d8698d72e9b85c0828dcfbc883726fc200c987baa9826da6ba6a358643a69a52d8698d72e9b85c0828dcfbc883726fc200c987baa9826da6ba6a358643a69a52d8698d72e9b85c0828dcfbc883726fc200c987baa9826da6ba6a358643a69a52d8698d72e9b85c0828dcfbc883726fc200c987baa9826da6ba6a358643a69a52d8698d72e9b85c0828dcfbc88",
		"ce",
		"2ce20326bf07a61d972323c10dc117caf28bbee8cb4adc23e90c6d6a926cdb7b87444d885ed9238352ba0655897135eb471336d84c0c21c7f874e7761c6983ab2009a5246dbbc7975ca3d88e7ffdb72d53df6eeefcd7b066a9692cb929c6eeba8b963734705d7acff2c899a43bf340319c316b2dfdab6f7b64a1fab9f606c50d56bb4fddc811066e0c0cec9863dc317ba78f061d392695c6cab824797f8d068063f1b31b80c03d54a510678f943e3fe1baa71aef70ae53b871b8f05032a1311b8191c16f72cc502b",
		"456652603449ce66351b167059d57aa6"
	},
	{
		"c3c81c2b9a9ae9e358d68fc47dbc8596f19b420011e71c657d1616f14fb77917", "9d109e0c6a5ccedf2cd060f1",
		"26148c43a19c95f0115e594c688e9f",
		"2b12242f306cde1c5f3670f1ea20dd4d6390316bd23102f2cb9d640f48b174d72b",
		"98f4b25d04449f767379ce0f94ac1d",
		"9068d4cab6c375ebdef264283cf1b223"
	},
};

CYBOZU_TEST_AUTO(native)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const Vec& v = g_vec[i];
		const std::vector<uint8_t> key = fromHex(v.key), nonce = fromHex(v.nonce), pt = fromHex(v.pt), aad = fromHex(v.aad);
		std::vector<uint8_t> ct(pt.size()), dec(pt.size());
		uint8_t tag[16];
		CYBOZU_TEST_ASSERT(chacha20Poly1305Encrypt(ct.data(), tag, key.data(), nonce.data(), pt.data(), pt.size(), aad.data(), aad.size()));
		CYBOZU_TEST_EQUAL(toHex(ct.data(), ct.size()), v.ct);
		CYBOZU_TEST_EQUAL(toHex(tag, 16), v.tag);
		CYBOZU_TEST_ASSERT(chacha20Poly1305Decrypt(dec.data(), key.data(), nonce.data(), ct.data(), ct.size(), tag, aad.data(), aad.size()));
		CYBOZU_TEST_ASSERT(dec == pt);
		// a wrong tag, ciphertext, aad
		tag[3] ^= 1;
		CYBOZU_TEST_ASSERT(!chacha20Poly1305Decrypt(dec.data(), key.data(), nonce.data(), ct.data(), ct.size(), tag, aad.data(), aad.size()));
		tag[3] ^= 1;
		if (!ct.empty()) {
			ct[0] ^= 1;
			CYBOZU_TEST_ASSERT(!chacha20Poly1305Decrypt(dec.data(), key.data(), nonce.data(), ct.data(), ct.size(), tag, aad.data(), aad.size()));
			ct[0] ^= 1;
		}
		if (!aad.empty()) {
			std::vector<uint8_t> bad = aad;
			bad.back() ^= 0x80;
			CYBOZU_TEST_ASSERT(!chacha20Poly1305Decrypt(dec.data(), key.data(), nonce.data(), ct.data(), ct.size(), tag, bad.data(), bad.size()));
		}
	}
	// RFC 8439 2.6.2 : the key of Poly1305
	{
		const std::vector<uint8_t> key = fromHex("808182838485868788898a8b8c8d8e8f909192939495969798999a9b9c9d9e9f"), nonce = fromHex("000000000001020304050607");
		uint8_t pk[32];
		chacha20Poly1305Key(pk, key.data(), nonce.data());
		CYBOZU_TEST_EQUAL(toHex(pk, 32), "8ad5a08b905f81cc815040274ab29471a833b637e3fd0da508dbb8e2fdd1a646");
	}
}

bool isSat(const ConstraintSystem<F>& cs, R1CSShape<F> *pS = 0)
{
	if (!cs.ok) return false;
	R1CSShape<F> S;
	CYBOZU_TEST_ASSERT(cs.getShape(S));
	if (pS) *pS = S;
	std::vector<F> W, X;
	cs.getWitness(W, X);
	const F one = 1;
	return S.isSatZ(W.data(), one, X.data(), 0);
}

void getBytes(uint8_t *out, const L *bits, size_t len)
{
	memset(out, 0, len);
	for (size_t i = 0; i < 8 * len; i++) {
		CYBOZU_TEST_ASSERT(bits[i].value.isZero() || bits[i].value.isOne());
		if (!bits[i].value.isZero()) out[i / 8] |= uint8_t(1 << (i % 8));
	}
}

// the encryption by the gadget (all the values are allocated)
bool gadgetEncrypt(std::vector<uint8_t>& ct, uint8_t tag[16], ConstraintSystem<F>& cs, const uint8_t key[32], const uint8_t nonce[12], const std::vector<uint8_t>& pt, const std::vector<uint8_t>& aad)
{
	Word k[8], n[3];
	ChaCha::allocWords(cs, k, key, 8);
	ChaCha::allocWords(cs, n, nonce, 3);
	std::vector<L> ptBits, aadBits, ctBits(8 * pt.size());
	Sha256Gadget<F>::allocBytes(cs, ptBits, pt.data(), pt.size());
	Sha256Gadget<F>::allocBytes(cs, aadBits, aad.data(), aad.size());
	L tagBits[128];
	if (!Aead::encrypt(cs, ctBits.data(), tagBits, k, n, ptBits.data(), pt.size(), aadBits.data(), aad.size())) return false;
	ct.resize(pt.size());
	getBytes(ct.data(), ctBits.data(), ct.size());
	getBytes(tag, tagBits, 16);
	return true;
}

CYBOZU_TEST_AUTO(gadget)
{
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(g_vec); i++) {
		const Vec& v = g_vec[i];
		const std::vector<uint8_t> key = fromHex(v.key), nonce = fromHex(v.nonce), pt = fromHex(v.pt), aad = fromHex(v.aad);
		ConstraintSystem<F> cs(true);
		std::vector<uint8_t> ct;
		uint8_t tag[16];
		CYBOZU_TEST_ASSERT(gadgetEncrypt(ct, tag, cs, key.data(), nonce.data(), pt, aad));
		CYBOZU_TEST_EQUAL(toHex(ct.data(), ct.size()), v.ct);
		CYBOZU_TEST_EQUAL(toHex(tag, 16), v.tag);
		R1CSShape<F> S;
		CYBOZU_TEST_ASSERT(isSat(cs, &S));
		printf("pt %3zu bytes, aad %2zu bytes : %u constraints\n", pt.size(), aad.size(), S.numCons);
		// the shape depends only on the lengths
		{
			std::vector<uint8_t> key2(32), nonce2(12), pt2(pt.size()), aad2(aad.size()), ct2, expected(pt.size());
			for (size_t j = 0; j < 32; j++) key2[j] = uint8_t(g_rg.get32());
			for (size_t j = 0; j < 12; j++) nonce2[j] = uint8_t(g_rg.get32());
			for (size_t j = 0; j < pt2.size(); j++) pt2[j] = uint8_t(g_rg.get32());
			for (size_t j = 0; j < aad2.size(); j++) aad2[j] = uint8_t(g_rg.get32());
			ConstraintSystem<F> cs2(true);
			uint8_t tag2[16], expectedTag[16];
			CYBOZU_TEST_ASSERT(gadgetEncrypt(ct2, tag2, cs2, key2.data(), nonce2.data(), pt2, aad2));
			CYBOZU_TEST_ASSERT(chacha20Poly1305Encrypt(expected.data(), expectedTag, key2.data(), nonce2.data(), pt2.data(), pt2.size(), aad2.data(), aad2.size()));
			CYBOZU_TEST_ASSERT(ct2 == expected);
			CYBOZU_TEST_EQUAL_ARRAY(tag2, expectedTag, 16);
			R1CSShape<F> S2;
			CYBOZU_TEST_ASSERT(isSat(cs2, &S2));
			CYBOZU_TEST_ASSERT(S == S2);
		}
		// the witness without the shape is the same
		{
			ConstraintSystem<F> cs3(false);
			std::vector<uint8_t> ct3;
			uint8_t tag3[16];
			CYBOZU_TEST_ASSERT(gadgetEncrypt(ct3, tag3, cs3, key.data(), nonce.data(), pt, aad));
			CYBOZU_TEST_ASSERT(cs3.ok);
			CYBOZU_TEST_ASSERT(ct3 == ct);
			std::vector<F> W, X, W3, X3;
			cs.getWitness(W, X);
			cs3.getWitness(W3, X3);
			CYBOZU_TEST_ASSERT(W == W3);
		}
	}
}

// the parts : the key of Poly1305, the decryption from a block in the middle
/*
	The counter of ChaCha20 is 32 bits and the block 0 is the key of Poly1305,
	so the AEAD must reject a message of more than (2^32 - 1) 64 bytes.
*/
CYBOZU_TEST_AUTO(maxLen)
{
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(0));
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(0, 0));
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(0, UINT32_MAX));
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(1, UINT32_MAX));
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(64, UINT32_MAX));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(65, UINT32_MAX));
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(128, UINT32_MAX - 1));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(129, UINT32_MAX - 1));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(SIZE_MAX, UINT32_MAX));
	const uint8_t key[32] = {}, nonce[12] = {};
	uint8_t tag[16] = {};
#if SIZE_MAX > UINT32_MAX
	const size_t maxLen = size_t(UINT32_MAX) * 64;
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(maxLen));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(maxLen + 1));
	CYBOZU_TEST_ASSERT(chacha20IsValidLen(maxLen + 64, 0));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(maxLen + 65, 0));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(SIZE_MAX));
	CYBOZU_TEST_ASSERT(!chacha20IsValidLen(SIZE_MAX, 0));
	// the buffers are not touched if the length is rejected
	{
		uint8_t buf[1] = {};
		const uint8_t zero[16] = {};
		CYBOZU_TEST_ASSERT(!chacha20Poly1305Encrypt(buf, tag, key, nonce, buf, maxLen + 1, 0, 0));
		CYBOZU_TEST_ASSERT(!chacha20Poly1305Decrypt(buf, key, nonce, buf, maxLen + 1, tag, 0, 0));
		CYBOZU_TEST_EQUAL(buf[0], 0);
		CYBOZU_TEST_EQUAL_ARRAY(tag, zero, 16);
	}
#endif
	// the gadget: the last block of the counter is accepted and the next one is rejected
	{
		ConstraintSystem<F> cs(true);
		Word k[8], n[3];
		ChaCha::allocWords(cs, k, key, 8);
		ChaCha::allocWords(cs, n, nonce, 3);
		const uint8_t pt[65] = {};
		std::vector<L> ptBits, ctBits(8 * 65);
		Sha256Gadget<F>::allocBytes(cs, ptBits, pt, 65);
		const uint32_t n0 = cs.numCons();
		CYBOZU_TEST_ASSERT(!Aead::xorStream(cs, ctBits.data(), ptBits.data(), 65, k, n, UINT32_MAX));
		CYBOZU_TEST_EQUAL(cs.numCons(), n0);
		CYBOZU_TEST_ASSERT(Aead::xorStream(cs, ctBits.data(), ptBits.data(), 64, k, n, UINT32_MAX));
		CYBOZU_TEST_ASSERT(cs.numCons() > n0);
		uint8_t ct[64], expected[64];
		getBytes(ct, ctBits.data(), 64);
		chacha20Xor(expected, pt, 64, key, nonce, UINT32_MAX);
		CYBOZU_TEST_EQUAL_ARRAY(ct, expected, 64);
		CYBOZU_TEST_ASSERT(isSat(cs));
	}
}

CYBOZU_TEST_AUTO(parts)
{
	const Vec& v = g_vec[0];
	const std::vector<uint8_t> key = fromHex(v.key), nonce = fromHex(v.nonce), pt = fromHex(v.pt), ct = fromHex(v.ct);
	ConstraintSystem<F> cs(true);
	Word k[8], n[3];
	ChaCha::allocWords(cs, k, key.data(), 8);
	ChaCha::allocWords(cs, n, nonce.data(), 3);
	Aead::Int r;
	L sBits[128];
	uint32_t n0 = cs.numCons();
	Aead::polyKey(cs, r, sBits, k, n);
	printf("polyKey %u constraints\n", cs.numCons() - n0);
	uint8_t pk[32], s[16];
	chacha20Poly1305Key(pk, key.data(), nonce.data());
	getBytes(s, sBits, 16);
	CYBOZU_TEST_EQUAL_ARRAY(s, pk + 16, 16);
	// RFC 8439 2.8.2 : the key of Poly1305
	CYBOZU_TEST_EQUAL(toHex(pk, 32), "7bac2b252db447af09b67a55a4e955840ae1d6731075d9eb2a9375783ed553ff");
	// the second block of the ciphertext only (the counter 2)
	std::vector<L> ctBits, ptBits(8 * 50);
	Sha256Gadget<F>::allocBytes(cs, ctBits, ct.data() + 64, 50);
	n0 = cs.numCons();
	CYBOZU_TEST_ASSERT(Aead::xorStream(cs, ptBits.data(), ctBits.data(), 50, k, n, 2));
	printf("xorStream of 50 bytes %u constraints\n", cs.numCons() - n0);
	uint8_t dec[50];
	getBytes(dec, ptBits.data(), 50);
	CYBOZU_TEST_EQUAL_ARRAY(dec, pt.data() + 64, 50);
	CYBOZU_TEST_ASSERT(isSat(cs));
}

/*
	"I know the key and the plaintext such that (ct, tag) is the encryption with the nonce and aad" for DirectSNARK (only for the test)
	X = (nonce, the blocks of aad, the blocks of ct, tag) : the bytes are little endian integers (16 bytes for a block)
*/
struct EncCircuit : Circuit<F> {
	uint8_t key[32], nonce[12];
	std::vector<uint8_t> pt, aad;
	EncCircuit(size_t len, size_t aadLen) : pt(len), aad(aadLen)
	{
		memset(key, 0, sizeof(key));
		memset(nonce, 0, sizeof(nonce));
	}
	static void addBlocks(std::vector<F>& X, const std::vector<uint8_t>& v)
	{
		for (size_t pos = 0; pos < v.size(); pos += 16) {
			F x;
			x.setLittleEndianMod(v.data() + pos, v.size() - pos < 16 ? v.size() - pos : 16);
			X.push_back(x);
		}
	}
	static void getX(std::vector<F>& X, const uint8_t nonce[12], const std::vector<uint8_t>& aad, const std::vector<uint8_t>& ct, const uint8_t tag[16])
	{
		X.clear();
		F x;
		x.setLittleEndianMod(nonce, 12);
		X.push_back(x);
		addBlocks(X, aad);
		addBlocks(X, ct);
		x.setLittleEndianMod(tag, 16);
		X.push_back(x);
	}
	// the bits of the public inputs of the blocks of len bytes
	static void toBits(ConstraintSystem<F>& cs, std::vector<L>& bits, const L *x, size_t len)
	{
		bits.clear();
		for (size_t pos = 0; pos < len; pos += 16) {
			std::vector<L> b;
			cs.toBits(b, x[pos / 16], 8 * (len - pos < 16 ? len - pos : 16));
			bits.insert(bits.end(), b.begin(), b.end());
		}
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		std::vector<uint8_t> ct(pt.size());
		uint8_t tag[16];
		CYBOZU_TEST_ASSERT(chacha20Poly1305Encrypt(ct.data(), tag, key, nonce, pt.data(), pt.size(), aad.data(), aad.size()));
		std::vector<F> X;
		getX(X, nonce, aad, ct, tag);
		std::vector<L> x(X.size());
		for (size_t i = 0; i < X.size(); i++) x[i] = cs.allocInputLin(X[i]);
		const size_t na = (aad.size() + 15) / 16, nc = (pt.size() + 15) / 16;
		Word k[8], n[3];
		std::vector<L> nb, aadBits, ctBits, ptBits, outBits(8 * pt.size());
		cs.toBits(nb, x[0], 96);
		ChaCha::bitsToWords(n, nb.data(), 3);
		toBits(cs, aadBits, x.data() + 1, aad.size());
		toBits(cs, ctBits, x.data() + 1 + na, pt.size());
		ChaCha::allocWords(cs, k, key, 8);
		Sha256Gadget<F>::allocBytes(cs, ptBits, pt.data(), pt.size());
		L tagBits[128];
		if (!Aead::encrypt(cs, outBits.data(), tagBits, k, n, ptBits.data(), pt.size(), aadBits.data(), aad.size())) return false;
		for (size_t i = 0; i < outBits.size(); i++) cs.assertEqual(outBits[i], ctBits[i]);
		L sum;
		F pw = 1;
		for (size_t i = 0; i < 128; i++) {
			sum.addMul(tagBits[i], pw);
			pw += pw;
		}
		cs.assertEqual(sum, x[1 + na + nc]);
		return true;
	}
};

template<class S>
void testSnark(const char *name, const KZGSRS *srs, size_t len, size_t aadLen)
{
	EncCircuit vc(len, aadLen);
	DirectPublicParams pp;
	if (srs) {
		CYBOZU_TEST_ASSERT(pp.setupKZG(vc, *srs));
	} else {
		CYBOZU_TEST_ASSERT(pp.setup(vc));
	}
	typename S::ProverKey pk;
	typename S::VerifierKey vk;
	CYBOZU_TEST_ASSERT(S::setup(pk, vk, pp));
	EncCircuit c(len, aadLen);
	for (size_t i = 0; i < 32; i++) c.key[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < 12; i++) c.nonce[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < len; i++) c.pt[i] = uint8_t(g_rg.get32());
	for (size_t i = 0; i < aadLen; i++) c.aad[i] = uint8_t(g_rg.get32());
	S snark;
	std::vector<F> X, X2;
	cybozu::CpuClock clk;
	clk.begin();
	CYBOZU_TEST_ASSERT(snark.prove(pp, pk, c, &X));
	clk.end();
	// the public inputs of the verifier are made from the ciphertext
	std::vector<uint8_t> ct(len);
	uint8_t tag[16];
	CYBOZU_TEST_ASSERT(chacha20Poly1305Encrypt(ct.data(), tag, c.key, c.nonce, c.pt.data(), len, c.aad.data(), aadLen));
	EncCircuit::getX(X2, c.nonce, c.aad, ct, tag);
	CYBOZU_TEST_ASSERT(X == X2);
	cybozu::CpuClock vclk;
	vclk.begin();
	CYBOZU_TEST_ASSERT(snark.verify(vk, pp, X2));
	vclk.end();
	printf("%s pt %zu bytes, aad %zu bytes numCons=%u prove %.1f msec, verify %.1f msec, proof %zu bytes\n", name, len, aadLen, pp.numCons(), msec(clk), msec(vclk), snark.getSerializedByteSize());
	for (size_t i = 0; i < X2.size(); i += (i < 3 ? 1 : X2.size() / 5 + 1)) {
		std::vector<F> bad = X2;
		bad[i] += 1;
		CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, bad));
	}
	std::vector<F> bad = X2;
	bad.back() += 1;
	CYBOZU_TEST_ASSERT(!snark.verify(vk, pp, bad));
}

CYBOZU_TEST_AUTO(snark)
{
#ifdef NDEBUG
	const size_t tbl[][2] = { { 100, 13 }, { 1024, 16 } };
#else
	// the large circuit is too slow for -O0 with the sanitizer (make test DEBUG=1)
	const size_t tbl[][2] = { { 100, 13 } };
#endif
	for (size_t i = 0; i < CYBOZU_NUM_OF_ARRAY(tbl); i++) {
		const size_t len = tbl[i][0], aadLen = tbl[i][1];
		testSnark<DirectSNARK>("aead(IPA)", 0, len, aadLen);
		EncCircuit c(len, aadLen);
		DirectPublicParams pp;
		CYBOZU_TEST_ASSERT(pp.setup(c));
		KZGSRS srs;
		srs.setupInsecure(pp.keySize(false));
		testSnark<DirectSNARKKZG>("aead(HyperKZG)", &srs, len, aadLen);
	}
}
