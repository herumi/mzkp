/*
	C API of Groth16 of mzkp
*/
#include <mzkp/mzkp.hpp>
#include <mzkp/groth16.hpp>
#include <mzkp/groth16.h>
#if MCL_USE_GRUMPKIN != 0
#include <mzkp/mzkp.h>
#endif
#include "capi_util.hpp"

using mzkp::capi::guard;
using mzkp::capi::create;

typedef mcl::Fr Fr;

struct mzkpGroth16Pk {
	mzkp::groth16::ProvingKey pk;
};

struct mzkpGroth16Vk {
	mzkp::groth16::VerifyingKey vk;
};

namespace {

static_assert(sizeof(mclBnFr) == sizeof(Fr), "mclBnFr and mcl::Fr must have the same layout");
static_assert(sizeof(mclBnG1) == sizeof(mcl::G1), "mclBnG1 and mcl::G1 must have the same layout");
static_assert(sizeof(mclBnG2) == sizeof(mcl::G2), "mclBnG2 and mcl::G2 must have the same layout");
static_assert(sizeof(mzkpGroth16Proof) == sizeof(mzkp::groth16::Proof), "mzkpGroth16Proof and mzkp::groth16::Proof must have the same layout");

inline const Fr *cast(const mclBnFr *p) { return reinterpret_cast<const Fr*>(p); }
inline Fr *cast(mclBnFr *p) { return reinterpret_cast<Fr*>(p); }
inline const mzkp::groth16::Proof *cast(const mzkpGroth16Proof *p) { return reinterpret_cast<const mzkp::groth16::Proof*>(p); }
inline mzkp::groth16::Proof *cast(mzkpGroth16Proof *p) { return reinterpret_cast<mzkp::groth16::Proof*>(p); }

// the rule of GetJson: write s with NUL and return its length, 0 if the buffer is small. buf = NULL only returns the length
mclSize copyStr(char *buf, mclSize maxBufSize, const std::string& s)
{
	if (buf == 0) return s.size();
	if (maxBufSize <= s.size()) return 0;
	memcpy(buf, s.c_str(), s.size() + 1);
	return s.size();
}

mclSize loadWtns(mclBnFr *z, mclSize maxN, const void *buf, mclSize bufSize)
{
	std::vector<Fr> v;
	if (!mzkp::groth16::loadWitness(v, buf, bufSize)) return 0;
	if (v.size() > maxN) return 0;
	Fr *out = cast(z);
	for (size_t i = 0; i < v.size(); i++) out[i] = v[i];
	return v.size();
}

int setup(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const void *buf, mclSize bufSize)
{
	mzkp::CircomR1CS r1cs;
	if (!r1cs.load(buf, bufSize)) return 0;
	mzkpGroth16Pk *p = new(std::nothrow) mzkpGroth16Pk();
	mzkpGroth16Vk *v = new(std::nothrow) mzkpGroth16Vk();
	bool b = false;
	try {
		b = p && v && mzkp::groth16::setup(p->pk, v->vk, r1cs.shape);
	} catch (...) {
		b = false;
	}
	if (!b) {
		delete p;
		delete v;
		return 0;
	}
	*pk = p;
	*vk = v;
	return 1;
}

} // anonymous

int mzkpGroth16Init(int compiledTimeVar)
{
#if MCL_USE_GRUMPKIN != 0
	return mzkpInit(compiledTimeVar);
#else
	// mclBn_init checks compiledTimeVar (the layout of the C API)
#if MZKP_CURVE == 1
	if (mclBn_init(MCL_BN_SNARK1, compiledTimeVar) != 0) return 0;
#else
	if (mclBn_init(MCL_BLS12_381, compiledTimeVar) != 0) return 0;
	// the same setting as mzkp::init: the serialization and the hash-to-curve of Ethereum
	mclBn_setETHserialization(1);
	if (mclBn_setMapToMode(MCL_MAP_TO_MODE_HASH_TO_CURVE) != 0) return 0;
#endif
	return guard(0, [&]() {
		mzkp::registerMclParallelFor();
		return 1;
	});
#endif
}

mzkpGroth16Pk *mzkpGroth16LoadPkFromZkey(const char *path)
{
	if (path == 0) return 0;
	return create<mzkpGroth16Pk>([&](mzkpGroth16Pk& p) { return p.pk.loadZkey(path); });
}

mzkpGroth16Pk *mzkpGroth16LoadPkFromZkeyBuf(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16Pk>([&](mzkpGroth16Pk& p) { return p.pk.loadZkey(buf, bufSize); });
}

void mzkpGroth16DestroyPk(mzkpGroth16Pk *pk)
{
	delete pk;
}

uint32_t mzkpGroth16GetPkNumWires(const mzkpGroth16Pk *pk)
{
	if (pk == 0) return 0;
	return pk->pk.numVars;
}

uint32_t mzkpGroth16GetPkNumPublicSignals(const mzkpGroth16Pk *pk)
{
	if (pk == 0) return 0;
	return pk->pk.numPublic;
}

uint32_t mzkpGroth16GetPkDomainSize(const mzkpGroth16Pk *pk)
{
	if (pk == 0) return 0;
	return pk->pk.domainSize;
}

mzkpGroth16Vk *mzkpGroth16LoadVkFromZkey(const char *path)
{
	if (path == 0) return 0;
	return create<mzkpGroth16Vk>([&](mzkpGroth16Vk& p) { return p.vk.loadZkey(path); });
}

mzkpGroth16Vk *mzkpGroth16LoadVkFromZkeyBuf(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16Vk>([&](mzkpGroth16Vk& p) { return p.vk.loadZkey(buf, bufSize); });
}

mzkpGroth16Vk *mzkpGroth16CreateVkFromJson(const char *str, mclSize size)
{
	if (str == 0) return 0;
	return create<mzkpGroth16Vk>([&](mzkpGroth16Vk& p) { return p.vk.setJson(std::string_view(str, size)); });
}

mclSize mzkpGroth16GetVkJson(char *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk)
{
	if (vk == 0) return 0;
	return guard<mclSize>(0, [&]() { return copyStr(buf, maxBufSize, vk->vk.getJson()); });
}

void mzkpGroth16DestroyVk(mzkpGroth16Vk *vk)
{
	delete vk;
}

uint32_t mzkpGroth16GetVkNumPublicSignals(const mzkpGroth16Vk *vk)
{
	if (vk == 0) return 0;
	return uint32_t(vk->vk.numPublic());
}

mclSize mzkpGroth16GetVkSerializedByteSize(const mzkpGroth16Vk *vk)
{
	if (vk == 0) return 0;
	return guard<mclSize>(0, [&]() { return vk->vk.getSerializedSize(); });
}

mclSize mzkpGroth16SerializeVk(void *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk)
{
	if (buf == 0 || vk == 0) return 0;
	return guard<mclSize>(0, [&]() { return vk->vk.serialize(buf, maxBufSize); });
}

mzkpGroth16Vk *mzkpGroth16DeserializeVk(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16Vk>([&](mzkpGroth16Vk& p) { return p.vk.deserialize(buf, bufSize); });
}

int mzkpGroth16SetupFromR1cs(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const char *path)
{
	if (pk == 0 || vk == 0 || path == 0) return 0;
	return guard<int>(0, [&]() -> int {
		int ret = 0;
		mzkp::local::withMappedFile(path, [&](const void *buf, size_t size) { ret = setup(pk, vk, buf, size); return ret != 0; });
		return ret;
	});
}

int mzkpGroth16SetupFromR1csBuf(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const void *buf, mclSize bufSize)
{
	if (pk == 0 || vk == 0 || buf == 0) return 0;
	return guard<int>(0, [&]() { return setup(pk, vk, buf, bufSize); });
}

int mzkpGroth16SaveZkey(const char *path, const mzkpGroth16Pk *pk, const mzkpGroth16Vk *vk)
{
	if (path == 0 || pk == 0 || vk == 0) return 0;
	return guard<int>(0, [&]() -> int { return mzkp::groth16::saveZkey(path, pk->pk, vk->vk) ? 1 : 0; });
}

mclSize mzkpGroth16LoadWtns(mclBnFr *z, mclSize maxN, const char *path)
{
	if (z == 0 || path == 0) return 0;
	return guard<mclSize>(0, [&]() -> mclSize {
		mclSize n = 0;
		if (!mzkp::local::withMappedFile(path, [&](const void *buf, size_t size) { n = loadWtns(z, maxN, buf, size); return n != 0; })) return 0;
		return n;
	});
}

mclSize mzkpGroth16LoadWtnsBuf(mclBnFr *z, mclSize maxN, const void *buf, mclSize bufSize)
{
	if (z == 0 || buf == 0) return 0;
	return guard<mclSize>(0, [&]() { return loadWtns(z, maxN, buf, bufSize); });
}

int mzkpGroth16Prove(mzkpGroth16Proof *proof, const mzkpGroth16Pk *pk, const mclBnFr *z, mclSize n)
{
	if (proof == 0 || pk == 0 || z == 0) return 0;
	return guard<int>(0, [&]() {
		mzkp::groth16::Proof p;
		if (!p.prove(pk->pk, cast(z), n)) return 0;
		*cast(proof) = p;
		return 1;
	});
}

int mzkpGroth16Verify(const mzkpGroth16Vk *vk, const mzkpGroth16Proof *proof, const mclBnFr *X, mclSize n)
{
	if (vk == 0 || proof == 0 || (X == 0 && n > 0)) return 0;
	return guard<int>(0, [&]() { return vk->vk.verify(*cast(proof), cast(X), n) ? 1 : 0; });
}

mclSize mzkpGroth16GetProofSerializedByteSize(void)
{
	return mzkp::groth16::Proof::getSerializedSize();
}

mclSize mzkpGroth16SerializeProof(void *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof)
{
	if (buf == 0 || proof == 0) return 0;
	return guard<mclSize>(0, [&]() { return cast(proof)->serialize(buf, maxBufSize); });
}

int mzkpGroth16DeserializeProof(mzkpGroth16Proof *proof, const void *buf, mclSize bufSize)
{
	if (proof == 0 || buf == 0) return 0;
	return guard<int>(0, [&]() -> int {
		mzkp::groth16::Proof p;
		if (!p.deserialize(buf, bufSize)) return 0;
		*cast(proof) = p;
		return 1;
	});
}

mclSize mzkpGroth16GetProofJson(char *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof)
{
	if (proof == 0) return 0;
	return guard<mclSize>(0, [&]() { return copyStr(buf, maxBufSize, cast(proof)->getJson()); });
}

int mzkpGroth16SetProofJson(mzkpGroth16Proof *proof, const char *str, mclSize size)
{
	if (proof == 0 || str == 0) return 0;
	return guard<int>(0, [&]() {
		mzkp::groth16::Proof p;
		if (!p.setJson(std::string_view(str, size))) return 0;
		*cast(proof) = p;
		return 1;
	});
}

mclSize mzkpGroth16GetPublicJson(char *buf, mclSize maxBufSize, const mclBnFr *X, mclSize n)
{
	if (X == 0 && n > 0) return 0;
	return guard<mclSize>(0, [&]() { return copyStr(buf, maxBufSize, mzkp::groth16::getPublicJson(cast(X), n)); });
}

int mzkpGroth16SetPublicJson(mclBnFr *X, mclSize n, const char *str, mclSize size)
{
	if (str == 0 || (X == 0 && n > 0)) return 0;
	return guard<int>(0, [&]() {
		std::vector<Fr> v;
		if (!mzkp::groth16::setPublicJson(v, std::string_view(str, size)) || v.size() != n) return 0;
		Fr *out = cast(X);
		for (size_t i = 0; i < n; i++) out[i] = v[i];
		return 1;
	});
}

mclSize mzkpGroth16GetSolidityCalldata(char *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof, const mclBnFr *X, mclSize n)
{
#if MZKP_CURVE == 1
	if (proof == 0 || (X == 0 && n > 0)) return 0;
	return guard<mclSize>(0, [&]() { return copyStr(buf, maxBufSize, cast(proof)->getSolidityCalldata(cast(X), n)); });
#else
	(void)buf;
	(void)maxBufSize;
	(void)proof;
	(void)X;
	(void)n;
	return 0;
#endif
}

mclSize mzkpGroth16SerializeProofArk(void *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof, int compressed)
{
	if (proof == 0) return 0;
	return guard<mclSize>(0, [&]() { return mzkp::groth16::ark::serialize(buf, maxBufSize, *cast(proof), compressed != 0); });
}

int mzkpGroth16DeserializeProofArk(mzkpGroth16Proof *proof, const void *buf, mclSize bufSize, int compressed)
{
	if (proof == 0 || buf == 0) return 0;
	return guard<int>(0, [&]() { return mzkp::groth16::ark::deserialize(*cast(proof), buf, bufSize, compressed != 0) ? 1 : 0; });
}

mclSize mzkpGroth16SerializeVkArk(void *buf, mclSize maxBufSize, const mzkpGroth16Vk *vk, int compressed)
{
	if (vk == 0) return 0;
	return guard<mclSize>(0, [&]() { return mzkp::groth16::ark::serialize(buf, maxBufSize, vk->vk, compressed != 0); });
}

mzkpGroth16Vk *mzkpGroth16DeserializeVkArk(const void *buf, mclSize bufSize, int compressed)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16Vk>([&](mzkpGroth16Vk& vk) { return mzkp::groth16::ark::deserialize(vk.vk, buf, bufSize, compressed != 0); });
}

mclSize mzkpGroth16SerializePublicArk(void *buf, mclSize maxBufSize, const mclBnFr *X, mclSize n)
{
	if (X == 0 && n > 0) return 0;
	return guard<mclSize>(0, [&]() { return mzkp::groth16::ark::serializePublic(buf, maxBufSize, cast(X), n); });
}

int mzkpGroth16DeserializePublicArk(mclBnFr *X, mclSize n, const void *buf, mclSize bufSize)
{
	if (buf == 0 || (X == 0 && n > 0)) return 0;
	return guard<int>(0, [&]() {
		std::vector<Fr> v;
		if (!mzkp::groth16::ark::deserializePublic(v, buf, bufSize) || v.size() != n) return 0;
		Fr *out = cast(X);
		for (size_t i = 0; i < n; i++) out[i] = v[i];
		return 1;
	});
}
