/*
	C API of Groth16 of mzkp
*/
#include <mzkp/mzkp.hpp>
#include <mzkp/groth16.hpp>
#include <mzkp/groth16.h>
#if MCL_USE_GRUMPKIN != 0
#include <mzkp/mzkp.h>
#endif
#include <new>

typedef mcl::Fr Fr;

struct mzkpGroth16ProvingKey {
	mzkp::Groth16ProvingKey pk;
};

struct mzkpGroth16VerifyingKey {
	mzkp::Groth16VerifyingKey vk;
};

namespace {

static_assert(sizeof(mclBnFr) == sizeof(Fr), "mclBnFr and mcl::Fr must have the same layout");
static_assert(sizeof(mclBnG1) == sizeof(mcl::G1), "mclBnG1 and mcl::G1 must have the same layout");
static_assert(sizeof(mclBnG2) == sizeof(mcl::G2), "mclBnG2 and mcl::G2 must have the same layout");
static_assert(sizeof(mzkpGroth16Proof) == sizeof(mzkp::Groth16Proof), "mzkpGroth16Proof and mzkp::Groth16Proof must have the same layout");

inline const Fr *cast(const mclBnFr *p) { return reinterpret_cast<const Fr*>(p); }
inline Fr *cast(mclBnFr *p) { return reinterpret_cast<Fr*>(p); }
inline const mzkp::Groth16Proof *cast(const mzkpGroth16Proof *p) { return reinterpret_cast<const mzkp::Groth16Proof*>(p); }
inline mzkp::Groth16Proof *cast(mzkpGroth16Proof *p) { return reinterpret_cast<mzkp::Groth16Proof*>(p); }

// call f and return its value, or err if f throws an exception (std::bad_alloc etc.): no exception goes out of the C API
template<class T, class Func>
T guard(T err, const Func& f)
{
#ifndef CYBOZU_DONT_USE_EXCEPTION
	try {
#endif
		return f();
#ifndef CYBOZU_DONT_USE_EXCEPTION
	} catch (...) {
		return err;
	}
#endif
}

// new T and f(*p). delete it and return NULL if f returns false
template<class T, class Func>
T *create(const Func& f)
{
	return guard<T*>(0, [&]() -> T* {
		T *p = new(std::nothrow) T();
		if (p == 0) return 0;
		bool b = false;
#ifndef CYBOZU_DONT_USE_EXCEPTION
		try {
#endif
			b = f(*p);
#ifndef CYBOZU_DONT_USE_EXCEPTION
		} catch (...) {
			b = false;
		}
#endif
		if (!b) {
			delete p;
			return 0;
		}
		return p;
	});
}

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
	if (!mzkp::groth16LoadWitness(v, buf, bufSize)) return 0;
	if (v.size() > maxN) return 0;
	Fr *out = cast(z);
	for (size_t i = 0; i < v.size(); i++) out[i] = v[i];
	return v.size();
}

} // anonymous

int mzkpGroth16Init(int compiledTimeVar)
{
#if MCL_USE_GRUMPKIN != 0
	if (!mzkpInit(compiledTimeVar)) return 0;
#else
	// mclBn_init checks compiledTimeVar (the layout of the C API)
#if MZKP_CURVE == 1
	if (mclBn_init(MCL_BN_SNARK1, compiledTimeVar) != 0) return 0;
#else
	if (mclBn_init(MCL_BLS12_381, compiledTimeVar) != 0) return 0;
#endif
#endif
	mzkp::registerMclParallelFor();
	return 1;
}

mzkpGroth16ProvingKey *mzkpGroth16ProvingKeyLoadZkey(const char *path)
{
	if (path == 0) return 0;
	return create<mzkpGroth16ProvingKey>([&](mzkpGroth16ProvingKey& p) { return p.pk.loadZkey(path); });
}

mzkpGroth16ProvingKey *mzkpGroth16ProvingKeyLoadZkeyBuf(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16ProvingKey>([&](mzkpGroth16ProvingKey& p) { return p.pk.loadZkey(buf, bufSize); });
}

void mzkpGroth16ProvingKeyDestroy(mzkpGroth16ProvingKey *pk)
{
	delete pk;
}

uint32_t mzkpGroth16ProvingKeyGetNumWires(const mzkpGroth16ProvingKey *pk)
{
	return pk->pk.numVars;
}

uint32_t mzkpGroth16ProvingKeyGetNumPublic(const mzkpGroth16ProvingKey *pk)
{
	return pk->pk.numPublic;
}

uint32_t mzkpGroth16ProvingKeyGetDomainSize(const mzkpGroth16ProvingKey *pk)
{
	return pk->pk.domainSize;
}

mzkpGroth16VerifyingKey *mzkpGroth16VerifyingKeyLoadZkey(const char *path)
{
	if (path == 0) return 0;
	return create<mzkpGroth16VerifyingKey>([&](mzkpGroth16VerifyingKey& p) { return p.vk.loadZkey(path); });
}

mzkpGroth16VerifyingKey *mzkpGroth16VerifyingKeyLoadZkeyBuf(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16VerifyingKey>([&](mzkpGroth16VerifyingKey& p) { return p.vk.loadZkey(buf, bufSize); });
}

void mzkpGroth16VerifyingKeyDestroy(mzkpGroth16VerifyingKey *vk)
{
	delete vk;
}

uint32_t mzkpGroth16VerifyingKeyGetNumPublic(const mzkpGroth16VerifyingKey *vk)
{
	return uint32_t(vk->vk.numPublic());
}

mclSize mzkpGroth16VerifyingKeyGetSerializedByteSize(const mzkpGroth16VerifyingKey *vk)
{
	return guard<mclSize>(0, [&]() { return vk->vk.getSerializedSize(); });
}

mclSize mzkpGroth16VerifyingKeySerialize(void *buf, mclSize maxBufSize, const mzkpGroth16VerifyingKey *vk)
{
	if (buf == 0) return 0;
	return guard<mclSize>(0, [&]() { return vk->vk.serialize(buf, maxBufSize); });
}

mzkpGroth16VerifyingKey *mzkpGroth16VerifyingKeyDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpGroth16VerifyingKey>([&](mzkpGroth16VerifyingKey& p) { return p.vk.deserialize(buf, bufSize) != 0; });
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

int mzkpGroth16Prove(mzkpGroth16Proof *proof, const mzkpGroth16ProvingKey *pk, const mclBnFr *z, mclSize n)
{
	return guard<int>(0, [&]() {
		mzkp::Groth16Proof p;
		if (!p.prove(pk->pk, cast(z), n)) return 0;
		*cast(proof) = p;
		return 1;
	});
}

int mzkpGroth16Verify(const mzkpGroth16VerifyingKey *vk, const mzkpGroth16Proof *proof, const mclBnFr *X, mclSize n)
{
	return guard<int>(0, [&]() { return vk->vk.verify(*cast(proof), cast(X), n) ? 1 : 0; });
}

mclSize mzkpGroth16ProofGetSerializedByteSize(void)
{
	return mzkp::Groth16Proof::getSerializedSize();
}

mclSize mzkpGroth16ProofSerialize(void *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof)
{
	if (buf == 0) return 0;
	return guard<mclSize>(0, [&]() { return cast(proof)->serialize(buf, maxBufSize); });
}

mclSize mzkpGroth16ProofDeserialize(mzkpGroth16Proof *proof, const void *buf, mclSize bufSize)
{
	return guard<mclSize>(0, [&]() -> mclSize {
		mzkp::Groth16Proof p;
		const size_t n = p.deserialize(buf, bufSize);
		if (n == 0) return 0;
		*cast(proof) = p;
		return n;
	});
}

mclSize mzkpGroth16ProofGetJson(char *buf, mclSize maxBufSize, const mzkpGroth16Proof *proof)
{
	return guard<mclSize>(0, [&]() { return copyStr(buf, maxBufSize, cast(proof)->getJson()); });
}

int mzkpGroth16ProofSetJson(mzkpGroth16Proof *proof, const char *str, mclSize size)
{
	return guard<int>(0, [&]() {
		mzkp::Groth16Proof p;
		if (!p.setJson(str, size)) return 0;
		*cast(proof) = p;
		return 1;
	});
}

mclSize mzkpGroth16GetPublicJson(char *buf, mclSize maxBufSize, const mclBnFr *X, mclSize n)
{
	return guard<mclSize>(0, [&]() { return copyStr(buf, maxBufSize, mzkp::groth16GetPublicJson(cast(X), n)); });
}

int mzkpGroth16SetPublicJson(mclBnFr *X, mclSize n, const char *str, mclSize size)
{
	return guard<int>(0, [&]() {
		std::vector<Fr> v;
		if (!mzkp::groth16SetPublicJson(v, str, size) || v.size() != n) return 0;
		Fr *out = cast(X);
		for (size_t i = 0; i < n; i++) out[i] = v[i];
		return 1;
	});
}
