/*
	C API of mzkp
*/
#include <mzkp/mzkp.hpp>
#include <mzkp/step_r1cs.hpp>
#include <mzkp/mzkp.h>
#include "capi_util.hpp"

using mzkp::capi::guard;
using mzkp::capi::create;

typedef mcl::Fr Fr;

struct mzkpStepCircuit {
	mzkp::R1CSStepCircuit<Fr> c;
	int (*witnessC)(mclBnFr *W, const mclBnFr *zIn, void *userData);
	void *userDataC;
};

/*
	kind of the compressed SNARK : 0 = IPA, 1 = HyperKZGc2 (the opening by two commitments), 2 = preprocessing + HyperKZGc2,
	3 = HyperKZGc1 (the opening by one commitment, the default of the KZG parameters), 4 = preprocessing + HyperKZGc1
*/
enum {
	KIND_IPA = 0,
	KIND_KZG = 1,
	KIND_PP = 2,
	KIND_KZGC1 = 3,
	KIND_PPC1 = 4,
	KIND_NUM
};

struct mzkpPublicParams {
	mzkp::PublicParams pp;
	int kind;
	mzkp::CompressedSNARK::ProverKey pk;
	mzkp::CompressedSNARK::VerifierKey vk;
	mzkp::CompressedSNARKKZGc2::ProverKey pkKZG;
	mzkp::CompressedSNARKKZGc2::VerifierKey vkKZG;
	mzkp::CompressedSNARKPPc2::ProverKey pkPP;
	mzkp::CompressedSNARKPPc2::VerifierKey vkPP;
	mzkp::CompressedSNARKKZGc1::ProverKey pkKZGc1;
	mzkp::CompressedSNARKKZGc1::VerifierKey vkKZGc1;
	mzkp::CompressedSNARKPPc1::ProverKey pkPPc1;
	mzkp::CompressedSNARKPPc1::VerifierKey vkPPc1;
	mzkpPublicParams() : kind(KIND_IPA) {}
	bool setupKeys(bool preprocessing)
	{
		if (pp.isKZG()) {
			// HyperKZGc1 is the default. The parameters without tau^2 H, tau^3 H (serialized by the old versions) support only HyperKZGc2.
			if (preprocessing) {
				kind = KIND_PPC1;
				if (mzkp::CompressedSNARKPPc1::setup(pkPPc1, vkPPc1, pp)) return true;
				kind = KIND_PP;
				return mzkp::CompressedSNARKPPc2::setup(pkPP, vkPP, pp);
			}
			kind = KIND_KZGC1;
			if (mzkp::CompressedSNARKKZGc1::setup(pkKZGc1, vkKZGc1, pp)) return true;
			kind = KIND_KZG;
			return mzkp::CompressedSNARKKZGc2::setup(pkKZG, vkKZG, pp);
		}
		kind = KIND_IPA;
		return mzkp::CompressedSNARK::setup(pk, vk, pp);
	}
	/*
		switch the opening of HyperKZG (num = 1 or 2 commitments)
		The keys are the same except the part of HyperKZG, so they are moved and only the HyperKZG part is set up.
	*/
	bool setOpening(int num)
	{
		if (num != 1 && num != 2) return false;
		const int cur = (kind == KIND_KZGC1 || kind == KIND_PPC1) ? 1 : 2;
		if (kind == KIND_IPA) return false;
		if (num == cur) return true;
		bool b = false;
		int next = kind;
		switch (kind) {
		case KIND_KZG:
			b = mzkp::CompressedSNARKKZGc1::convertKeys(pkKZGc1, vkKZGc1, pkKZG, vkKZG, pp);
			next = KIND_KZGC1;
			break;
		case KIND_KZGC1:
			b = mzkp::CompressedSNARKKZGc2::convertKeys(pkKZG, vkKZG, pkKZGc1, vkKZGc1, pp);
			next = KIND_KZG;
			break;
		case KIND_PP:
			b = mzkp::CompressedSNARKPPc1::convertKeys(pkPPc1, vkPPc1, pkPP, vkPP, pp);
			next = KIND_PPC1;
			break;
		case KIND_PPC1:
			b = mzkp::CompressedSNARKPPc2::convertKeys(pkPP, vkPP, pkPPc1, vkPPc1, pp);
			next = KIND_PP;
			break;
		default:
			break;
		}
		if (b) kind = next;
		return b;
	}
};

struct mzkpCompressedSNARK {
	int kind;
	mzkp::CompressedSNARK c;
	mzkp::CompressedSNARKKZGc2 cKZG;
	mzkp::CompressedSNARKPPc2 cPP;
	mzkp::CompressedSNARKKZGc1 cKZGc1;
	mzkp::CompressedSNARKPPc1 cPPc1;
	mzkpCompressedSNARK() : kind(KIND_IPA) {}
};

struct mzkpRecursiveSNARK {
	mzkp::RecursiveSNARK s;
};

namespace {

static_assert(sizeof(mclBnFr) == sizeof(Fr), "mclBnFr and mcl::Fr must have the same layout");

inline const Fr *cast(const mclBnFr *p) { return reinterpret_cast<const Fr*>(p); }
inline Fr *cast(mclBnFr *p) { return reinterpret_cast<Fr*>(p); }

// the witness callback of R1CSStepCircuit calls the C callback
bool witnessBridge(Fr *W, const Fr *zIn, void *userData)
{
	const mzkpStepCircuit *c = reinterpret_cast<const mzkpStepCircuit*>(userData);
	if (c->witnessC == 0) return true;
	return c->witnessC(reinterpret_cast<mclBnFr*>(W), reinterpret_cast<const mclBnFr*>(zIn), c->userDataC) != 0;
}

} // anonymous

int mzkpInit(int compiledTimeVar)
{
	// mclBn_init checks compiledTimeVar (the layout of the C API)
#if MCL_USE_GRUMPKIN == 1
	if (mclBn_init(MCL_BN_SNARK1, compiledTimeVar) != 0) return 0;
#else
	if (mclBn_init(MCL_BN382, compiledTimeVar) != 0) return 0;
#endif
	return guard(0, [&]() {
		bool b;
		mcl::initGrumpkin(&b);
		if (!b) return 0;
		mzkp::registerMclParallelFor();
		return mzkp::initPoseidon() ? 1 : 0;
	});
}

mzkpStepCircuit *mzkpStepCircuitCreate(const mzkpStepCircuitR1CS *c)
{
	if (c == 0 || c->arity == 0 || c->zInIdx == 0 || c->zOutIdx == 0) return 0;
	return create<mzkpStepCircuit>([&](mzkpStepCircuit& t) {
		t.witnessC = c->witness;
		t.userDataC = c->userData;
		return t.c.set(c->numCons, c->numVars, c->arity,
			c->Arow, c->Acol, cast(c->Aval), c->Annz,
			c->Brow, c->Bcol, cast(c->Bval), c->Bnnz,
			c->Crow, c->Ccol, cast(c->Cval), c->Cnnz,
			c->zInIdx, c->zOutIdx, witnessBridge, &t);
	});
}

void mzkpStepCircuitDestroy(mzkpStepCircuit *c)
{
	delete c;
}

uint32_t mzkpStepCircuitGetArity(const mzkpStepCircuit *c)
{
	if (c == 0) return 0;
	return uint32_t(c->c.arity());
}

mzkpPublicParams *mzkpPublicParamsCreate(const mzkpStepCircuit *c)
{
	if (c == 0) return 0;
	return create<mzkpPublicParams>([&](mzkpPublicParams& t) {
		return t.pp.setup(c->c) && t.setupKeys(false);
	});
}

mzkpPublicParams *mzkpPublicParamsCreateKZGEx(const mzkpStepCircuit *c, const char *ptauFile, int preprocessing)
{
	if (c == 0) return 0;
	return create<mzkpPublicParams>([&](mzkpPublicParams& t) {
		// the size of the primary key is known after the first setup
		if (!t.pp.setup(c->c)) return false;
		const size_t n = preprocessing ? t.pp.primaryKeySizeForPreprocessing() : t.pp.ck1.size();
		mzkp::KZGSRS srs;
		if (ptauFile) {
			if (!srs.loadPtau(ptauFile, n)) return false;
		} else {
			srs.setupInsecure(n);
		}
		return t.pp.setupKZG(c->c, srs, preprocessing != 0) && t.setupKeys(preprocessing != 0);
	});
}

mzkpPublicParams *mzkpPublicParamsCreateKZG(const mzkpStepCircuit *c, const char *ptauFile)
{
	return mzkpPublicParamsCreateKZGEx(c, ptauFile, 0);
}

int mzkpPublicParamsSetKZGOpening(mzkpPublicParams *pp, int numCommitments)
{
	if (pp == 0) return 0;
	return guard(0, [&]() { return pp->setOpening(numCommitments) ? 1 : 0; });
}

int mzkpPublicParamsGetKZGOpening(const mzkpPublicParams *pp)
{
	if (pp == 0) return 0;
	switch (pp->kind) {
	case KIND_KZG:
	case KIND_PP:
		return 2;
	case KIND_KZGC1:
	case KIND_PPC1:
		return 1;
	default:
		return 0;
	}
}

int mzkpPublicParamsIsKZG(const mzkpPublicParams *pp)
{
	if (pp == 0) return 0;
	return pp->pp.isKZG() ? 1 : 0;
}

int mzkpPublicParamsIsPreprocessing(const mzkpPublicParams *pp)
{
	if (pp == 0) return 0;
	return (pp->kind == KIND_PP || pp->kind == KIND_PPC1) ? 1 : 0;
}

void mzkpPublicParamsDestroy(mzkpPublicParams *pp)
{
	delete pp;
}

uint32_t mzkpPublicParamsGetArity(const mzkpPublicParams *pp)
{
	if (pp == 0) return 0;
	return uint32_t(pp->pp.arity);
}

uint32_t mzkpPublicParamsGetNumCons(const mzkpPublicParams *pp, int primary)
{
	if (pp == 0) return 0;
	return primary ? pp->pp.shape1.numCons : pp->pp.shape2.numCons;
}

uint32_t mzkpPublicParamsGetNumVars(const mzkpPublicParams *pp, int primary)
{
	if (pp == 0) return 0;
	return primary ? pp->pp.shape1.numVars : pp->pp.shape2.numVars;
}

void mzkpPublicParamsGetDigest(mclBnFr *digest, const mzkpPublicParams *pp)
{
	if (digest == 0 || pp == 0) return;
	*cast(digest) = pp->pp.digest1;
}

mclSize mzkpPublicParamsGetSerializedByteSize(const mzkpPublicParams *pp)
{
	if (pp == 0) return 0;
	return guard<mclSize>(0, [&]() { return pp->pp.getSerializedByteSize(); });
}

mclSize mzkpPublicParamsSerialize(void *buf, mclSize maxBufSize, const mzkpPublicParams *pp)
{
	if (buf == 0 || pp == 0) return 0;
	return guard<mclSize>(0, [&]() { return pp->pp.serialize(buf, maxBufSize); });
}

mzkpPublicParams *mzkpPublicParamsDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpPublicParams>([&](mzkpPublicParams& t) {
		if (!t.pp.deserialize(buf, bufSize)) return false;
		// a KZG key with sparkSize generators is a preprocessing one
		const bool preprocessing = t.pp.isKZG() && t.pp.ck1.size() >= t.pp.primaryKeySizeForPreprocessing() && t.pp.ck1.size() > mzkp::local::nextPow2((std::max)(t.pp.shape1.numVars, t.pp.shape1.numCons));
		return t.setupKeys(preprocessing);
	});
}

mzkpRecursiveSNARK *mzkpRecursiveSNARKCreate(const mzkpPublicParams *pp, const mzkpStepCircuit *c, const mclBnFr *z0)
{
	if (pp == 0 || c == 0 || z0 == 0) return 0;
	return create<mzkpRecursiveSNARK>([&](mzkpRecursiveSNARK& t) {
		std::vector<Fr> z(cast(z0), cast(z0) + pp->pp.arity);
		return t.s.init(pp->pp, c->c, z);
	});
}

void mzkpRecursiveSNARKDestroy(mzkpRecursiveSNARK *s)
{
	delete s;
}

int mzkpProveStep(mzkpRecursiveSNARK *s, const mzkpPublicParams *pp, const mzkpStepCircuit *c)
{
	if (s == 0 || pp == 0 || c == 0) return 0;
	// an exception of the witness callback of the user is also caught
	return guard(0, [&]() { return s->s.proveStep(pp->pp, c->c) ? 1 : 0; });
}

int mzkpVerify(mclBnFr *zOut, const mzkpRecursiveSNARK *s, const mzkpPublicParams *pp, uint64_t numSteps, const mclBnFr *z0)
{
	if (zOut == 0 || s == 0 || pp == 0 || z0 == 0) return 0;
	return guard(0, [&]() {
		std::vector<Fr> z(cast(z0), cast(z0) + pp->pp.arity);
		std::vector<Fr> out;
		if (!s->s.verify(out, pp->pp, numSteps, z)) return 0;
		for (size_t k = 0; k < out.size(); k++) cast(zOut)[k] = out[k];
		return 1;
	});
}

uint64_t mzkpGetNumSteps(const mzkpRecursiveSNARK *s)
{
	if (s == 0) return 0;
	return s->s.numSteps();
}

uint32_t mzkpRecursiveSNARKGetArity(const mzkpRecursiveSNARK *s)
{
	if (s == 0) return 0;
	return uint32_t(s->s.zi.size());
}

void mzkpGetOutputs(mclBnFr *zi, const mzkpRecursiveSNARK *s)
{
	if (zi == 0 || s == 0) return;
	for (size_t k = 0; k < s->s.zi.size(); k++) cast(zi)[k] = s->s.zi[k];
}

mclSize mzkpRecursiveSNARKGetSerializedByteSize(const mzkpRecursiveSNARK *s)
{
	if (s == 0) return 0;
	return guard<mclSize>(0, [&]() { return s->s.getSerializedByteSize(); });
}

mclSize mzkpRecursiveSNARKSerialize(void *buf, mclSize maxBufSize, const mzkpRecursiveSNARK *s)
{
	if (buf == 0 || s == 0) return 0;
	return guard<mclSize>(0, [&]() { return s->s.serialize(buf, maxBufSize); });
}

mzkpRecursiveSNARK *mzkpRecursiveSNARKDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	return create<mzkpRecursiveSNARK>([&](mzkpRecursiveSNARK& t) {
		return t.s.deserialize(buf, bufSize);
	});
}

mzkpCompressedSNARK *mzkpCompressedSNARKProve(const mzkpPublicParams *pp, const mzkpRecursiveSNARK *s)
{
	if (pp == 0 || s == 0) return 0;
	return create<mzkpCompressedSNARK>([&](mzkpCompressedSNARK& t) {
		t.kind = pp->kind;
		switch (t.kind) {
		case KIND_IPA: return t.c.prove(pp->pp, pp->pk, s->s);
		case KIND_KZG: return t.cKZG.prove(pp->pp, pp->pkKZG, s->s);
		case KIND_PP: return t.cPP.prove(pp->pp, pp->pkPP, s->s);
		case KIND_KZGC1: return t.cKZGc1.prove(pp->pp, pp->pkKZGc1, s->s);
		case KIND_PPC1: return t.cPPc1.prove(pp->pp, pp->pkPPc1, s->s);
		default: return false;
		}
	});
}

void mzkpCompressedSNARKDestroy(mzkpCompressedSNARK *c)
{
	delete c;
}

int mzkpCompressedSNARKVerify(mclBnFr *zOut, const mzkpCompressedSNARK *c, const mzkpPublicParams *pp, uint64_t numSteps, const mclBnFr *z0)
{
	if (zOut == 0 || c == 0 || pp == 0 || z0 == 0) return 0;
	if (c->kind != pp->kind) return 0;
	return guard(0, [&]() {
		std::vector<Fr> z(cast(z0), cast(z0) + pp->pp.arity);
		std::vector<Fr> out;
		bool b = false;
		switch (c->kind) {
		case KIND_IPA: b = c->c.verify(out, pp->vk, pp->pp, numSteps, z); break;
		case KIND_KZG: b = c->cKZG.verify(out, pp->vkKZG, pp->pp, numSteps, z); break;
		case KIND_PP: b = c->cPP.verify(out, pp->vkPP, pp->pp, numSteps, z); break;
		case KIND_KZGC1: b = c->cKZGc1.verify(out, pp->vkKZGc1, pp->pp, numSteps, z); break;
		case KIND_PPC1: b = c->cPPc1.verify(out, pp->vkPPc1, pp->pp, numSteps, z); break;
		default: break;
		}
		if (!b) return 0;
		for (size_t k = 0; k < out.size(); k++) cast(zOut)[k] = out[k];
		return 1;
	});
}

// the serialized form is one byte of the kind (KIND_*) followed by the proof
mclSize mzkpCompressedSNARKGetSerializedByteSize(const mzkpCompressedSNARK *c)
{
	if (c == 0) return 0;
	return guard<mclSize>(0, [&]() -> mclSize {
		switch (c->kind) {
		case KIND_IPA: return 1 + c->c.getSerializedByteSize();
		case KIND_KZG: return 1 + c->cKZG.getSerializedByteSize();
		case KIND_PP: return 1 + c->cPP.getSerializedByteSize();
		case KIND_KZGC1: return 1 + c->cKZGc1.getSerializedByteSize();
		case KIND_PPC1: return 1 + c->cPPc1.getSerializedByteSize();
		default: return 0;
		}
	});
}

mclSize mzkpCompressedSNARKSerialize(void *buf, mclSize maxBufSize, const mzkpCompressedSNARK *c)
{
	if (buf == 0 || c == 0 || maxBufSize == 0) return 0;
	return guard<mclSize>(0, [&]() -> mclSize {
		uint8_t *p = static_cast<uint8_t*>(buf);
		p[0] = uint8_t(c->kind);
		mclSize n = 0;
		switch (c->kind) {
		case KIND_IPA: n = c->c.serialize(p + 1, maxBufSize - 1); break;
		case KIND_KZG: n = c->cKZG.serialize(p + 1, maxBufSize - 1); break;
		case KIND_PP: n = c->cPP.serialize(p + 1, maxBufSize - 1); break;
		case KIND_KZGC1: n = c->cKZGc1.serialize(p + 1, maxBufSize - 1); break;
		case KIND_PPC1: n = c->cPPc1.serialize(p + 1, maxBufSize - 1); break;
		default: break;
		}
		return n == 0 ? 0 : n + 1;
	});
}

mzkpCompressedSNARK *mzkpCompressedSNARKDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0 || bufSize == 0) return 0;
	const uint8_t *q = static_cast<const uint8_t*>(buf);
	if (q[0] >= KIND_NUM) return 0;
	return create<mzkpCompressedSNARK>([&](mzkpCompressedSNARK& t) {
		t.kind = q[0];
		switch (t.kind) {
		case KIND_IPA: return t.c.deserialize(q + 1, bufSize - 1);
		case KIND_KZG: return t.cKZG.deserialize(q + 1, bufSize - 1);
		case KIND_PP: return t.cPP.deserialize(q + 1, bufSize - 1);
		case KIND_KZGC1: return t.cKZGc1.deserialize(q + 1, bufSize - 1);
		case KIND_PPC1: return t.cPPc1.deserialize(q + 1, bufSize - 1);
		default: return false;
		}
	});
}
