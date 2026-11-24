/*
	C API of mnova
*/
#include <mnova/mnova.hpp>
#include <mnova/step_r1cs.hpp>
#include <mnova/mnova.h>
#include <new>

typedef mcl::Fr Fr;

struct mnovaStepCircuit {
	mnova::R1CSStepCircuit<Fr> c;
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

struct mnovaPublicParams {
	mnova::PublicParams pp;
	int kind;
	mnova::CompressedSNARK::ProverKey pk;
	mnova::CompressedSNARK::VerifierKey vk;
	mnova::CompressedSNARKKZGc2::ProverKey pkKZG;
	mnova::CompressedSNARKKZGc2::VerifierKey vkKZG;
	mnova::CompressedSNARKPPc2::ProverKey pkPP;
	mnova::CompressedSNARKPPc2::VerifierKey vkPP;
	mnova::CompressedSNARKKZGc1::ProverKey pkKZGc1;
	mnova::CompressedSNARKKZGc1::VerifierKey vkKZGc1;
	mnova::CompressedSNARKPPc1::ProverKey pkPPc1;
	mnova::CompressedSNARKPPc1::VerifierKey vkPPc1;
	mnovaPublicParams() : kind(KIND_IPA) {}
	bool setupKeys(bool preprocessing)
	{
		if (pp.isKZG()) {
			// HyperKZGc1 is the default. The parameters without tau^2 H, tau^3 H (serialized by the old versions) support only HyperKZGc2.
			if (preprocessing) {
				kind = KIND_PPC1;
				if (mnova::CompressedSNARKPPc1::setup(pkPPc1, vkPPc1, pp)) return true;
				kind = KIND_PP;
				return mnova::CompressedSNARKPPc2::setup(pkPP, vkPP, pp);
			}
			kind = KIND_KZGC1;
			if (mnova::CompressedSNARKKZGc1::setup(pkKZGc1, vkKZGc1, pp)) return true;
			kind = KIND_KZG;
			return mnova::CompressedSNARKKZGc2::setup(pkKZG, vkKZG, pp);
		}
		kind = KIND_IPA;
		return mnova::CompressedSNARK::setup(pk, vk, pp);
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
			b = mnova::CompressedSNARKKZGc1::convertKeys(pkKZGc1, vkKZGc1, pkKZG, vkKZG, pp);
			next = KIND_KZGC1;
			break;
		case KIND_KZGC1:
			b = mnova::CompressedSNARKKZGc2::convertKeys(pkKZG, vkKZG, pkKZGc1, vkKZGc1, pp);
			next = KIND_KZG;
			break;
		case KIND_PP:
			b = mnova::CompressedSNARKPPc1::convertKeys(pkPPc1, vkPPc1, pkPP, vkPP, pp);
			next = KIND_PPC1;
			break;
		case KIND_PPC1:
			b = mnova::CompressedSNARKPPc2::convertKeys(pkPP, vkPP, pkPPc1, vkPPc1, pp);
			next = KIND_PP;
			break;
		default:
			break;
		}
		if (b) kind = next;
		return b;
	}
};

struct mnovaCompressedSNARK {
	int kind;
	mnova::CompressedSNARK c;
	mnova::CompressedSNARKKZGc2 cKZG;
	mnova::CompressedSNARKPPc2 cPP;
	mnova::CompressedSNARKKZGc1 cKZGc1;
	mnova::CompressedSNARKPPc1 cPPc1;
	mnovaCompressedSNARK() : kind(KIND_IPA) {}
};

struct mnovaRecursiveSNARK {
	mnova::RecursiveSNARK s;
};

namespace {

static_assert(sizeof(mclBnFr) == sizeof(Fr), "mclBnFr and mcl::Fr must have the same layout");

inline const Fr *cast(const mclBnFr *p) { return reinterpret_cast<const Fr*>(p); }
inline Fr *cast(mclBnFr *p) { return reinterpret_cast<Fr*>(p); }

// the witness callback of R1CSStepCircuit calls the C callback
bool witnessBridge(Fr *W, const Fr *zIn, void *userData)
{
	const mnovaStepCircuit *c = reinterpret_cast<const mnovaStepCircuit*>(userData);
	if (c->witnessC == 0) return true;
	return c->witnessC(reinterpret_cast<mclBnFr*>(W), reinterpret_cast<const mclBnFr*>(zIn), c->userDataC) != 0;
}

} // anonymous

int mnovaInit(int compiledTimeVar)
{
	// mclBn_init checks compiledTimeVar (the layout of the C API)
#if MCL_USE_GRUMPKIN == 1
	if (mclBn_init(MCL_BN_SNARK1, compiledTimeVar) != 0) return 0;
#else
	if (mclBn_init(MCL_BN382, compiledTimeVar) != 0) return 0;
#endif
	bool b;
	mcl::initGrumpkin(&b);
	if (!b) return 0;
	return mnova::initPoseidon() ? 1 : 0;
}

void mnovaSetNumThreads(uint32_t n)
{
	mnova::setNumThreads(n);
}

void mnovaFreeBuffers(void)
{
	mnova::freeBuffers();
}

mnovaStepCircuit *mnovaStepCircuitCreate(const mnovaStepCircuitR1CS *c)
{
	if (c == 0 || c->arity == 0) return 0;
	mnovaStepCircuit *p = new(std::nothrow) mnovaStepCircuit();
	if (p == 0) return 0;
	p->witnessC = c->witness;
	p->userDataC = c->userData;
	bool b = p->c.set(c->numCons, c->numVars, c->arity,
		c->Arow, c->Acol, cast(c->Aval), c->Annz,
		c->Brow, c->Bcol, cast(c->Bval), c->Bnnz,
		c->Crow, c->Ccol, cast(c->Cval), c->Cnnz,
		c->zInIdx, c->zOutIdx, witnessBridge, p);
	if (!b) {
		delete p;
		return 0;
	}
	return p;
}

void mnovaStepCircuitDestroy(mnovaStepCircuit *c)
{
	delete c;
}

uint32_t mnovaStepCircuitGetArity(const mnovaStepCircuit *c)
{
	return uint32_t(c->c.arity());
}

mnovaPublicParams *mnovaPublicParamsCreate(const mnovaStepCircuit *c)
{
	if (c == 0) return 0;
	mnovaPublicParams *p = new(std::nothrow) mnovaPublicParams();
	if (p == 0) return 0;
	if (!p->pp.setup(c->c) || !p->setupKeys(false)) {
		delete p;
		return 0;
	}
	return p;
}

mnovaPublicParams *mnovaPublicParamsCreateKZGEx(const mnovaStepCircuit *c, const char *ptauFile, int preprocessing)
{
	if (c == 0) return 0;
	mnovaPublicParams *p = new(std::nothrow) mnovaPublicParams();
	if (p == 0) return 0;
	// the size of the primary key is known after the first setup
	if (!p->pp.setup(c->c)) {
		delete p;
		return 0;
	}
	const size_t n = preprocessing ? p->pp.primaryKeySizeForPreprocessing() : p->pp.ck1.size();
	mnova::KZGSRS srs;
	bool b;
	if (ptauFile) {
		b = srs.loadPtau(ptauFile, n);
	} else {
		srs.setupInsecure(n);
		b = true;
	}
	if (!b || !p->pp.setupKZG(c->c, srs, preprocessing != 0) || !p->setupKeys(preprocessing != 0)) {
		delete p;
		return 0;
	}
	return p;
}

mnovaPublicParams *mnovaPublicParamsCreateKZG(const mnovaStepCircuit *c, const char *ptauFile)
{
	return mnovaPublicParamsCreateKZGEx(c, ptauFile, 0);
}

int mnovaPublicParamsSetKZGOpening(mnovaPublicParams *pp, int numCommitments)
{
	if (pp == 0) return 0;
	return pp->setOpening(numCommitments) ? 1 : 0;
}

int mnovaPublicParamsGetKZGOpening(const mnovaPublicParams *pp)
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

int mnovaPublicParamsIsKZG(const mnovaPublicParams *pp)
{
	return pp->pp.isKZG() ? 1 : 0;
}

int mnovaPublicParamsIsPreprocessing(const mnovaPublicParams *pp)
{
	return (pp->kind == KIND_PP || pp->kind == KIND_PPC1) ? 1 : 0;
}

void mnovaPublicParamsDestroy(mnovaPublicParams *pp)
{
	delete pp;
}

uint32_t mnovaPublicParamsGetArity(const mnovaPublicParams *pp)
{
	return uint32_t(pp->pp.arity);
}

uint32_t mnovaPublicParamsGetNumCons(const mnovaPublicParams *pp, int primary)
{
	return primary ? pp->pp.shape1.numCons : pp->pp.shape2.numCons;
}

uint32_t mnovaPublicParamsGetNumVars(const mnovaPublicParams *pp, int primary)
{
	return primary ? pp->pp.shape1.numVars : pp->pp.shape2.numVars;
}

void mnovaPublicParamsGetDigest(mclBnFr *digest, const mnovaPublicParams *pp)
{
	*cast(digest) = pp->pp.digest1;
}

mclSize mnovaPublicParamsGetSerializedByteSize(const mnovaPublicParams *pp)
{
	return pp->pp.getSerializedByteSize();
}

mclSize mnovaPublicParamsSerialize(void *buf, mclSize maxBufSize, const mnovaPublicParams *pp)
{
	if (buf == 0 || pp == 0) return 0;
	return pp->pp.serialize(buf, maxBufSize);
}

mnovaPublicParams *mnovaPublicParamsDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	mnovaPublicParams *p = new(std::nothrow) mnovaPublicParams();
	if (p == 0) return 0;
	if (p->pp.deserialize(buf, bufSize) == 0) {
		delete p;
		return 0;
	}
	// a KZG key with sparkSize generators is a preprocessing one
	const bool preprocessing = p->pp.isKZG() && p->pp.ck1.size() >= p->pp.primaryKeySizeForPreprocessing() && p->pp.ck1.size() > mnova::local::nextPow2(std::max(p->pp.shape1.numVars, p->pp.shape1.numCons));
	if (!p->setupKeys(preprocessing)) {
		delete p;
		return 0;
	}
	return p;
}

mnovaRecursiveSNARK *mnovaRecursiveSNARKCreate(const mnovaPublicParams *pp, const mnovaStepCircuit *c, const mclBnFr *z0)
{
	if (pp == 0 || c == 0 || z0 == 0) return 0;
	mnovaRecursiveSNARK *p = new(std::nothrow) mnovaRecursiveSNARK();
	if (p == 0) return 0;
	std::vector<Fr> z(cast(z0), cast(z0) + pp->pp.arity);
	if (!p->s.init(pp->pp, c->c, z)) {
		delete p;
		return 0;
	}
	return p;
}

void mnovaRecursiveSNARKDestroy(mnovaRecursiveSNARK *s)
{
	delete s;
}

int mnovaProveStep(mnovaRecursiveSNARK *s, const mnovaPublicParams *pp, const mnovaStepCircuit *c)
{
	if (s == 0 || pp == 0 || c == 0) return 0;
	return s->s.proveStep(pp->pp, c->c) ? 1 : 0;
}

int mnovaVerify(mclBnFr *zOut, const mnovaRecursiveSNARK *s, const mnovaPublicParams *pp, uint64_t numSteps, const mclBnFr *z0)
{
	if (zOut == 0 || s == 0 || pp == 0 || z0 == 0) return 0;
	std::vector<Fr> z(cast(z0), cast(z0) + pp->pp.arity);
	std::vector<Fr> out;
	if (!s->s.verify(out, pp->pp, numSteps, z)) return 0;
	for (size_t k = 0; k < out.size(); k++) cast(zOut)[k] = out[k];
	return 1;
}

uint64_t mnovaGetNumSteps(const mnovaRecursiveSNARK *s)
{
	return s->s.numSteps();
}

void mnovaGetOutputs(mclBnFr *zi, const mnovaRecursiveSNARK *s)
{
	for (size_t k = 0; k < s->s.zi.size(); k++) cast(zi)[k] = s->s.zi[k];
}

mclSize mnovaRecursiveSNARKGetSerializedByteSize(const mnovaRecursiveSNARK *s)
{
	return s->s.getSerializedByteSize();
}

mclSize mnovaRecursiveSNARKSerialize(void *buf, mclSize maxBufSize, const mnovaRecursiveSNARK *s)
{
	if (buf == 0 || s == 0) return 0;
	return s->s.serialize(buf, maxBufSize);
}

mnovaRecursiveSNARK *mnovaRecursiveSNARKDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0) return 0;
	mnovaRecursiveSNARK *p = new(std::nothrow) mnovaRecursiveSNARK();
	if (p == 0) return 0;
	if (p->s.deserialize(buf, bufSize) == 0) {
		delete p;
		return 0;
	}
	return p;
}

mnovaCompressedSNARK *mnovaCompressedSNARKProve(const mnovaPublicParams *pp, const mnovaRecursiveSNARK *s)
{
	if (pp == 0 || s == 0) return 0;
	mnovaCompressedSNARK *p = new(std::nothrow) mnovaCompressedSNARK();
	if (p == 0) return 0;
	p->kind = pp->kind;
	bool b = false;
	switch (p->kind) {
	case KIND_IPA: b = p->c.prove(pp->pp, pp->pk, s->s); break;
	case KIND_KZG: b = p->cKZG.prove(pp->pp, pp->pkKZG, s->s); break;
	case KIND_PP: b = p->cPP.prove(pp->pp, pp->pkPP, s->s); break;
	case KIND_KZGC1: b = p->cKZGc1.prove(pp->pp, pp->pkKZGc1, s->s); break;
	case KIND_PPC1: b = p->cPPc1.prove(pp->pp, pp->pkPPc1, s->s); break;
	default: break;
	}
	if (!b) {
		delete p;
		return 0;
	}
	return p;
}

void mnovaCompressedSNARKDestroy(mnovaCompressedSNARK *c)
{
	delete c;
}

int mnovaCompressedSNARKVerify(mclBnFr *zOut, const mnovaCompressedSNARK *c, const mnovaPublicParams *pp, uint64_t numSteps, const mclBnFr *z0)
{
	if (zOut == 0 || c == 0 || pp == 0 || z0 == 0) return 0;
	if (c->kind != pp->kind) return 0;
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
}

// the serialized form is one byte of the kind (KIND_*) followed by the proof
mclSize mnovaCompressedSNARKGetSerializedByteSize(const mnovaCompressedSNARK *c)
{
	switch (c->kind) {
	case KIND_IPA: return 1 + c->c.getSerializedByteSize();
	case KIND_KZG: return 1 + c->cKZG.getSerializedByteSize();
	case KIND_PP: return 1 + c->cPP.getSerializedByteSize();
	case KIND_KZGC1: return 1 + c->cKZGc1.getSerializedByteSize();
	case KIND_PPC1: return 1 + c->cPPc1.getSerializedByteSize();
	default: return 0;
	}
}

mclSize mnovaCompressedSNARKSerialize(void *buf, mclSize maxBufSize, const mnovaCompressedSNARK *c)
{
	if (buf == 0 || c == 0 || maxBufSize == 0) return 0;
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
}

mnovaCompressedSNARK *mnovaCompressedSNARKDeserialize(const void *buf, mclSize bufSize)
{
	if (buf == 0 || bufSize == 0) return 0;
	const uint8_t *q = static_cast<const uint8_t*>(buf);
	if (q[0] >= KIND_NUM) return 0;
	mnovaCompressedSNARK *p = new(std::nothrow) mnovaCompressedSNARK();
	if (p == 0) return 0;
	p->kind = q[0];
	mclSize n = 0;
	switch (p->kind) {
	case KIND_IPA: n = p->c.deserialize(q + 1, bufSize - 1); break;
	case KIND_KZG: n = p->cKZG.deserialize(q + 1, bufSize - 1); break;
	case KIND_PP: n = p->cPP.deserialize(q + 1, bufSize - 1); break;
	case KIND_KZGC1: n = p->cKZGc1.deserialize(q + 1, bufSize - 1); break;
	case KIND_PPC1: n = p->cPPc1.deserialize(q + 1, bufSize - 1); break;
	default: break;
	}
	if (n == 0) {
		delete p;
		return 0;
	}
	return p;
}
