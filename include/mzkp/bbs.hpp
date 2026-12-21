#pragma once
/**
	@file
	@brief the blind issuance of the BBS signature for the commitment of HiddenInputSNARK (BLS12-381 only)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	This is a thin layer on mcl/bbs.h (draft-irtf-cfrg-bbs-signatures, the ciphersuite BLS12-381-SHA-256).
	libmzkp384_256.a contains it (src/bbs.cpp of mcl). The other curves are not supported.

	The messages of a signature are (m[0], ..., m[L-1], s): L messages of the application and the blinding factor s of the holder,
	which is the last message of BBS and is never disclosed. The header of BBS is not used.
	the parameters: H_j = the generator of BBS for m[j] (j < L) and Q = that for s
	the commitment of the messages m[0..L) with the blinding factor s:
	  C = sum_j m[j] H_j + s Q (= Params::key.commit(m, s), the same form as commX of HiddenInputSNARK)
	blindSign: the signature of the spec for (m, s) made from C (bbsSignCommitment of mcl).
	  The issuer can add its own messages (e.g. the expiration date) to the last generators:
	  the holder commits the first messages by Params::getSubKey and the issuer signs C + sum_k im[k] H_{L - n + k}.
	verify: Verify of the spec for (m, s). The holder keeps the signature, s and the messages.

	The issuer must be convinced that the prover knows the opening of C before blindSign
	(HiddenInputSNARK::verify shows it together with the statement of the circuit on the messages).

	Proof: ProofGen of the spec which discloses a subset of m. The nonce of the verifier is the presentation header.
	  Proof::data is the proof of the spec, so ProofVerify of another implementation of the spec (e.g. bbs-wasm) accepts it
	  for L + 1 messages with the empty header and the scalars of the disclosed messages.
	  Two proofs of the same signature are not linkable.

	Proof with a commitment (proveWithCommitment): some hidden messages m[com[k]] are also committed by another key hk,
	    commX = sum_k m[com[k]] hk.gen[k] + t hk.h,
	  and the proof shows that commX commits the signed messages (bbsProofGenCom of mcl, an extension of the spec).
	  commX is given to HiddenInputSNARK (the same hk, rX = t) to prove a statement on the hidden messages (e.g. the range of the date of birth).
	  Nobody may know a linear relation among the generators of hk (CommitmentKey::setup derives them from a label).
*/
#include <mzkp/r1cs.hpp>
#if MZKP_CURVE != 3
	#error "mzkp/bbs.hpp supports only BLS12-381 (MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256)"
#endif
#include <mcl/bbs.h>

namespace mzkp {

namespace bbs {

typedef mcl::Fr Fr;
typedef mcl::G1 G1;
typedef mcl::G2 G2;

namespace local {

// the classes of mcl and the structures of the C API have the same layout (see src/cast.hpp of mcl)
inline const mclBnFr *cast(const Fr *p) { return reinterpret_cast<const mclBnFr*>(p); }
inline const mclBnG1 *cast(const G1 *p) { return reinterpret_cast<const mclBnG1*>(p); }
inline mclBnG1 *cast(G1 *p) { return reinterpret_cast<mclBnG1*>(p); }
inline Fr *cast(mclBnFr *p) { return reinterpret_cast<Fr*>(p); }
inline G1 *cast(mclBnG1 *p) { return reinterpret_cast<G1*>(p); }
inline G2 *cast(mclBnG2 *p) { return reinterpret_cast<G2*>(p); }

// idx[0..n) must be strictly increasing and less than limit
inline bool toU32(std::vector<uint32_t>& out, const size_t *idx, size_t n, size_t limit)
{
	if (n > limit) return false;
	out.resize(n);
	for (size_t i = 0; i < n; i++) {
		if (idx[i] >= limit) return false;
		if (i > 0 && idx[i - 1] >= idx[i]) return false;
		out[i] = uint32_t(idx[i]);
	}
	return true;
}

// the size of the proof of the spec without the undisclosed messages: Abar, Bbar, D, e^, r1^, r3^, c
const size_t FIXED_PROOF_SIZE = 48 * 3 + 32 * 4;
// commX and the response of t
const size_t COM_EXT_SIZE = 48 + 32;

} // bbs::local

struct Params {
	CommitmentKey<G1> key; // key.gen[j] = H_j, key.h = Q
	/*
		numMsg: the number of the messages (without the blinding factor)
		It calls bbsInit of mcl, which keeps the generators in global variables:
		call it after mzkp::init and do not call it while other threads use mcl. bbsTerm is not called.
		return false if bbsInit fails
	*/
	bool setup(size_t numMsg)
	{
		key.gen.clear();
		key.h.clear();
		key.kzgG2.clear();
		if (numMsg >= 0xffffffff) return false;
		// bbsInit sets the max number of the messages, so it must not be decreased for the other Params
		size_t& maxN = maxMsgN();
		if (numMsg + 1 > maxN) maxN = numMsg + 1;
		if (!bbsInit(BBS_BLS12381_SHA256, uint32_t(maxN))) return false;
		std::vector<G1> H(numMsg + 1);
		if (!bbsGetGenerators(0, local::cast(H.data()), uint32_t(numMsg + 1))) return false;
		key.gen.assign(H.begin(), H.begin() + numMsg);
		key.h = H[numMsg];
		return true;
	}
	size_t numMsg() const { return key.size(); }
	bool commit(G1& C, const Fr *m, size_t n, const Fr& s) const
	{
		if (n != numMsg()) return false;
		return key.commit(C, m, n, s);
	}
	// hk = the key of the first n generators and Q (the key of the commitment of the holder when the issuer sets the other messages)
	bool getSubKey(CommitmentKey<G1>& hk, size_t n) const
	{
		if (n > numMsg()) return false;
		hk.kzgG2.clear();
		hk.gen.assign(key.gen.begin(), key.gen.begin() + n);
		hk.h = key.h;
		return true;
	}
private:
	static size_t& maxMsgN()
	{
		static size_t n = 0;
		return n;
	}
};

struct PublicKey {
	G2 X;
};

struct SecretKey {
	Fr x;
	// Params::setup must be called in advance
	bool init()
	{
		bbsSecretKey sec;
		if (!bbsInitSecretKey(&sec)) return false;
		x = *local::cast(&sec.v);
		return true;
	}
	bool getPublicKey(PublicKey& pub, const Params&) const
	{
		bbsSecretKey sec;
		bbsPublicKey t;
		*local::cast(&sec.v) = x;
		if (!bbsGetPublicKey(&t, &sec)) return false;
		pub.X = *local::cast(&t.v);
		return true;
	}
};

namespace local {

inline void set(bbsPublicKey& out, const PublicKey& pub)
{
	*cast(&out.v) = pub.X;
}

} // bbs::local

struct Signature {
	G1 A;
	Fr e;
	/*
		the signature of the committed messages C by the issuer
		The caller must have verified that the prover knows the opening of C.
		The signature is deterministic (e is the hash of the secret key, C and the parameters).
	*/
	bool blindSign(const Params& params, const SecretKey& sec, const PublicKey& pub, const G1& C)
	{
		return blindSign(params, sec, pub, C, 0, 0);
	}
	/*
		the signature of (the messages committed by C, im[0..n))
		C is the commitment of the first numMsg() - n messages by Params::getSubKey and im are the messages which the issuer sets.
	*/
	bool blindSign(const Params& params, const SecretKey& sec, const PublicKey& pub, const G1& C, const Fr *im, size_t n)
	{
		const size_t L = params.numMsg();
		if (n > L) return false;
		std::vector<uint32_t> idxs(n);
		for (size_t k = 0; k < n; k++) idxs[k] = uint32_t(L - n + k);
		bbsSecretKey csec;
		bbsPublicKey cpub;
		bbsSignature sig;
		*local::cast(&csec.v) = sec.x;
		local::set(cpub, pub);
		if (!bbsSignCommitment(&sig, &csec, &cpub, 0, 0, local::cast(&C), uint32_t(L + 1), local::cast(im), idxs.data(), uint32_t(n))) return false;
		A = *local::cast(&sig.A);
		e = *local::cast(&sig.e);
		return true;
	}
	// verify for the messages m[0..n) and the blinding factor s
	bool verify(const Params& params, const PublicKey& pub, const Fr *m, size_t n, const Fr& s) const
	{
		if (n != params.numMsg()) return false;
		if (!A.isValid() || A.isZero()) return false;
		std::vector<Fr> ms(m, m + n);
		ms.push_back(s);
		bbsPublicKey cpub;
		bbsSignature sig;
		local::set(cpub, pub);
		get(sig);
		return bbsVerifyFr(&sig, &cpub, 0, 0, local::cast(ms.data()), uint32_t(n + 1));
	}
	void get(bbsSignature& sig) const
	{
		*local::cast(&sig.A) = A;
		*local::cast(&sig.e) = e;
	}
};

struct Proof {
	/*
		a proof of the spec for the numMsg() + 1 messages, followed by (commX, the response of t) if it is made by proveWithCommitment
		The two forms are distinguished by the size.
	*/
	std::vector<uint8_t> data;
	G1 commX; // the commitment of some hidden messages (the same value as that in data). zero if hasCommit() is false
	Proof()
	{
		commX.clear();
	}
	// made by proveWithCommitment
	bool hasCommit() const
	{
		return data.size() >= local::FIXED_PROOF_SIZE + local::COM_EXT_SIZE && (data.size() - local::FIXED_PROOF_SIZE) % 32 == local::COM_EXT_SIZE % 32;
	}
	// the number of the undisclosed messages (with the blinding factor) or size_t(-1) if the size of data is invalid
	size_t numHidden() const
	{
		const size_t ext = hasCommit() ? local::COM_EXT_SIZE : 0;
		if (data.size() < local::FIXED_PROOF_SIZE + ext) return size_t(-1);
		const size_t n = data.size() - local::FIXED_PROOF_SIZE - ext;
		if (n % 32) return size_t(-1);
		return n / 32;
	}
private:
	// disc[0..discN) are valid indexes of the messages and the size of data fits them
	bool isValidSize(const Params& params, size_t discN) const
	{
		const size_t U = numHidden();
		return U != size_t(-1) && discN <= params.numMsg() && U == params.numMsg() + 1 - discN;
	}
	// com[0..comN) must be strictly increasing, less than numMsg and not in disc
	static bool toComIdx(std::vector<uint32_t>& out, const size_t *com, size_t comN, const std::vector<uint32_t>& disc, size_t numMsg)
	{
		if (comN == 0 || !local::toU32(out, com, comN, numMsg)) return false;
		for (size_t i = 0; i < comN; i++) {
			for (size_t j = 0; j < disc.size(); j++) {
				if (out[i] == disc[j]) return false;
			}
		}
		return true;
	}
	// gens = hk.gen[0..comN) and hk.h
	static void getComGens(std::vector<G1>& gens, const CommitmentKey<G1>& hk)
	{
		gens.assign(hk.gen.begin(), hk.gen.end());
		gens.push_back(hk.h);
	}
	// data has the same commX
	bool hasSameCommX() const
	{
		uint8_t buf[48];
		if (commX.serialize(buf, sizeof(buf)) != sizeof(buf)) return false;
		return memcmp(buf, data.data() + data.size() - local::COM_EXT_SIZE, sizeof(buf)) == 0;
	}
	void clear()
	{
		data.clear();
		commX.clear();
	}
public:
	/*
		make the proof of the signature sig of the messages m[0..n) and the blinding factor s
		disc[0..discN): the indexes of the disclosed messages (strictly increasing)
		nonce: given by the verifier
	*/
	bool prove(const Params& params, const PublicKey& pub, const Signature& sig, const Fr *m, size_t n, const Fr& s,
		const size_t *disc, size_t discN, const void *nonce, size_t nonceSize)
	{
		return proveInternal(params, pub, sig, m, n, s, disc, discN, nonce, nonceSize, 0, 0, 0, 0);
	}
	/*
		prove with commX = sum_k m[com[k]] hk.gen[k] + t hk.h (this->commX)
		com[0..comN): the indexes of the committed messages (strictly increasing, hidden), comN = hk.size()
		t: the blinding factor of commX (uniformly random)
	*/
	bool proveWithCommitment(const Params& params, const PublicKey& pub, const Signature& sig, const Fr *m, size_t n, const Fr& s,
		const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1>& hk, const size_t *com, size_t comN, const Fr& t)
	{
		if (comN != hk.size()) {
			clear();
			return false;
		}
		return proveInternal(params, pub, sig, m, n, s, disc, discN, nonce, nonceSize, &hk, com, comN, &t);
	}
	// verify the proof made by prove
	bool verify(const Params& params, const PublicKey& pub, const Fr *discMsg, const size_t *disc, size_t discN, const void *nonce, size_t nonceSize) const
	{
		// commX is not that of this proof (do not give it to the other proof system)
		if (hasCommit() || !commX.isZero()) return false;
		std::vector<uint32_t> d;
		if (!local::toU32(d, disc, discN, params.numMsg()) || !isValidSize(params, discN)) return false;
		bbsPublicKey cpub;
		local::set(cpub, pub);
		return bbsProofVerifyFr(&cpub, data.data(), data.size(), 0, 0, static_cast<const uint8_t*>(nonce), nonceSize, local::cast(discMsg), d.data(), uint32_t(discN));
	}
	// verify the proof made by proveWithCommitment (commX is that of the proof)
	bool verifyWithCommitment(const Params& params, const PublicKey& pub, const Fr *discMsg, const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1>& hk, const size_t *com, size_t comN) const
	{
		if (!hasCommit()) return false;
		std::vector<uint32_t> d, c;
		if (!local::toU32(d, disc, discN, params.numMsg()) || !isValidSize(params, discN)) return false;
		if (comN != hk.size() || !toComIdx(c, com, comN, d, params.numMsg())) return false;
		// the verifier gives this->commX to the other proof system, so it must be that of data
		if (!hasSameCommX()) return false;
		std::vector<G1> gens;
		getComGens(gens, hk);
		bbsPublicKey cpub;
		local::set(cpub, pub);
		return bbsProofVerifyCom(&cpub, data.data(), data.size(), 0, 0, static_cast<const uint8_t*>(nonce), nonceSize, local::cast(discMsg), d.data(), uint32_t(discN), local::cast(gens.data()), c.data(), uint32_t(comN));
	}
private:
	bool proveInternal(const Params& params, const PublicKey& pub, const Signature& sig, const Fr *m, size_t n, const Fr& s,
		const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1> *hk, const size_t *com, size_t comN, const Fr *pt)
	{
		clear();
		std::vector<uint32_t> d, c;
		if (n != params.numMsg() || !local::toU32(d, disc, discN, n)) return false;
		if (hk && !toComIdx(c, com, comN, d, n)) return false;
		// the messages of BBS: m and s
		std::vector<Fr> ms(m, m + n);
		ms.push_back(s);
		const uint32_t msgN = uint32_t(n + 1);
		const uint32_t U = uint32_t(n + 1 - discN);
		bbsPublicKey cpub;
		bbsSignature csig;
		local::set(cpub, pub);
		sig.get(csig);
		const uint8_t *ph = static_cast<const uint8_t*>(nonce);
		bool ok;
		if (hk) {
			std::vector<G1> gens;
			getComGens(gens, *hk);
			data.resize(bbsGetProofComSize(U));
			ok = bbsProofGenCom(data.data(), data.size(), &cpub, &csig, 0, 0, ph, nonceSize, local::cast(ms.data()), msgN, d.data(), uint32_t(discN), local::cast(gens.data()), c.data(), uint32_t(comN), local::cast(pt)) == data.size();
			ok = ok && bbsGetProofComCommitment(local::cast(&commX), data.data(), data.size());
		} else {
			data.resize(bbsGetProofSize(U));
			ok = bbsProofGenFr(data.data(), data.size(), &cpub, &csig, 0, 0, ph, nonceSize, local::cast(ms.data()), msgN, d.data(), uint32_t(discN)) == data.size();
		}
		for (size_t i = 0; i < ms.size(); i++) ms[i].clear();
		if (!ok) clear();
		return ok;
	}
public:
	bool operator==(const Proof& rhs) const
	{
		return data == rhs.data && commX == rhs.commX;
	}
	static constexpr uint32_t MAGIC = 0x7062766e; // "nvbp"
	static constexpr uint32_t VERSION = 1;
	// MAGIC, VERSION, the size of data (8 bytes) and data
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		mzkp::local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeU64(data.size());
		w.write(data.data(), data.size());
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	// The points and the scalars of data are checked by verify. commX is checked here.
	bool deserialize(const void *buf, size_t bufSize)
	{
		Proof t;
		mzkp::local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		const size_t n = r.readLen(1);
		if (!r.ok) return false;
		t.data.resize(n);
		if (n > 0) r.read(t.data.data(), n);
		if (!r.isEnd()) return false;
		if (t.numHidden() == size_t(-1)) return false;
		if (t.hasCommit() && !bbsGetProofComCommitment(local::cast(&t.commX), t.data.data(), t.data.size())) return false;
		*this = std::move(t);
		return true;
	}
};

} // bbs

} // mzkp
