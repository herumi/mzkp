#pragma once
/**
	@file
	@brief the blind issuance of the BBS signature on BN254 for the commitment of HiddenInputSNARK
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	This header is not included by mnova.hpp.

	This is a prototype. It is not the ciphersuite of draft-irtf-cfrg-bbs-signatures (BLS12-381) and is not compatible with mcl/bbs.hpp.
	The security of BN254 is about 100 bits.

	the parameters : H_0, ..., H_{L-1}, Q, P1 in G1 and P2 in G2 derived from labels (nobody knows their discrete logarithms)
	the secret key x, the public key X = x P2
	the commitment of the messages m[0..L) with the blinding factor s :
	  C = sum_j m[j] H_j + s Q (= Params::key.commit(m, s), the same form as commX of HiddenInputSNARK)
	blindSign : the issuer takes a random e and A = (1 / (x + e)) (P1 + C). The signature is (A, e).
	  The issuer can add its own messages (e.g. the expiration date) to the last generators :
	  the holder commits the first messages by Params::getSubKey and the issuer signs C + sum_k im[k] H_{L - n + k}.
	verify : e(A, X + e P2) = e(P1 + C, P2). The holder keeps (A, e, s) and the messages.

	The issuer must be convinced that the prover knows the opening of C before blindSign
	(HiddenInputSNARK::verify shows it together with the statement of the circuit on the messages).

	Proof : the proof of the knowledge of a signature which discloses a subset of the messages (the same form as ProofGen of the draft).
	  B = P1 + C. The prover takes random r1, r2 and
	    D = r2 B, Abar = r1 r2 A, Bbar = r1 D - e Abar (= x Abar)
	  and proves the knowledge of (e, r1, r3 = 1 / r2, s, the hidden messages) such that
	    Bbar = r1 D - e Abar,
	    P1 + sum_{disclosed} m[i] H_i = r3 D - s Q - sum_{hidden} m[j] H_j
	  by the Schnorr protocol with the Fiat-Shamir challenge, which absorbs the parameters, the public key,
	  the disclosed messages and the nonce of the verifier.
	  The verifier checks them and e(Abar, X) = e(Bbar, P2).
	  s is always hidden. Two proofs of the same signature are not linkable.

	Proof with a commitment (proveWithCommitment) : some hidden messages m[com[k]] are also committed by another key hk,
	    commX = sum_k m[com[k]] hk.gen[k] + t hk.h,
	  and the Schnorr protocol proves the knowledge of the opening of commX with the same responses for these messages,
	  so commX commits the signed messages. commX is given to HiddenInputSNARK (the same hk, rX = t)
	  to prove a statement on the hidden messages (e.g. the range of the date of birth).
*/
#include <mnova/r1cs.hpp>

namespace mnova {

namespace bbs {

typedef mcl::Fr Fr;
typedef mcl::G1 G1;
typedef mcl::G2 G2;

struct Params {
	CommitmentKey<G1> key; // key.gen[j] = H_j, key.h = Q
	G1 P1;
	G2 P2;
	// numMsg : the number of the messages
	// return false if the derivation of a generator fails (see CommitmentKey::setup)
	bool setup(size_t numMsg, const char *label = "mnova.bbs")
	{
		const std::string s(label);
		if (!key.setup((s + ".gen").c_str(), numMsg)) return false;
		CommitmentKey<G1> t;
		if (!t.setup((s + ".P1").c_str(), 0)) return false;
		P1 = t.h;
		const std::string l2 = s + ".P2";
		mcl::hashAndMapToG2(P2, l2.data(), l2.size());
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
};

struct PublicKey {
	G2 X;
};

struct SecretKey {
	Fr x;
	void init() { x.setByCSPRNG(); }
	void getPublicKey(PublicKey& pub, const Params& params) const
	{
		G2::mul(pub.X, params.P2, x);
	}
};

struct Signature {
	G1 A;
	Fr e;
	/*
		the signature of the committed messages C by the issuer
		The caller must have verified that the prover knows the opening of C.
	*/
	bool blindSign(const Params& params, const SecretKey& sec, const G1& C)
	{
		if (!C.isValid()) return false;
		Fr t;
		do {
			e.setByCSPRNG();
			t = sec.x + e;
		} while (t.isZero());
		Fr::inv(t, t);
		G1 B = params.P1 + C;
		G1::mul(A, B, t);
		return !A.isZero();
	}
	/*
		the signature of (the messages committed by C, im[0..n))
		C is the commitment of the first numMsg() - n messages by Params::getSubKey and im are the messages which the issuer sets.
	*/
	bool blindSign(const Params& params, const SecretKey& sec, const G1& C, const Fr *im, size_t n)
	{
		const size_t L = params.numMsg();
		if (n > L || !C.isValid()) return false;
		G1 C2 = C, t;
		for (size_t k = 0; k < n; k++) {
			G1::mul(t, params.key.gen[L - n + k], im[k]);
			C2 += t;
		}
		return blindSign(params, sec, C2);
	}
	// verify for the commitment C of the messages
	bool verifyCommitted(const Params& params, const PublicKey& pub, const G1& C) const
	{
		if (!A.isValid() || A.isZero() || !C.isValid()) return false;
		// e(A, X + e P2) e(-(P1 + C), P2) = 1
		G2 Q;
		G2::mul(Q, params.P2, e);
		Q += pub.X;
		G1 Ps[2];
		G2 Qs[2];
		Ps[0] = A;
		Qs[0] = Q;
		Ps[1] = params.P1 + C;
		G1::neg(Ps[1], Ps[1]);
		Qs[1] = params.P2;
		mcl::GT f;
		mcl::millerLoopVec(f, Ps, Qs, 2);
		mcl::finalExp(f, f);
		return f.isOne();
	}
	// verify for the messages m[0..n) and the blinding factor s
	bool verify(const Params& params, const PublicKey& pub, const Fr *m, size_t n, const Fr& s) const
	{
		G1 C;
		if (!params.commit(C, m, n, s)) return false;
		return verifyCommitted(params, pub, C);
	}
};

struct Proof {
	G1 Abar, Bbar, D;
	Fr c; // the challenge
	Fr ze, zr1, zr3, zs; // the responses
	std::vector<Fr> zm; // the responses of the hidden messages (in the increasing order of the index)
	bool hasCommit; // made by proveWithCommitment
	G1 commX; // the commitment of some hidden messages
	Fr zt; // the response of the blinding factor of commX
	Proof() : hasCommit(false)
	{
		commX.clear();
		zt.clear();
	}
private:
	// disc[0..discN) must be strictly increasing and less than n
	static bool isValidIndex(const size_t *disc, size_t discN, size_t n)
	{
		if (discN > n) return false;
		for (size_t i = 0; i < discN; i++) {
			if (disc[i] >= n) return false;
			if (i > 0 && disc[i - 1] >= disc[i]) return false;
		}
		return true;
	}
	static void updatePoint(cybozu::Sha256& h, const G1& P)
	{
		uint8_t buf[128];
		const size_t n = P.serialize(buf, sizeof(buf));
		h.update(buf, n);
	}
	static void updateU64(cybozu::Sha256& h, uint64_t v)
	{
		h.update(&v, sizeof(v));
	}
	// the challenge
	static void makeChallenge(Fr& c, const Params& params, const PublicKey& pub, const G1& Abar, const G1& Bbar, const G1& D, const G1& T1, const G1& T2,
		const Fr *discMsg, const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1> *hk = 0, const size_t *com = 0, size_t comN = 0, const G1 *commX = 0, const G1 *T3 = 0)
	{
		cybozu::Sha256 h;
		h.update("mnova.bbs.proof", 15);
		params.key.update(h);
		updatePoint(h, params.P1);
		uint8_t buf[256];
		size_t n = params.P2.serialize(buf, sizeof(buf));
		h.update(buf, n);
		n = pub.X.serialize(buf, sizeof(buf));
		h.update(buf, n);
		updatePoint(h, Abar);
		updatePoint(h, Bbar);
		updatePoint(h, D);
		updatePoint(h, T1);
		updatePoint(h, T2);
		updateU64(h, discN);
		for (size_t i = 0; i < discN; i++) {
			updateU64(h, disc[i]);
			n = discMsg[i].serialize(buf, sizeof(buf));
			h.update(buf, n);
		}
		updateU64(h, hk ? 1 : 0);
		if (hk) {
			hk->update(h);
			updateU64(h, comN);
			for (size_t i = 0; i < comN; i++) updateU64(h, com[i]);
			updatePoint(h, *commX);
			updatePoint(h, *T3);
		}
		updateU64(h, nonceSize);
		uint8_t md[32];
		h.digest(md, sizeof(md), nonce, nonceSize);
		md[31] &= HASH_TOP_MASK;
		bool b;
		c.setArray(&b, md, 32);
		assert(b); (void)b;
	}
	// P = a D - b Abar
	static void lin2(G1& P, const G1& D, const Fr& a, const G1& Abar, const Fr& b)
	{
		G1 t;
		G1::mul(P, D, a);
		G1::mul(t, Abar, b);
		P -= t;
	}
	// com[0..comN) must be strictly increasing, less than n and not in disc
	static bool isValidCommitIndex(const size_t *com, size_t comN, const size_t *disc, size_t discN, size_t n)
	{
		if (comN == 0 || !isValidIndex(com, comN, n)) return false;
		for (size_t i = 0; i < comN; i++) {
			for (size_t j = 0; j < discN; j++) {
				if (com[i] == disc[j]) return false;
			}
		}
		return true;
	}
public:
	/*
		make the proof of the signature sig of the messages m[0..n) and the blinding factor s
		disc[0..discN) : the indexes of the disclosed messages (strictly increasing)
		nonce : given by the verifier
	*/
	bool prove(const Params& params, const PublicKey& pub, const Signature& sig, const Fr *m, size_t n, const Fr& s,
		const size_t *disc, size_t discN, const void *nonce, size_t nonceSize)
	{
		return proveInternal(params, pub, sig, m, n, s, disc, discN, nonce, nonceSize, 0, 0, 0, 0);
	}
	/*
		prove with commX = sum_k m[com[k]] hk.gen[k] + t hk.h (this->commX)
		com[0..comN) : the indexes of the committed messages (strictly increasing, hidden), comN = hk.size()
		t : the blinding factor of commX (uniformly random)
	*/
	bool proveWithCommitment(const Params& params, const PublicKey& pub, const Signature& sig, const Fr *m, size_t n, const Fr& s,
		const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1>& hk, const size_t *com, size_t comN, const Fr& t)
	{
		if (comN != hk.size() || !isValidCommitIndex(com, comN, disc, discN, n)) return false;
		return proveInternal(params, pub, sig, m, n, s, disc, discN, nonce, nonceSize, &hk, com, comN, &t);
	}
	// verify the proof made by prove
	bool verify(const Params& params, const PublicKey& pub, const Fr *discMsg, const size_t *disc, size_t discN, const void *nonce, size_t nonceSize) const
	{
		if (hasCommit) return false;
		return verifyInternal(params, pub, discMsg, disc, discN, nonce, nonceSize, 0, 0, 0);
	}
	// verify the proof made by proveWithCommitment (commX is that of the proof)
	bool verifyWithCommitment(const Params& params, const PublicKey& pub, const Fr *discMsg, const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1>& hk, const size_t *com, size_t comN) const
	{
		if (!hasCommit) return false;
		const size_t n = params.numMsg();
		if (comN != hk.size() || !isValidIndex(disc, discN, n) || !isValidCommitIndex(com, comN, disc, discN, n)) return false;
		if (!commX.isValid()) return false;
		return verifyInternal(params, pub, discMsg, disc, discN, nonce, nonceSize, &hk, com, comN);
	}
private:
	bool proveInternal(const Params& params, const PublicKey& pub, const Signature& sig, const Fr *m, size_t n, const Fr& s,
		const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1> *hk, const size_t *com, size_t comN, const Fr *pt)
	{
		if (n != params.numMsg() || !isValidIndex(disc, discN, n)) return false;
		G1 C;
		if (!params.commit(C, m, n, s)) return false;
		const G1 B = params.P1 + C;
		Fr r1, r2, r3;
		do {
			r1.setByCSPRNG();
		} while (r1.isZero());
		do {
			r2.setByCSPRNG();
		} while (r2.isZero());
		Fr::inv(r3, r2);
		G1::mul(D, B, r2);
		G1::mul(Abar, sig.A, r1 * r2);
		lin2(Bbar, D, r1, Abar, sig.e);
		// the commitments of the Schnorr protocol
		Fr te, tr1, tr3, ts;
		te.setByCSPRNG();
		tr1.setByCSPRNG();
		tr3.setByCSPRNG();
		ts.setByCSPRNG();
		const size_t hidN = n - discN;
		std::vector<Fr> tm(hidN), discMsg(discN);
		std::vector<size_t> hid(hidN);
		for (size_t i = 0, d = 0, k = 0; i < n; i++) {
			if (d < discN && disc[d] == i) {
				discMsg[d++] = m[i];
			} else {
				hid[k] = i;
				tm[k++].setByCSPRNG();
			}
		}
		G1 T1, T2, t;
		lin2(T1, D, tr1, Abar, te);
		lin2(T2, D, tr3, params.key.h, ts);
		for (size_t k = 0; k < hidN; k++) {
			G1::mul(t, params.key.gen[hid[k]], tm[k]);
			T2 -= t;
		}
		hasCommit = hk != 0;
		commX.clear();
		zt.clear();
		if (hk) {
			// commX and T3 = sum_k tm[com[k]] hk.gen[k] + tt hk.h
			std::vector<Fr> cm(comN), ctm(comN);
			for (size_t i = 0, k = 0; i < comN; i++) {
				while (hid[k] != com[i]) k++;
				cm[i] = m[com[i]];
				ctm[i] = tm[k];
			}
			Fr tt;
			tt.setByCSPRNG();
			G1 T3;
			if (!hk->commit(commX, cm.data(), comN, *pt)) return false;
			if (!hk->commit(T3, ctm.data(), comN, tt)) return false;
			makeChallenge(c, params, pub, Abar, Bbar, D, T1, T2, discMsg.data(), disc, discN, nonce, nonceSize, hk, com, comN, &commX, &T3);
			zt = tt + c * *pt;
		} else {
			makeChallenge(c, params, pub, Abar, Bbar, D, T1, T2, discMsg.data(), disc, discN, nonce, nonceSize);
		}
		ze = te + c * sig.e;
		zr1 = tr1 + c * r1;
		zr3 = tr3 + c * r3;
		zs = ts + c * s;
		zm.resize(hidN);
		for (size_t k = 0; k < hidN; k++) zm[k] = tm[k] + c * m[hid[k]];
		return true;
	}
	/*
		verify the proof for the disclosed messages discMsg[i] of the index disc[i] (i < discN)
	*/
	bool verifyInternal(const Params& params, const PublicKey& pub, const Fr *discMsg, const size_t *disc, size_t discN, const void *nonce, size_t nonceSize,
		const CommitmentKey<G1> *hk, const size_t *com, size_t comN) const
	{
		const size_t n = params.numMsg();
		if (!isValidIndex(disc, discN, n) || zm.size() != n - discN) return false;
		if (!Abar.isValid() || !Bbar.isValid() || !D.isValid() || Abar.isZero() || D.isZero()) return false;
		// T1 = zr1 D - ze Abar - c Bbar
		G1 T1, T2, t;
		lin2(T1, D, zr1, Abar, ze);
		G1::mul(t, Bbar, c);
		T1 -= t;
		// T2 = zr3 D - zs Q - sum_{hidden} zm[k] H_j - c (P1 + sum_{disclosed} m[i] H_i)
		lin2(T2, D, zr3, params.key.h, zs);
		G1 pubPart = params.P1;
		std::vector<Fr> czm(comN); // the responses of the committed messages
		for (size_t i = 0, d = 0, k = 0, j = 0; i < n; i++) {
			if (d < discN && disc[d] == i) {
				G1::mul(t, params.key.gen[i], discMsg[d++]);
				pubPart += t;
			} else {
				if (j < comN && com[j] == i) czm[j++] = zm[k];
				G1::mul(t, params.key.gen[i], zm[k++]);
				T2 -= t;
			}
		}
		G1::mul(t, pubPart, c);
		T2 -= t;
		Fr c2;
		if (hk) {
			// T3 = sum_k zm[com[k]] hk.gen[k] + zt hk.h - c commX
			G1 T3;
			if (!hk->commit(T3, czm.data(), comN, zt)) return false;
			G1::mul(t, commX, c);
			T3 -= t;
			makeChallenge(c2, params, pub, Abar, Bbar, D, T1, T2, discMsg, disc, discN, nonce, nonceSize, hk, com, comN, &commX, &T3);
		} else {
			makeChallenge(c2, params, pub, Abar, Bbar, D, T1, T2, discMsg, disc, discN, nonce, nonceSize);
		}
		if (c != c2) return false;
		// e(Abar, X) e(-Bbar, P2) = 1
		G1 Ps[2];
		G2 Qs[2];
		Ps[0] = Abar;
		Qs[0] = pub.X;
		G1::neg(Ps[1], Bbar);
		Qs[1] = params.P2;
		mcl::GT f;
		mcl::millerLoopVec(f, Ps, Qs, 2);
		mcl::finalExp(f, f);
		return f.isOne();
	}
public:
	bool operator==(const Proof& rhs) const
	{
		if (hasCommit != rhs.hasCommit || commX != rhs.commX || zt != rhs.zt) return false;
		return Abar == rhs.Abar && Bbar == rhs.Bbar && D == rhs.D && c == rhs.c && ze == rhs.ze && zr1 == rhs.zr1 && zr3 == rhs.zr3 && zs == rhs.zs && zm == rhs.zm;
	}
	static constexpr uint32_t MAGIC = 0x7062766e; // "nvbp"
	static constexpr uint32_t VERSION = 2;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeU32(hasCommit ? 1 : 0);
		if (hasCommit) {
			w.writeElem(commX);
			w.writeElem(zt);
		}
		w.writeElem(Abar);
		w.writeElem(Bbar);
		w.writeElem(D);
		w.writeElem(c);
		w.writeElem(ze);
		w.writeElem(zr1);
		w.writeElem(zr3);
		w.writeElem(zs);
		w.writeVec(zm);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	size_t deserialize(const void *buf, size_t bufSize)
	{
		Proof t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return 0;
		if (r.readU32() != VERSION) return 0;
		const uint32_t flag = r.readU32();
		if (flag > 1) return 0;
		t.hasCommit = flag == 1;
		if (t.hasCommit) {
			r.readElem(t.commX);
			r.readElem(t.zt);
		}
		r.readElem(t.Abar);
		r.readElem(t.Bbar);
		r.readElem(t.D);
		r.readElem(t.c);
		r.readElem(t.ze);
		r.readElem(t.zr1);
		r.readElem(t.zr3);
		r.readElem(t.zs);
		r.readVec(t.zm);
		if (!r.ok) return 0;
		*this = std::move(t);
		return r.pos;
	}
};

} // bbs

} // mnova
