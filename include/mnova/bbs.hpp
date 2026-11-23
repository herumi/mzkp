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
	verify : e(A, X + e P2) = e(P1 + C, P2). The holder keeps (A, e, s) and the messages.

	The issuer must be convinced that the prover knows the opening of C before blindSign
	(HiddenInputSNARK::verify shows it together with the statement of the circuit on the messages).
	The proof of the selective disclosure is not implemented yet.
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
	void setup(size_t numMsg, const char *label = "mnova.bbs")
	{
		const std::string s(label);
		key.setup((s + ".gen").c_str(), numMsg);
		CommitmentKey<G1> t;
		t.setup((s + ".P1").c_str(), 0);
		P1 = t.h;
		const std::string l2 = s + ".P2";
		mcl::hashAndMapToG2(P2, l2.data(), l2.size());
	}
	size_t numMsg() const { return key.size(); }
	bool commit(G1& C, const Fr *m, size_t n, const Fr& s) const
	{
		if (n != numMsg()) return false;
		return key.commit(C, m, n, s);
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

} // bbs

} // mnova
