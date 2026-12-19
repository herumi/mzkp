#pragma once
/**
	@file
	@brief HiddenInputSNARK : DirectSNARK whose last public inputs are hidden and given by a Pedersen commitment (commit-and-prove)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	The public inputs of the circuit are X = (X_pub, X_hid) where X_hid is the last k elements.
	The verifier gets X_pub and commX = Com_hk(X_hid ; rX) = sum_j X_hid[j] hk.gen[j] + rX hk.h for a key hk of k generators,
	which is independent of the commitment key of the SNARK (e.g. the generators of BBS).

	DirectSNARK folds a random satisfying relaxed pair (U_r, W_r) whose public inputs are zero.
	Here the hidden part of the public inputs of the random pair is random (X_r = (0, X_rhid)) and committed, commXr = Com_hk(X_rhid ; rXr).
	The proof has commXr, the folded hidden inputs Xh = X_hid + r X_rhid and the folded blinding factor rXh = rX + r rXr
	for the challenge r of the folding. The verifier checks
	  commX + r commXr = Com_hk(Xh ; rXh)
	and verifies the SNARK of the folded instance whose public inputs are (X_pub, Xh).
	The challenge r absorbs hk, commX and commXr with the instances whose hidden inputs are replaced by zero.

	- soundness : the equation for two challenges gives the openings of commX and commXr, so the public inputs of the two instances
	  are fixed before r as in the folding of public instances. The rest is the soundness of DirectSNARK.
	- zero knowledge : Xh and rXh are uniformly random because X_rhid and rXr are. commX and commXr are hiding.
	  The folded pair is a uniformly random satisfying pair of the folded instance as DirectSNARK,
	  and it is simulated by the folded instance, which the verifier knows.

	rX must be uniformly random. A proof and the opening (X_hid, rX) are bound to commX,
	so the same commX can be used by another protocol on the same group (e.g. the blind signature of BBS).
*/
#include <mzkp/direct.hpp>

namespace mzkp {

template<class E, class S = RelaxedR1CSSNARK<E> >
struct HiddenInputSNARKT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DirectPublicParamsT<E> PP;
	typedef DirectSNARKT<E, S> Direct;
	typedef typename Direct::ProverKey ProverKey;
	typedef typename Direct::VerifierKey VerifierKey;
	typedef CommitmentKey<G> HK;
	typedef NIFSRelaxed<E, ROTranscript<E> > NIFS;

	// the proof
	G commW; // the commitment of the witness (blinded)
	RelaxedR1CSInstance<E> Ur; // the random relaxed instance (Ur.X is empty)
	G T; // the cross term
	F blindW, blindE; // the blinding factors taken out of the folded witness
	G commXr; // the commitment of the hidden inputs of the random instance
	std::vector<F> Xh; // the folded hidden inputs
	F rXh; // the folded blinding factor of the hidden inputs
	typename S::Proof snark;

	static bool setup(ProverKey& pk, VerifierKey& vk, const PP& pp)
	{
		return Direct::setup(pk, vk, pp);
	}
private:
	static void updatePoint(cybozu::Sha256& h, const G& P)
	{
		uint8_t buf[128];
		const size_t n = P.serialize(buf, sizeof(buf));
		h.update(buf, n);
	}
	// the digest for the folding : the parameters, hk and the commitments of the hidden inputs
	static void makeDigest(F& d, const PP& pp, const HK& hk, const G& commX, const G& commXr)
	{
		cybozu::Sha256 h;
		h.update("mzkp.hidden", 11);
		h.update(pp.digest, 32);
		hk.update(h);
		updatePoint(h, commX);
		updatePoint(h, commXr);
		uint8_t md[32];
		h.digest(md, sizeof(md), 0, 0);
		md[31] &= HASH_TOP_MASK;
		bool b;
		d.setArray(&b, md, 32);
		assert(b); (void)b;
	}
	/*
		the folding scalar
		U1, U2 : the instances whose hidden inputs are zero
	*/
	static void computeScalar(F& r, const PP& pp, const HK& hk, const G& commX, const G& commXr,
		const RelaxedR1CSInstance<E>& U1, const RelaxedR1CSInstance<E>& U2, const G& T)
	{
		F d;
		makeDigest(d, pp, hk, commX, commXr);
		NIFS::computeScalar(r, d, U1, U2, T);
	}
	static void clearTail(std::vector<F>& X, size_t k)
	{
		for (size_t i = X.size() - k; i < X.size(); i++) X[i].clear();
	}
public:
	/*
		prove : the circuit c holds the values of the public inputs and the private witness
		The last hk.size() public inputs are hidden.
		rX : the blinding factor of commX (uniformly random)
		Xpub (optional) receives the public inputs which are not hidden
		commX (optional) receives Com_hk(X_hid ; rX)
	*/
	bool prove(const PP& pp, const ProverKey& pk, const HK& hk, const Circuit<F>& c, const F& rX, std::vector<F> *Xpub = 0, G *commX = 0)
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		const size_t k = hk.size();
		if (k == 0 || k > pp.shape.numIO) return false;
		R1CSInstance<E> u;
		R1CSWitness<E> w;
		// Az, Bz and Cz of the witness are taken from the synthesis
		R1CSProducts<F> abc, abcR;
		{
			ConstraintSystem<F> cs(false);
			abc.reserve(pp.shape.numCons);
			cs.rec = &abc;
			if (!c.synthesize(cs)) return false;
			if (!cs.ok) return false;
			if (cs.numCons() != pp.shape.numCons || cs.numVars() != pp.shape.numVars || cs.numIO() != pp.shape.numIO) return false;
			cs.getWitness(w.W, u.X);
		}
		const size_t numPub = u.X.size() - k;
		if (Xpub) Xpub->assign(u.X.begin(), u.X.begin() + numPub);
		G cX;
		if (!hk.commit(cX, u.X.data() + numPub, k, rX)) return false;
		if (commX) *commX = cX;
		// 1. the strict pair
		w.rW.setByCSPRNG();
		if (!w.commit(u.commW, pp.ck)) return false;
		commW = u.commW;
		RelaxedR1CSInstance<E> U1;
		RelaxedR1CSWitness<E> W1;
		U1.setFromR1CS(u);
		W1.setFromR1CS(pp.shape, std::move(w));
		// 2. fold a random relaxed pair whose hidden inputs are random
		{
			RelaxedR1CSWitness<E> Wr;
			if (!R1CS<E>::sampleRandomInstanceWitness(Ur, Wr, pp.shape, pp.ck, &abcR, true, k)) return false;
			F rXr;
			rXr.setByCSPRNG();
			if (!hk.commit(commXr, Ur.X.data() + numPub, k, rXr)) return false;
			F rT;
			rT.setByCSPRNG();
			std::vector<F> Tv;
			local::PoolGuard<F> gT(Tv);
			if (!R1CS<E>::commitTrelaxed(Tv, T, pp.shape, pp.ck, U1, W1, Ur, Wr, rT, &abc, &abcR)) return false;
			F r;
			{
				RelaxedR1CSInstance<E> V1 = U1, V2 = Ur;
				clearTail(V1.X, k);
				clearTail(V2.X, k);
				computeScalar(r, pp, hk, cX, commXr, V1, V2, T);
			}
			U1.foldRelaxed(Ur, T, r);
			W1.foldRelaxed(Wr, Tv, rT, r);
			abc.addMul(abcR, r);
			Xh.assign(U1.X.begin() + numPub, U1.X.end());
			F::mul(rXh, rXr, r);
			rXh += rX;
			Ur.X.clear(); // not a part of the proof
		}
		// 3. derandomize
		W1.derandomize(blindW, blindE);
		U1.derandomize(pp.ck.h, blindW, blindE);
		// 4. the SNARK
		return S::prove(snark, pp.ck, pk.pk, pp.shape, U1, W1, &abc);
	}
	/*
		verify the proof with the public inputs Xpub and the commitment commX of the hidden inputs
	*/
	bool verify(const VerifierKey& vk, const PP& pp, const HK& hk, const std::vector<F>& Xpub, const G& commX) const
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		const size_t k = hk.size();
		if (k == 0 || k > pp.shape.numIO) return false;
		const size_t numPub = pp.shape.numIO - k;
		if (Xpub.size() != numPub || Xh.size() != k || !Ur.X.empty()) return false;
		if (!commW.isValid() || !Ur.commW.isValid() || !Ur.commE.isValid() || !T.isValid() || !commXr.isValid() || !commX.isValid()) return false;
		F zero;
		zero.clear();
		RelaxedR1CSInstance<E> U1;
		{
			R1CSInstance<E> u;
			u.commW = commW;
			u.X = Xpub;
			u.X.resize(pp.shape.numIO, zero);
			U1.setFromR1CS(u);
		}
		RelaxedR1CSInstance<E> Uz = Ur;
		Uz.X.assign(pp.shape.numIO, zero);
		F r;
		computeScalar(r, pp, hk, commX, commXr, U1, Uz, T);
		// commX + r commXr = Com_hk(Xh ; rXh)
		{
			G lhs, rhs;
			G::mul(lhs, commXr, r);
			lhs += commX;
			if (!hk.commit(rhs, Xh.data(), k, rXh)) return false;
			if (lhs != rhs) return false;
		}
		RelaxedR1CSInstance<E> Un = U1;
		Un.foldRelaxed(Uz, T, r);
		for (size_t i = 0; i < k; i++) Un.X[numPub + i] = Xh[i];
		Un.derandomize(pp.ck.h, blindW, blindE);
		return S::verify(snark, vk.vk, pp.ck, Un);
	}
	bool operator==(const HiddenInputSNARKT& rhs) const
	{
		return commW == rhs.commW && Ur == rhs.Ur && T == rhs.T && blindW == rhs.blindW && blindE == rhs.blindE
			&& commXr == rhs.commXr && Xh == rhs.Xh && rXh == rhs.rXh && snark == rhs.snark;
	}
	static constexpr uint32_t MAGIC = 0x7368766e; // "nvhs"
	static constexpr uint32_t VERSION = 1;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeElem(commW);
		w.writeElem(Ur.commW);
		w.writeElem(Ur.commE);
		w.writeElem(Ur.u);
		w.writeElem(T);
		w.writeElem(blindW);
		w.writeElem(blindE);
		w.writeElem(commXr);
		w.writeVec(Xh);
		w.writeElem(rXh);
		snark.save(w);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	bool deserialize(const void *buf, size_t bufSize)
	{
		HiddenInputSNARKT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		r.readElem(t.commW);
		r.readElem(t.Ur.commW);
		r.readElem(t.Ur.commE);
		r.readElem(t.Ur.u);
		r.readElem(t.T);
		r.readElem(t.blindW);
		r.readElem(t.blindE);
		r.readElem(t.commXr);
		r.readVec(t.Xh);
		r.readElem(t.rXh);
		t.snark.load(r);
		if (!r.isEnd()) return false;
		*this = std::move(t);
		return true;
	}
};

/*
	"lo[i] <= x[i] <= hi[i]" (i < n) as integers for the hidden x[i]
	X = (lo[0], hi[0], ..., lo[n-1], hi[n-1], x[0], ..., x[n-1]) and x are the hidden inputs (a key of n generators)
	The circuit shows d1 = x - lo < 2^bits and d2 = hi - x < 2^bits in F, which means the inequality of the integers only if
	- bits <= maxBits() (then 2^(bits + 2) <= p, where p is the modulus of F) and
	- lo, hi < 2^bits.
	(x = lo + d1 and hi = x + d2 hold as integers because lo + d1 < 2^(bits + 1) < p and x + d2 < 3 2^bits < p.)
	If lo > hi, then the range is empty and no x is accepted.
	setup and prove fail if bits > maxBits().
	The verifier must make X by makeX, which checks the two conditions, and must not use X if it returns false.
	2 n (bits + 1) constraints
*/
template<class F>
struct RangeCircuitT : Circuit<F> {
	size_t bits;
	std::vector<F> lo, hi, x;
	explicit RangeCircuitT(size_t _bits = 32, size_t n = 1) : bits(_bits), lo(n), hi(n), x(n)
	{
		for (size_t i = 0; i < n; i++) {
			lo[i].clear();
			hi[i].clear();
			x[i].clear();
		}
	}
	RangeCircuitT(size_t _bits, const F& _lo, const F& _hi, const F& _x) : bits(_bits), lo(1, _lo), hi(1, _hi), x(1, _x) {}
	RangeCircuitT(size_t _bits, const F *_lo, const F *_hi, const F *_x, size_t n) : bits(_bits), lo(_lo, _lo + n), hi(_hi, _hi + n), x(_x, _x + n) {}
	// the max of bits : 2^(maxBits() + 2) <= the modulus of F
	static size_t maxBits() { return F::getBitSize() - 3; }
	// v < 2^_bits
	static bool isInRange(const F& v, size_t _bits)
	{
		uint8_t buf[MAX_FIELD_BYTE];
		const size_t len = v.getLittleEndian(buf, sizeof(buf));
		if (len == 0) return false;
		for (size_t i = _bits / 8; i < len; i++) {
			const uint8_t mask = i == _bits / 8 ? uint8_t(0xff << (_bits % 8)) : 0xff;
			if (buf[i] & mask) return false;
		}
		return true;
	}
	// _bits <= maxBits() and _lo[i], _hi[i] < 2^_bits
	static bool isValidBound(size_t _bits, const F *_lo, const F *_hi, size_t n)
	{
		if (_bits > maxBits()) return false;
		for (size_t i = 0; i < n; i++) {
			if (!isInRange(_lo[i], _bits) || !isInRange(_hi[i], _bits)) return false;
		}
		return true;
	}
	/*
		the public input without the hidden ones
		return false (X is cleared) if _bits > maxBits() or one of _lo[i], _hi[i] is not less than 2^_bits
	*/
	[[nodiscard]] static bool makeX(std::vector<F>& X, size_t _bits, const F *_lo, const F *_hi, size_t n)
	{
		X.clear();
		if (!isValidBound(_bits, _lo, _hi, n)) return false;
		for (size_t i = 0; i < n; i++) {
			X.push_back(_lo[i]);
			X.push_back(_hi[i]);
		}
		return true;
	}
	[[nodiscard]] static bool makeX(std::vector<F>& X, size_t _bits, const F& _lo, const F& _hi)
	{
		return makeX(X, _bits, &_lo, &_hi, 1);
	}
	bool synthesize(ConstraintSystem<F>& cs) const override
	{
		typedef Lin<F> L;
		const size_t n = x.size();
		if (lo.size() != n || hi.size() != n) return false;
		// the differences do not mean the inequality of the integers otherwise (see the comment of the class)
		if (!isValidBound(bits, lo.data(), hi.data(), n)) return false;
		std::vector<L> llo(n), lhi(n);
		for (size_t i = 0; i < n; i++) {
			llo[i] = cs.allocInputLin(lo[i]);
			lhi[i] = cs.allocInputLin(hi[i]);
		}
		for (size_t i = 0; i < n; i++) {
			const L lx = cs.allocInputLin(x[i]);
			std::vector<L> b;
			cs.toBits(b, lx - llo[i], bits);
			cs.toBits(b, lhi[i] - lx, bits);
		}
		return true;
	}
};

typedef RangeCircuitT<mcl::Fr> RangeCircuit;

// Pedersen + IPA
typedef HiddenInputSNARKT<BnEngine> HiddenInputSNARK;
// HyperKZG (DirectPublicParams::setupKZG) ; hk is still a Pedersen key
typedef HiddenInputSNARKT<BnEngine, RelaxedR1CSSNARK<BnEngine, HyperKZGc1<BnEngine> > > HiddenInputSNARKKZG;

/*
	HiddenInputSNARK with ZkR1CSSNARK (spartan/zksnark.hpp) : the same statement (X_pub, commX = Com_hk(X_hid ; rX)).
	The hidden inputs are a segment of the messages of the sum-checks (see the header of zksnark.hpp), so the witness is not folded with a random pair.
	rowBits of setup is that of DirectSNARKZT.
*/
template<class E, class EE = IPA<typename E::Point> >
struct HiddenInputSNARKZT {
	typedef typename E::Scalar F;
	typedef typename E::Point G;
	typedef DirectPublicParamsT<E> PP;
	typedef ZkR1CSSNARK<E, EE> S;
	typedef DirectSNARKZT<E, EE> Direct;
	typedef typename Direct::ProverKey ProverKey;
	typedef typename Direct::VerifierKey VerifierKey;
	typedef CommitmentKey<G> HK;

	// the proof
	std::vector<G> commW; // the commitments of the rows of the witness (blinded)
	typename S::Proof snark;

	static bool setup(ProverKey& pk, VerifierKey& vk, const PP& pp, size_t rowBits = 0)
	{
		return Direct::setup(pk, vk, pp, rowBits);
	}
	/*
		prove : the circuit c holds the values of the public inputs and the private witness
		The last hk.size() public inputs are hidden.
		rX : the blinding factor of commX (uniformly random)
		Xpub (optional) receives the public inputs which are not hidden
		commX (optional) receives Com_hk(X_hid ; rX)
	*/
	bool prove(const PP& pp, const ProverKey& pk, const HK& hk, const Circuit<F>& c, const F& rX, std::vector<F> *Xpub = 0, G *commX = 0)
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		const size_t k = hk.size();
		if (k == 0 || k > pp.shape.numIO) return false;
		std::vector<F> W, X;
		// Az, Bz and Cz are taken from the synthesis (see DirectSNARKZT::prove)
		R1CSProducts<F> abc;
		{
			ConstraintSystem<F> cs(false);
			abc.reserve(pk.pk.S.numCons);
			cs.rec = &abc;
			if (!c.synthesize(cs)) return false;
			if (!cs.ok) return false;
			if (cs.numCons() != pp.shape.numCons || cs.numVars() != pp.shape.numVars || cs.numIO() != pp.shape.numIO) return false;
			cs.getWitness(W, X);
		}
		const size_t numPub = X.size() - k;
		if (Xpub) Xpub->assign(X.begin(), X.begin() + numPub);
		typename S::HiddenInput hid;
		hid.hk = &hk;
		hid.rX = rX;
		if (!hk.commit(hid.commX, X.data() + numPub, k, rX)) return false;
		if (commX) *commX = hid.commX;
		const size_t numRows = size_t(1) << pk.pk.rowBits;
		std::vector<F> r(numRows);
		for (size_t i = 0; i < numRows; i++) r[i].setByCSPRNG();
		if (!S::commitRows(commW, pp.ck, W, pk.pk.S.numVars, pk.pk.rowBits, r)) return false;
		return S::prove(snark, pp.ck, pk.pk, pp.shape, commW, X, W, r, &abc, &hid);
	}
	// verify the proof with the public inputs Xpub and the commitment commX of the hidden inputs
	bool verify(const VerifierKey& vk, const PP& pp, const HK& hk, const std::vector<F>& Xpub, const G& commX) const
	{
		const ThreadLimit threadLimit(numThreadsForCons(pp.shape.numCons));
		typename S::HiddenInput hid;
		hid.hk = &hk;
		hid.commX = commX;
		return S::verify(snark, vk.vk, pp.ck, commW, Xpub, &hid);
	}
	bool operator==(const HiddenInputSNARKZT& rhs) const { return commW == rhs.commW && snark == rhs.snark; }
	static constexpr uint32_t MAGIC = 0x7a68766e; // "nvhz"
	static constexpr uint32_t VERSION = 1;
	size_t serialize(void *buf, size_t maxBufSize) const
	{
		local::Writer w(buf, maxBufSize);
		w.writeU32(MAGIC);
		w.writeU32(VERSION);
		w.writeVec(commW);
		snark.save(w);
		return w.ok ? w.pos : 0;
	}
	size_t getSerializedByteSize() const { return serialize(0, 0); }
	bool deserialize(const void *buf, size_t bufSize)
	{
		HiddenInputSNARKZT t;
		local::Reader r(buf, bufSize);
		if (r.readU32() != MAGIC) return false;
		if (r.readU32() != VERSION) return false;
		r.readVec(t.commW);
		t.snark.load(r);
		if (!r.isEnd()) return false;
		*this = std::move(t);
		return true;
	}
};

typedef HiddenInputSNARKZT<BnEngine> HiddenInputSNARKZ;
typedef HiddenInputSNARKZT<BnEngine, LinearEE<BnEngine::Point> > HiddenInputSNARKZL; // the linear-size opening (see DirectSNARKZL)

} // mzkp
