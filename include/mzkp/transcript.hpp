#pragma once
/**
	@file
	@brief Fiat-Shamir transcript based on SHA-256 (for the compressed SNARK ; not used in the circuits)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause
*/
#include <mzkp/r1cs.hpp>
#include <cybozu/sha2.hpp>
#include <string_view>

namespace mzkp {

template<class F> class Transcript;

/*
	a hook of the absorption of the field elements (the messages of a prover) :
	a zero-knowledge prover absorbs a commitment of the elements instead of them (spartan/zkcnn.hpp).
	The hook is not called for an empty array, and it is disabled while it is running.
*/
template<class F>
struct TranscriptHook {
	virtual ~TranscriptHook() {}
	virtual void absorb(Transcript<F>& T, std::string_view label, const F *v, size_t n) = 0;
};

/*
	state <- SHA-256(state || "ab" || label || len(data) || data) on absorb
	h <- SHA-256(state || "sq" || label || round), state <- h, output h mod p on squeeze
	A challenge is not exactly uniform : p is about 2^256 / 5.29 for the both fields of BN254, so a value has 5 or 6 preimages of 256 bits.
	The probability of a value is at most 6 / 2^256 < 1.14 / p, which multiplies the soundness error of a challenge by at most 1.14.
	(the statistical distance from the uniform distribution is about 0.04). The challenges are public, so it does not matter to zero knowledge.
*/
template<class F>
class Transcript {
	uint8_t state_[32];
	uint64_t round_;
	TranscriptHook<F> *hook_;
	bool callHook(std::string_view label, const F *v, size_t n)
	{
		if (hook_ == 0) return false;
		if (n > 0) {
			TranscriptHook<F> *h = hook_;
			hook_ = 0;
			h->absorb(*this, label, v, n);
			hook_ = h;
		}
		return true;
	}
	void update(cybozu::Sha256& h, std::string_view label) const
	{
		uint64_t n = label.size();
		h.update(&n, sizeof(n));
		h.update(label.data(), label.size());
	}
public:
	explicit Transcript(std::string_view label) : round_(0), hook_(0)
	{
		cybozu::Sha256 h;
		h.update("mzkp.transcript", 15);
		update(h, label);
		h.digest(state_, sizeof(state_), 0, 0);
	}
	void absorbBytes(std::string_view label, const void *data, size_t n)
	{
		cybozu::Sha256 h;
		h.update(state_, sizeof(state_));
		h.update("ab", 2);
		update(h, label);
		uint64_t n64 = n;
		h.update(&n64, sizeof(n64));
		h.digest(state_, sizeof(state_), data, n);
	}
	// domain separator
	void domSep(std::string_view s) { absorbBytes("ds", s.data(), s.size()); }
	template<class T>
	void absorbElem(std::string_view label, const T& x)
	{
		uint8_t buf[128];
		size_t n = x.serialize(buf, sizeof(buf));
		assert(n > 0);
		absorbBytes(label, buf, n);
	}
	// h = null removes the hook
	void setHook(TranscriptHook<F> *h) { hook_ = h; }
	void absorb(std::string_view label, const F& x)
	{
		if (callHook(label, &x, 1)) return;
		absorbElem(label, x);
	}
	void absorb(std::string_view label, const F *v, size_t n)
	{
		if (callHook(label, v, n)) return;
		std::vector<uint8_t> buf(n * F::getByteSize());
		for (size_t i = 0; i < n; i++) {
			size_t m = v[i].serialize(&buf[i * F::getByteSize()], F::getByteSize());
			assert(m == F::getByteSize()); (void)m;
		}
		absorbBytes(label, buf.data(), buf.size());
	}
	void absorb(std::string_view label, const std::vector<F>& v) { absorb(label, v.data(), v.size()); }
	template<class G>
	void absorbPoint(std::string_view label, const G& P) { absorbElem(label, P); }
	template<class E>
	void absorb(std::string_view label, const RelaxedR1CSInstance<E>& U)
	{
		absorbPoint(label, U.commW);
		absorbPoint(label, U.commE);
		absorb(label, U.u);
		absorb(label, U.X);
	}
	void squeeze(std::string_view label, F& out)
	{
		cybozu::Sha256 h;
		h.update(state_, sizeof(state_));
		h.update("sq", 2);
		update(h, label);
		h.update(&round_, sizeof(round_));
		h.digest(state_, sizeof(state_), 0, 0);
		round_++;
		bool b;
		out.setLittleEndianMod(&b, state_, sizeof(state_));
		assert(b); (void)b;
	}
	F squeeze(std::string_view label)
	{
		F x;
		squeeze(label, x);
		return x;
	}
	void squeeze(std::string_view label, F *v, size_t n)
	{
		for (size_t i = 0; i < n; i++) squeeze(label, v[i]);
	}
};

} // mzkp
