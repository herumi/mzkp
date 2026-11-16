#pragma once
/**
	@file
	@brief the pool of the work vectors of the prover (the buffers of std::vector are lent and returned across the proofs)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	A proof of 128k constraints allocates about 40 vectors of 4 to 8 MiB (175 MiB in total) and frees all of them.
	The heap of Windows returns the pages of such a block to the OS by free and pages them in again by the next malloc
	(about 180 MB of page faults per proof after the slots of mulVec of mcl), and glibc does the same unless mallopt is set.
	So the large buffers are kept in a pool (one per element type) and reused (the pool holds 24 buffers, 132 MiB, for 128k constraints ;
	the page faults of a proof become zero, the time changes little on Windows : see memo.md 2026-11-16) :
	poolTake(v, n) gives v a buffer of the capacity n or more from the pool (the contents of v are lost), and
	poolGive(v) returns the buffer of v to the pool. The structs which hold such vectors (R1CSProducts, the witnesses,
	MultilinearPoly) return their buffers by the destructor, and the local vectors of the provers by PoolGuard.
	Vectors below POOL_MIN_BYTES are not pooled (they are resized and freed as usual).
	The pool keeps at most POOL_MAX_VECS buffers per type (the buffers over the limit are freed), and freeBuffers() frees them all.
	MNOVA_NO_POOL=1 (environment variable) disables the pool (for the comparison).
*/
#include <mnova/parallel.hpp>
#include <vector>
#include <mutex>
#include <stdlib.h>

namespace mnova {

namespace local {

static const size_t POOL_MIN_BYTES = 64 * 1024;
static const size_t POOL_MAX_VECS = 64;
// the minimum size of a chunk of the element-wise loops over the vectors of a circuit (parallelFor)
static const size_t VEC_PAR_MIN_CHUNK = 4096;

inline bool poolEnabled()
{
	static const bool b = getenv("MNOVA_NO_POOL") == 0;
	return b;
}

// the functions which free the pools of all the element types (for freeBuffers)
inline std::vector<void (*)()>& poolFreeFuncs()
{
	static std::vector<void (*)()> *v = new std::vector<void (*)()>(); // never deleted
	return *v;
}
inline std::vector<size_t (*)()>& poolBytesFuncs()
{
	static std::vector<size_t (*)()> *v = new std::vector<size_t (*)()>(); // never deleted
	return *v;
}
inline std::mutex& poolRegistryMutex()
{
	static std::mutex *m = new std::mutex(); // never deleted
	return *m;
}

template<class T>
class VecPool {
	std::mutex m_;
	std::vector<std::vector<T> > vecs_; // all are empty with a capacity of POOL_MIN_BYTES or more
	VecPool()
	{
		std::lock_guard<std::mutex> lk(poolRegistryMutex());
		poolFreeFuncs().push_back(freeAll);
		poolBytesFuncs().push_back(bytes);
	}
	// v becomes empty and its buffer is freed
	static void release(std::vector<T>& v)
	{
		std::vector<T>().swap(v);
	}
public:
	static VecPool& instance()
	{
		static VecPool *p = new VecPool(); // never deleted so that the destructors of the static objects can return their buffers
		return *p;
	}
	/*
		v gets a buffer of the capacity n or more and the size n. The contents of v are lost (not copied).
		The smallest buffer of the pool that fits is taken ; a new one is allocated if none fits.
	*/
	void take(std::vector<T>& v, size_t n)
	{
		if (v.capacity() >= n || n * sizeof(T) < POOL_MIN_BYTES || !poolEnabled()) {
			v.resize(n);
			return;
		}
		std::vector<T> t;
		{
			std::lock_guard<std::mutex> lk(m_);
			size_t best = vecs_.size();
			for (size_t i = 0; i < vecs_.size(); i++) {
				const size_t c = vecs_[i].capacity();
				if (c >= n && (best == vecs_.size() || c < vecs_[best].capacity())) best = i;
			}
			if (best < vecs_.size()) {
				t.swap(vecs_[best]);
				vecs_[best].swap(vecs_.back());
				vecs_.pop_back();
			}
		}
		if (t.capacity() < n) t.reserve(n);
		t.resize(n);
		give(v);
		v.swap(t);
	}
	// the buffer of v is kept in the pool (v becomes empty). A small buffer or one over the limit of the pool is freed.
	void give(std::vector<T>& v)
	{
		if (v.capacity() * sizeof(T) < POOL_MIN_BYTES || !poolEnabled()) {
			release(v);
			return;
		}
		v.clear();
		{
			std::lock_guard<std::mutex> lk(m_);
			if (vecs_.size() < POOL_MAX_VECS) {
				vecs_.push_back(std::vector<T>());
				vecs_.back().swap(v);
				return;
			}
			// the pool is full : keep the larger of v and the smallest one
			size_t mn = 0;
			for (size_t i = 1; i < vecs_.size(); i++) {
				if (vecs_[i].capacity() < vecs_[mn].capacity()) mn = i;
			}
			if (vecs_[mn].capacity() < v.capacity()) vecs_[mn].swap(v);
		}
		release(v);
	}
	static void freeAll()
	{
		VecPool& p = instance();
		std::lock_guard<std::mutex> lk(p.m_);
		std::vector<std::vector<T> >().swap(p.vecs_);
	}
	// the total bytes of the kept buffers
	static size_t bytes()
	{
		VecPool& p = instance();
		std::lock_guard<std::mutex> lk(p.m_);
		size_t s = 0;
		for (size_t i = 0; i < p.vecs_.size(); i++) s += p.vecs_[i].capacity() * sizeof(T);
		return s;
	}
};

template<class T>
inline void poolTake(std::vector<T>& v, size_t n) { VecPool<T>::instance().take(v, n); }
template<class T>
inline void poolGive(std::vector<T>& v) { VecPool<T>::instance().give(v); }
// dst = src with the buffer of the pool (the copy is parallel)
template<class T>
inline void poolCopy(std::vector<T>& dst, const std::vector<T>& src)
{
	if (&dst == &src) return;
	const size_t n = src.size();
	poolTake(dst, n);
	T *d = dst.data();
	const T *s = src.data();
	parallelFor(n, VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
		for (size_t i = begin; i < end; i++) d[i] = s[i];
	});
}
/*
	v.resize(n) with zero fill
	The default constructor of mcl::Fp and mcl::EcT does not initialize the value, so std::vector<F>::resize leaves garbage.
*/
template<class F>
inline void resizeZero(std::vector<F>& v, size_t n)
{
	poolTake(v, n);
	F *p = v.data();
	parallelFor(n, VEC_PAR_MIN_CHUNK, [&](size_t begin, size_t end, size_t) {
		for (size_t i = begin; i < end; i++) p[i].clear();
	});
}

// returns the buffer of a local vector to the pool at the end of the scope
template<class T>
struct PoolGuard {
	std::vector<T>& v;
	explicit PoolGuard(std::vector<T>& _v) : v(_v) {}
	~PoolGuard() { poolGive(v); }
	PoolGuard(const PoolGuard&) = delete;
	PoolGuard& operator=(const PoolGuard&) = delete;
};

} // mnova::local

// free the buffers kept by the pools of mnova and by the slots of mulVec of mcl
inline void freeBuffers()
{
	std::lock_guard<std::mutex> lk(local::poolRegistryMutex());
	std::vector<void (*)()>& fs = local::poolFreeFuncs();
	for (size_t i = 0; i < fs.size(); i++) fs[i]();
	mcl::ec::freeMulVecBuffer();
}
// the total bytes kept by the pools of mnova
inline size_t getPoolBytes()
{
	std::lock_guard<std::mutex> lk(local::poolRegistryMutex());
	std::vector<size_t (*)()>& fs = local::poolBytesFuncs();
	size_t s = 0;
	for (size_t i = 0; i < fs.size(); i++) s += fs[i]();
	return s;
}

} // mnova
