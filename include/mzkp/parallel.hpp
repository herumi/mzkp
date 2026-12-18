#pragma once
/**
	@file
	@brief parallelFor for the prover on the thread pool of mcl (no OpenMP)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	parallelFor(n, minChunk, f) calls f(begin, end, tid) on at most getActiveNumThreads() chunks of [0, n) of at least minChunk elements.
	The chunks are run by the thread pool of mcl (mcl::ec::parallelForThreadN; persistent workers created lazily) and the calling thread.
	mzkp has no thread of its own.
	A parallelFor called from a chunk (nested) runs serially on the caller.
	The number of threads is MZKP_NUM_THREADS (environment variable) or the hardware concurrency; setNumThreads() overrides it.
	mclParallelFor is registered to mcl (mcl::ec::setParallelFor by registerMclParallelFor, called by init, initCurve and setNumThreads),
	so the MSM of mcl (mulVec) uses the same number of threads and runs serially if it is called from a chunk.

	ThreadLimit (a guard on the calling thread) lowers the number of threads of parallelFor and of the MSM of mcl in its scope.
	The provers and the verifiers of a small circuit use ThreadLimit(numThreadsForCons(numCons)): a small circuit is mostly sequential,
	so waking many cores costs more than it gains (on a CPU of many cores the sequential code slows down while the other cores are active).
	The limit is used only if getNumThreads() > MZKP_PAR_MANY_THREADS: with a few threads a small circuit is the fastest with all of them.
*/
#include <thread> // std::thread::hardware_concurrency
#include <vector>
#include <stdlib.h>
#include <stdint.h>
#include <mcl/bn.hpp> // mcl::ec::parallelForThreadN, mcl::ec::setParallelFor

namespace mzkp {

namespace local {

inline size_t defaultNumThreads()
{
	const char *e = getenv("MZKP_NUM_THREADS");
	if (e) {
		long v = atol(e);
		if (v > 0) return size_t(v);
	}
	size_t n = std::thread::hardware_concurrency();
	if (n == 0) n = 1;
	return n;
}

inline size_t& numThreadsStorage()
{
	static size_t n = 0;
	return n;
}

inline bool& inParallelFlag()
{
	static thread_local bool f = false;
	return f;
}

// the limit of the number of threads set by ThreadLimit on this thread (0: no limit)
inline size_t& threadLimitStorage()
{
	static thread_local size_t n = 0;
	return n;
}

} // mzkp::local

inline size_t getNumThreads()
{
	size_t& n = local::numThreadsStorage();
	if (n == 0) n = local::defaultNumThreads();
	return n;
}

// the number of threads which parallelFor uses now on this thread: getNumThreads() or the limit of ThreadLimit if it is smaller
inline size_t getActiveNumThreads()
{
	size_t nt = getNumThreads();
	const size_t limit = local::threadLimitStorage();
	if (limit && limit < nt) nt = limit;
	return nt;
}

/*
	parallelFor and the MSM of mcl called from this thread use at most n threads while the guard is alive (n = 0: no change).
	The guards can be nested: the smallest limit is used.
*/
struct ThreadLimit {
	size_t saved;
	explicit ThreadLimit(size_t n)
	{
		size_t& limit = local::threadLimitStorage();
		saved = limit;
		if (n && (limit == 0 || n < limit)) limit = n;
	}
	~ThreadLimit() { local::threadLimitStorage() = saved; }
	ThreadLimit(const ThreadLimit&) = delete;
	ThreadLimit& operator=(const ThreadLimit&) = delete;
};

#ifndef MZKP_PAR_MIN_CONS
	/*
		a SNARK of numCons constraints uses at most max(MZKP_PAR_MIN_THREADS, numCons / MZKP_PAR_MIN_CONS) threads
		if getNumThreads() > MZKP_PAR_MANY_THREADS (0: no limit).
		RangeCircuit with HiddenInputSNARK on Xeon w9-3495X (BLS12-381, msec, prove with 1 / 4 / 16 / 56 threads):
		56 constraints: 8.5 / 8.3 / 9.0 / 9.1, 112: 13.2 / 9.7 / 9.5 / 11.1, 448: 30.8 / 17.8 / 16.4 / 19.2, 3584: 142 / 55.8 / 31.1 / 33.0
	*/
	#define MZKP_PAR_MIN_CONS 32
#endif
#ifndef MZKP_PAR_MIN_THREADS
	/*
		the lower bound of the limit: a few threads do not slow down the sequential code and a small circuit still gains from them.
		56 constraints with 1 / 4 / all the threads without the limit (msec, prove): Xeon w9-3495X 8.5 / 8.3 / 9.1, Core i9-13900H 8.2 / 7.1 / 7.1
	*/
	#define MZKP_PAR_MIN_THREADS 4
#endif
#ifndef MZKP_PAR_MANY_THREADS
	/*
		the limit is used only if getNumThreads() is larger than this value.
		Up to this number of threads the time does not grow with the number of threads, so the limit only loses.
		168 constraints with 4 / 5 / 8 / 14 threads without the limit on Apple M4 Pro (msec, prove): 10.3 / 9.7 / 8.6 / 8.6
		(the limit is 5 threads). 112 constraints on Xeon w9-3495X with 4 / 16 / 56 threads: 9.4 / 9.4 / 11.2
	*/
	#define MZKP_PAR_MANY_THREADS 16
#endif

// the number of threads for a SNARK of numCons constraints (the argument of ThreadLimit; 0: no limit)
inline size_t numThreadsForCons(size_t numCons)
{
#if MZKP_PAR_MIN_CONS > 0
	if (getNumThreads() <= MZKP_PAR_MANY_THREADS) return 0;
	const size_t n = numCons / MZKP_PAR_MIN_CONS;
	return n < MZKP_PAR_MIN_THREADS ? MZKP_PAR_MIN_THREADS : n;
#else
	(void)numCons;
	return 0;
#endif
}

namespace local {

// the number of chunks that parallelFor(n, minChunk) uses
inline size_t numChunks(size_t n, size_t minChunk)
{
	if (inParallelFlag()) return 1;
	size_t nt = getActiveNumThreads();
	if (minChunk == 0) minChunk = 1;
	size_t maxT = n / minChunk;
	if (maxT < nt) nt = maxT;
	return nt <= 1 ? 1 : nt;
}

template<class Func>
struct ChunkCtx {
	const Func *f;
	size_t q, r;
};

/*
	a task of mcl::ec::parallelForThreadN: the task t is the chunk t.
	The threads of mcl take the tasks one by one, so tid of f is the chunk index t (not the thread id of mcl):
	it is unique among the chunks running at the same time and the chunk of tid does not depend on the timing.
*/
template<class Func>
void chunkTask(size_t begin, size_t end, size_t, void *arg)
{
	const ChunkCtx<Func>& c = *(const ChunkCtx<Func>*)arg;
	bool& flag = inParallelFlag();
	const bool saved = flag;
	flag = true; // a nested parallelFor runs serially
	for (size_t t = begin; t < end; t++) {
		const size_t b = c.q * t + (t < c.r ? t : c.r);
		const size_t e = b + c.q + (t < c.r ? 1 : 0);
		(*c.f)(b, e, t);
	}
	flag = saved;
}

} // mzkp::local

/*
	f(begin, end, tid) for the chunks [begin, end) of [0, n), tid < local::numChunks(n, minChunk)
*/
template<class Func>
void parallelFor(size_t n, size_t minChunk, const Func& f)
{
	const size_t nt = local::numChunks(n, minChunk);
	if (nt <= 1) {
		if (n > 0) f(size_t(0), n, size_t(0));
		return;
	}
	local::ChunkCtx<Func> c;
	c.f = &f;
	c.q = n / nt;
	c.r = n % nt;
	mcl::ec::parallelForThreadN(local::chunkTask<Func>, &c, nt, nt);
}

/*
	a parallel reduction : a partial sum (initialized by zero) is accumulated by f(begin, end, s) for each chunk and
	the parts are summed by += in the order of tid (the result does not depend on the number of threads if + is associative and commutative)
	f accumulates into a local variable of the thread : the elements of part are adjacent in memory,
	so accumulating into part[tid] directly makes the threads fight for the same cache lines (false sharing).
*/
template<class T, class Func>
T parallelSum(const T& zero, size_t n, size_t minChunk, const Func& f)
{
	const size_t nt = local::numChunks(n, minChunk);
	std::vector<T> part(nt, zero);
	parallelFor(n, minChunk, [&](size_t begin, size_t end, size_t tid) {
		T s = zero;
		f(begin, end, s);
		part[tid] = s;
	});
	T s = part[0];
	for (size_t i = 1; i < nt; i++) s += part[i];
	return s;
}

namespace local {

/*
	the parallel-for registered to mcl: the thread pool of mcl with getActiveNumThreads() threads (a call from a chunk of parallelFor runs serially)
	The threads take the n tasks one by one from a shared counter instead of equal shares decided in advance,
	so a slow thread (an efficiency core of a hybrid CPU) takes fewer tasks and the others do not wait for it.
*/
inline void mclParallelFor(mcl::ec::ParallelForTask task, void *arg, size_t n)
{
	const size_t nt = numChunks(n, 1);
	if (nt <= 1) {
		if (n > 0) task(0, n, 0, arg);
		return;
	}
	mcl::ec::parallelForThreadN(task, arg, n, nt);
}

} // mzkp::local

// register mclParallelFor to mcl (the MSM of mcl uses it)
inline void registerMclParallelFor()
{
	mcl::ec::setParallelFor(local::mclParallelFor, getNumThreads());
}

// the number of threads used by parallelFor (0 : the default)
inline void setNumThreads(size_t n)
{
	local::numThreadsStorage() = n;
	registerMclParallelFor();
}

} // mzkp
