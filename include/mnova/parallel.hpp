#pragma once
/**
	@file
	@brief a small thread pool and parallelFor for the prover (std::thread, no OpenMP)
	@author MITSUNARI Shigeo(@herumi)
	@license modified new BSD license
	http://opensource.org/licenses/BSD-3-Clause

	parallelFor(n, minChunk, f) calls f(begin, end, tid) on at most getNumThreads() chunks of [0, n) of at least minChunk elements.
	The chunks are run by a persistent pool of worker threads (lazily created) and the calling thread.
	A parallelFor called from a worker (nested) runs serially on the caller.
	The number of threads is MNOVA_NUM_THREADS (environment variable) or the hardware concurrency ; setNumThreads() overrides it.
	The pool is also registered to mcl (mcl::ec::setParallelFor by registerMclParallelFor, called by initAll and setNumThreads),
	so the MSM of mcl (mulVec) runs its windows and point chunks on the pool (the tasks of mcl are taken dynamically, see mclParallelFor).
*/
#include <thread>
#include <atomic>
#include <mutex>
#include <condition_variable>
#include <vector>
#include <memory>
#include <functional>
#include <stdlib.h>
#include <stdint.h>
#include <mcl/bn.hpp> // mcl::ec::setParallelFor

namespace mnova {

namespace local {

inline size_t defaultNumThreads()
{
	const char *e = getenv("MNOVA_NUM_THREADS");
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

/*
	the pool : the worker tid waits on its own condition variable for a generation change of a task that uses it and runs task(tid).
	run() wakes only the numChunks - 1 workers it uses : waking all the workers (notify_all on a shared condition variable) costs about 0.5 msec
	if they are asleep and slows down the serial code that follows by about 1 msec (64 threads), which matters for the verifier.
*/
class ThreadPool {
	std::vector<std::thread> th_;
	std::mutex callerMutex_;
	std::mutex m_;
	// cvStart_[tid] for the worker tid (a condition variable can not be moved, so the vector holds pointers and the worker keeps a reference to its own one)
	std::vector<std::unique_ptr<std::condition_variable> > cvStart_;
	std::condition_variable cvDone_;
	const std::function<void(size_t)> *task_;
	size_t numActive_; // the number of chunks of the current task (the workers with tid < numActive_ - 1 run ; the caller runs the last one)
	size_t remaining_;
	uint64_t gen_;
	bool stop_;
	void worker(size_t tid, std::condition_variable& cvStart)
	{
		inParallelFlag() = true;
		uint64_t seen = 0;
		for (;;) {
			const std::function<void(size_t)> *task;
			{
				std::unique_lock<std::mutex> lk(m_);
				// gen_ and numActive_ do not change while the task is running, so a worker runs a task at most once
				cvStart.wait(lk, [&]{ return stop_ || (gen_ != seen && tid + 1 < numActive_); });
				if (stop_) return;
				seen = gen_;
				task = task_;
			}
			(*task)(tid);
			{
				std::lock_guard<std::mutex> lk(m_);
				remaining_--;
				if (remaining_ == 0) cvDone_.notify_all();
			}
		}
	}
public:
	ThreadPool() : task_(0), numActive_(0), remaining_(0), gen_(0), stop_(false) {}
	~ThreadPool()
	{
		{
			std::lock_guard<std::mutex> lk(m_);
			stop_ = true;
		}
		for (size_t i = 0; i < th_.size(); i++) cvStart_[i]->notify_one();
		for (size_t i = 0; i < th_.size(); i++) th_[i].join();
	}
	size_t numWorkers() const { return th_.size(); }
	void setNumWorkers(size_t n)
	{
		std::lock_guard<std::mutex> callerLock(callerMutex_);
		while (th_.size() < n) {
			size_t tid = th_.size();
			cvStart_.push_back(std::unique_ptr<std::condition_variable>(new std::condition_variable()));
			std::condition_variable *cv = cvStart_.back().get();
			th_.push_back(std::thread([this, tid, cv]{ worker(tid, *cv); }));
		}
	}
	// run task(tid) for tid < numChunks : the workers take tid < numChunks - 1 and the caller takes numChunks - 1
	// (concurrent callers are serialized by callerMutex_)
	void run(const std::function<void(size_t)>& task, size_t numChunks)
	{
		std::lock_guard<std::mutex> callerLock(callerMutex_);
		{
			std::lock_guard<std::mutex> lk(m_);
			task_ = &task;
			numActive_ = numChunks;
			remaining_ = numChunks - 1;
			gen_++;
		}
		for (size_t i = 0; i + 1 < numChunks; i++) cvStart_[i]->notify_one();
		{
			// a nested parallelFor in the caller's chunk runs serially
			bool& flag = inParallelFlag();
			const bool saved = flag;
			flag = true;
			task(numChunks - 1);
			flag = saved;
		}
		std::unique_lock<std::mutex> lk(m_);
		cvDone_.wait(lk, [&]{ return remaining_ == 0; });
	}
};

inline ThreadPool& threadPool()
{
	static ThreadPool pool;
	return pool;
}

} // mnova::local

inline size_t getNumThreads()
{
	size_t& n = local::numThreadsStorage();
	if (n == 0) n = local::defaultNumThreads();
	return n;
}

namespace local {

// the number of chunks that parallelFor(n, minChunk) uses
inline size_t numChunks(size_t n, size_t minChunk)
{
	if (inParallelFlag()) return 1;
	size_t nt = getNumThreads();
	if (minChunk == 0) minChunk = 1;
	size_t maxT = n / minChunk;
	if (maxT < nt) nt = maxT;
	return nt <= 1 ? 1 : nt;
}

} // mnova::local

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
	local::ThreadPool& pool = local::threadPool();
	if (pool.numWorkers() < nt - 1) pool.setNumWorkers(nt - 1);
	const size_t q = n / nt;
	const size_t r = n % nt;
	std::function<void(size_t)> task = [&](size_t t) {
		const size_t begin = q * t + (t < r ? t : r);
		const size_t end = begin + q + (t < r ? 1 : 0);
		f(begin, end, t);
	};
	pool.run(task, nt);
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
	the parallel-for of mcl by the pool (a call from a worker runs serially)
	The threads take the n tasks one by one from a shared counter instead of equal shares decided in advance,
	so a slow thread (an efficiency core of a hybrid CPU) takes fewer tasks and the others do not wait for it.
	tid < min(n, getNumThreads()) and a tid is used by one thread at a time as mcl requires.
*/
inline void mclParallelFor(mcl::ec::ParallelForTask task, void *arg, size_t n)
{
	const size_t nt = numChunks(n, 1);
	if (nt <= 1) {
		if (n > 0) task(0, n, 0, arg);
		return;
	}
	std::atomic<size_t> next(0);
	parallelFor(nt, 1, [&](size_t, size_t, size_t tid) {
		for (;;) {
			const size_t i = next.fetch_add(1, std::memory_order_relaxed);
			if (i >= n) break;
			task(i, i + 1, tid, arg);
		}
	});
}

} // mnova::local

// register the pool to mcl (the MSM of mcl uses it)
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

} // mnova
