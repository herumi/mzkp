/*
	C API of mzkp common to all the configurations (mzkp/common.h)
	It depends only on the thread pool and the buffer pool, not on the IVC nor Groth16.
*/
#include <mzkp/config.hpp>
#include <mzkp/pool.hpp>
#include <mzkp/common.h>

void mzkpSetNumThreads(uint32_t n)
{
	// no exception goes out of the C API
	try {
		mzkp::setNumThreads(n);
	} catch (...) {
	}
}

void mzkpFreeBuffers(void)
{
	try {
		mzkp::freeBuffers();
	} catch (...) {
	}
}
