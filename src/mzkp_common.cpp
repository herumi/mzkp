/*
	C API of mzkp common to all the configurations (mzkp/common.h)
	It depends only on the thread pool and the buffer pool, not on the IVC nor Groth16.
*/
#include <mzkp/config.hpp>
#include <mzkp/pool.hpp>
#include <mzkp/common.h>

void mzkpSetNumThreads(uint32_t n)
{
	mzkp::setNumThreads(n);
}

void mzkpFreeBuffers(void)
{
	mzkp::freeBuffers();
}
