/*
	check that the C headers of mzkp are valid C (the other tests of the C API are C++)
*/
#include <stdio.h>
#include <mzkp/common.h>
#if MCL_USE_GRUMPKIN != 0
#include <mzkp/mzkp.h>
#endif
#if MCL_FR_BIT != 384
#include <mzkp/groth16.h>
#endif

int main(void)
{
	int ok = 1;
#if MCL_USE_GRUMPKIN != 0
	/* the opaque handles are used as type names */
	mzkpStepCircuit *c = NULL;
	mzkpPublicParams *pp = NULL;
	mzkpRecursiveSNARK *rs = NULL;
	mzkpCompressedSNARK *cs = NULL;
	if (!mzkpInit(MCLBN_COMPILED_TIME_VAR)) ok = 0;
	mzkpCompressedSNARKDestroy(cs);
	mzkpRecursiveSNARKDestroy(rs);
	mzkpPublicParamsDestroy(pp);
	mzkpStepCircuitDestroy(c);
#endif
#if MCL_FR_BIT != 384
	{
		mzkpGroth16Pk *pk = NULL;
		mzkpGroth16Vk *vk = NULL;
		if (!mzkpGroth16Init(MCLBN_COMPILED_TIME_VAR)) ok = 0;
		mzkpGroth16DestroyVk(vk);
		mzkpGroth16DestroyPk(pk);
	}
#endif
	/* common.h: available in every configuration */
	mzkpSetNumThreads(2);
	mzkpSetNumThreads(0);
	mzkpFreeBuffers();
	/* the same form as cybozu/test.hpp, which the Makefile looks for */
	printf("ctest:name=c_header_test, module=1, total=1, ok=%d, ng=%d, exception=0\n", ok, 1 - ok);
	return ok ? 0 : 1;
}
