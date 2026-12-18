MCL_DIR?=./src/mcl
# GMP is not used (mcl has its own big integers), then do not link it. MCL_USE_GMP=1 turns it on.
MCL_USE_GMP_LIB?=0
include $(MCL_DIR)/common.mk

# the cycle of the curves : 1 = BN254 and Grumpkin, 2 = BN382 and Grumpkin382 (see include/mzkp/config.hpp)
# 0 = no cycle (only one pairing curve : BN254, BN382 if MCL_FP_BIT=384, BLS12-381 if MCL_FP_BIT=384 MCL_FR_BIT=256). The IVC and its C API (mzkp.h) are not built. The C API of Groth16 (groth16.h) is built except for BN382.
# Each configuration has its own library and directories, so they can be built side by side (make all_libs).
MCL_USE_GRUMPKIN?=1
ifeq ($(MCL_USE_GRUMPKIN),2)
  MCL_FP_BIT=384
  MCL_FR_BIT=384
else ifeq ($(MCL_USE_GRUMPKIN),0)
  MCL_FP_BIT?=256
  MCL_FR_BIT?=$(MCL_FP_BIT)
else
  MCL_FP_BIT=256
  MCL_FR_BIT=256
endif
# the name of the configuration: 256 (BN254 / Grumpkin), 384_256 (BLS12-381), 384 (BN382 / Grumpkin382)
# 256_g0 and 384_g0 are BN254 and BN382 without the partner curve
ifeq ($(MCL_FP_BIT),$(MCL_FR_BIT))
  MZKP_SUF=$(MCL_FP_BIT)
else
  MZKP_SUF=$(MCL_FP_BIT)_$(MCL_FR_BIT)
endif
ifeq ($(MCL_USE_GRUMPKIN)_$(MCL_FP_BIT)_$(MCL_FR_BIT),0_384_256)
  MZKP_BLS12=1
else ifeq ($(MCL_USE_GRUMPKIN),0)
  MZKP_SUF:=$(MZKP_SUF)_g0
endif
# the objects and the executable files of the default configuration (256) are in obj/ and bin/, the others in obj$(MZKP_SUF)/ and bin$(MZKP_SUF)/
ifeq ($(MZKP_SUF),256)
  MZKP_DIR_SUF=
else
  MZKP_DIR_SUF=$(MZKP_SUF)
endif

LIB_DIR=lib
OBJ_DIR=obj$(MZKP_DIR_SUF)
EXE_DIR=bin$(MZKP_DIR_SUF)

CFLAGS+=-std=c++17
CFLAGS+=-DMCL_FP_BIT=$(MCL_FP_BIT) -DMCL_FR_BIT=$(MCL_FR_BIT) -DMCL_USE_GRUMPKIN=$(MCL_USE_GRUMPKIN)
CFLAGS+=-I ./include -I $(MCL_DIR)/include
CFLAGS+=$(CFLAGS_OPT_USER)
LDFLAGS+=-lpthread

# libmcl.a is built by mcl/Makefile in a directory for each configuration (see mcl/use_mcl.mk)
MCL_BUILD_DIR=$(OBJ_DIR)/mcl
MCL_MAKE_OPT=MCL_FP_BIT=$(MCL_FP_BIT) MCL_FR_BIT=$(MCL_FR_BIT) MCL_USE_GRUMPKIN=$(MCL_USE_GRUMPKIN)
# these are in CFLAGS
MCL_DEFS_EXCLUDE=-DMCL_FP_BIT=% -DMCL_FR_BIT=% -DMCL_USE_GRUMPKIN=%
# MCL_LIB is $(MCL_BUILD_DIR)/libmcl.a and MCL_DEFS is $(MCL_BUILD_DIR)/defs.txt
include $(MCL_DIR)/use_mcl.mk
# the directory to extract the objects of libmcl.a
MCL_EXT_DIR=$(MCL_BUILD_DIR)/ext

# libmzkp$(MZKP_SUF).a is the only library to link. It contains
# - libmcl.a (with the C API mclBn_* of MCL_FP_BIT)
# - the C API of mzkp: mzkp.h (the IVC, needs the 2-cycle) and groth16.h (Groth16, BN254 and BLS12-381)
# - the BBS signature of mcl (mcl/bbs.h) for bbs.hpp (BLS12-381 only)
MZKP_LIB=$(LIB_DIR)/libmzkp$(MZKP_SUF).a
MZKP_OBJ=
ifneq ($(MCL_USE_GRUMPKIN),0)
  MZKP_OBJ+=$(OBJ_DIR)/mzkp.o
endif
ifneq ($(MCL_FR_BIT),384)
  MZKP_OBJ+=$(OBJ_DIR)/mzkp_groth16.o
endif
ifeq ($(MZKP_BLS12),1)
  MZKP_OBJ+=$(OBJ_DIR)/bbs.o
endif

TEST_SRC=r1cs_test.cpp poseidon_test.cpp nifs_test.cpp cs_test.cpp gadget_test.cpp nova_test.cpp mzkp_c_test.cpp spartan_test.cpp compressed_test.cpp hyperkzg_test.cpp ppsnark_test.cpp direct_test.cpp circom_test.cpp sha256_test.cpp logup_test.cpp matmul_test.cpp dense_test.cpp mlp_test.cpp cnn_test.cpp zkcnn_test.cpp pbkdf2_test.cpp chacha20_test.cpp bignum_test.cpp poly1305_test.cpp chacha20poly1305_test.cpp aes_test.cpp jpki_test.cpp hidden_test.cpp zksnark_test.cpp groth16_test.cpp groth16_c_test.cpp
SAMPLE_SRC=hashchain.cpp sha256.cpp pbkdf2.cpp gen_ptau.cpp
# the data of circom_test.cpp are those of BN254
ifeq ($(MCL_FP_BIT),384)
  TEST_SRC:=$(filter-out circom_test.cpp,$(TEST_SRC))
endif
# groth16.hpp supports BN254 and BLS12-381 (not BN382)
ifeq ($(MCL_FR_BIT),384)
  TEST_SRC:=$(filter-out groth16_test.cpp groth16_c_test.cpp,$(TEST_SRC))
endif
# the IVC (nova.hpp, compressed.hpp, pbkdf2.hpp, the gadgets of the partner curve) and the C API need the 2-cycle
ifeq ($(MCL_USE_GRUMPKIN),0)
  TEST_SRC:=$(filter-out nova_test.cpp compressed_test.cpp mzkp_c_test.cpp gadget_test.cpp pbkdf2_test.cpp,$(TEST_SRC))
  SAMPLE_SRC:=$(filter-out hashchain.cpp pbkdf2.cpp,$(SAMPLE_SRC))
endif
# c_header_test.c is compiled as C11 to check that the C headers (mzkp.h, groth16.h) are valid C
# BN382 without the partner curve has neither of them
ifneq ($(MCL_USE_GRUMPKIN)_$(MCL_FR_BIT),0_384)
  TEST_SRC+=c_header_test.c
endif
TEST_EXE=$(addprefix $(EXE_DIR)/,$(addsuffix .exe,$(basename $(TEST_SRC))))
SAMPLE_EXE=$(addprefix $(EXE_DIR)/,$(SAMPLE_SRC:.cpp=.exe))

all: $(MZKP_LIB)

# the libraries of the three configurations: libmzkp256.a, libmzkp384_256.a, libmzkp384.a
all_libs:
	$(MAKE) all MCL_USE_GRUMPKIN=1 MCL_FP_BIT=256 MCL_FR_BIT=256
	$(MAKE) all MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256
	$(MAKE) all MCL_USE_GRUMPKIN=2 MCL_FP_BIT=384 MCL_FR_BIT=384

# A static library can't contain another one, then extract the objects of libmcl.a.
$(MZKP_LIB): $(MZKP_OBJ) $(MCL_LIB)
	@$(MKDIR) $(LIB_DIR)
	$(RM) $(MCL_EXT_DIR) $@
	$(MKDIR) $(MCL_EXT_DIR)
	cd $(MCL_EXT_DIR) && $(AR) x $(abspath $(MCL_LIB))
	$(AR) $(ARFLAGS) $@ $(MZKP_OBJ) $(MCL_EXT_DIR)/*.o

# The sources are compiled with the same -D options as libmcl.a.
$(OBJ_DIR)/%.o: src/%.cpp $(MCL_DEFS)
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) `cat $(MCL_DEFS)` -MMD -MP -MF $(@:.o=.d)

$(OBJ_DIR)/%.o: test/%.cpp $(MCL_DEFS)
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) `cat $(MCL_DEFS)` -MMD -MP -MF $(@:.o=.d)

$(OBJ_DIR)/%.o: test/%.c $(MCL_DEFS)
	@$(MKDIR) $(OBJ_DIR)
	$(CC) -std=c11 -Wall -Wextra -pedantic -c $< -o $@ -I ./include -I $(MCL_DIR)/include -DMCL_FP_BIT=$(MCL_FP_BIT) -DMCL_FR_BIT=$(MCL_FR_BIT) -DMCL_USE_GRUMPKIN=$(MCL_USE_GRUMPKIN) -MMD -MP -MF $(@:.o=.d)

$(OBJ_DIR)/%.o: sample/%.cpp $(MCL_DEFS)
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) `cat $(MCL_DEFS)` -MMD -MP -MF $(@:.o=.d)

$(OBJ_DIR)/bbs.o: $(MCL_DIR)/src/bbs.cpp $(MCL_DEFS)
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) `cat $(MCL_DEFS)` -MMD -MP -MF $(@:.o=.d)

$(EXE_DIR)/%.exe: $(OBJ_DIR)/%.o $(MZKP_LIB)
	@$(MKDIR) $(EXE_DIR)
	$(CXX) $< -o $@ $(MZKP_LIB) $(LDFLAGS)

sample: $(SAMPLE_EXE)

# Run all the tests (in parallel with make -j) even if some of them fail, then show the output of the failed ones and list them.
# The output of each test is in $(OBJ_DIR)/*_test.log and the exit code is in $(OBJ_DIR)/*_test.ret.
# The failed tests are also shown as annotations on GitHub Actions.
TEST_NAME=$(basename $(notdir $(TEST_EXE)))
RUN_TEST=$(addprefix run_,$(TEST_NAME))
$(RUN_TEST): run_%: $(EXE_DIR)/%.exe
	@echo "start $<"; \
	log=$(OBJ_DIR)/$*.log; \
	$< > $$log 2>&1; ret=$$?; \
	grep "ctest:name" $$log || { echo "$<: no result"; [ $$ret -ne 0 ] || ret=1; }; \
	echo $$ret > $(OBJ_DIR)/$*.ret

test: $(RUN_TEST)
	@fail=""; \
	for i in $(TEST_NAME); do \
		ret=`cat $(OBJ_DIR)/$$i.ret`; \
		if [ "$$ret" = 0 ]; then continue; fi; \
		echo "---- output of $$i (exit code $$ret)"; \
		cat $(OBJ_DIR)/$$i.log; \
		echo "---- end of $$i"; \
		if [ -n "$$GITHUB_ACTIONS" ]; then echo "::error title=test failed::$$i (exit code $$ret)"; fi; \
		fail="$$fail $$i"; \
	done; \
	if [ -n "$$fail" ]; then echo "FAILED:$$fail"; exit 1; fi; \
	echo "all tests passed"

# remove the files of all the configurations (libmcl.a is in obj*/mcl)
clean:
	$(RM) obj obj256_g0 obj384_256 obj384 obj384_g0 bin bin256_g0 bin384_256 bin384 bin384_g0 $(LIB_DIR)

-include $(wildcard $(OBJ_DIR)/*.d)

.PHONY: all all_libs test sample clean $(RUN_TEST)

# don't remove the objects of the tests and the samples automatically
.SECONDARY:
