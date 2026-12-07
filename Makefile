MCL_DIR?=./src/mcl
include $(MCL_DIR)/common.mk

# the cycle of the curves : 1 = BN254 and Grumpkin, 2 = BN382 and Grumpkin382 (see include/mzkp/config.hpp)
# 0 = no cycle (only one pairing curve : BN254, BN382 if MCL_FP_BIT=384, BLS12-381 if MCL_FP_BIT=384 MCL_FR_BIT=256). The IVC and its C API (mzkp.h) are not built. The C API of Groth16 (groth16.h) is built except for BN382.
# (to switch it, run make clean mcl_clean first or give another LIB_DIR / OBJ_DIR / EXE_DIR and MCL_LIB)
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
# libmcl.a also contains the C API (mclBn_*) of MCL_FP_BIT
MCL_LIB?=$(MCL_DIR)/lib/libmcl.a
# bbs.hpp (BLS12-381 only) needs the BBS signature of mcl
MCL_BBS_LIB?=$(MCL_DIR)/lib/libmclbbs384_256.a
MCL_LIBS=$(MCL_LIB)
ifeq ($(MCL_FP_BIT)_$(MCL_FR_BIT),384_256)
  MCL_LIBS=$(MCL_BBS_LIB) $(MCL_LIB)
endif

LIB_DIR=lib
OBJ_DIR=obj
EXE_DIR=bin

CFLAGS+=-std=c++17
CFLAGS+=-DMCL_FP_BIT=$(MCL_FP_BIT) -DMCL_FR_BIT=$(MCL_FR_BIT) -DMCL_USE_GRUMPKIN=$(MCL_USE_GRUMPKIN)
CFLAGS+=-I ./include -I $(MCL_DIR)/include
CFLAGS+=$(CFLAGS_OPT_USER)
LDFLAGS+=-lpthread

# libmzkp.a is the C API: mzkp.h (the IVC, needs the 2-cycle) and groth16.h (Groth16, BN254 and BLS12-381)
MZKP_LIB=$(LIB_DIR)/libmzkp.a
MZKP_OBJ=
ifneq ($(MCL_USE_GRUMPKIN),0)
  MZKP_OBJ+=$(OBJ_DIR)/mzkp.o
endif
ifneq ($(MCL_FR_BIT),384)
  MZKP_OBJ+=$(OBJ_DIR)/mzkp_groth16.o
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
TEST_EXE=$(addprefix $(EXE_DIR)/,$(TEST_SRC:.cpp=.exe))
SAMPLE_EXE=$(addprefix $(EXE_DIR)/,$(SAMPLE_SRC:.cpp=.exe))

ifeq ($(MZKP_OBJ),)
all:
	@echo "MCL_USE_GRUMPKIN=0 with BN382: header only (no C API)"
else
all: $(MZKP_LIB)
endif

$(MCL_LIB):
	$(MAKE) -C $(MCL_DIR) lib/libmcl.a MCL_FP_BIT=$(MCL_FP_BIT) MCL_FR_BIT=$(MCL_FR_BIT) MCL_USE_GRUMPKIN=$(MCL_USE_GRUMPKIN)

$(MCL_BBS_LIB):
	$(MAKE) -C $(MCL_DIR) lib/libmclbbs384_256.a MCL_FP_BIT=$(MCL_FP_BIT) MCL_FR_BIT=$(MCL_FR_BIT) MCL_USE_GRUMPKIN=$(MCL_USE_GRUMPKIN)

$(MZKP_LIB): $(MZKP_OBJ)
	$(MKDIR) $(LIB_DIR)
	$(AR) $(ARFLAGS) $@ $(MZKP_OBJ)

$(OBJ_DIR)/%.o: src/%.cpp
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) -MMD -MP -MF $(@:.o=.d)

$(OBJ_DIR)/%.o: test/%.cpp
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) -MMD -MP -MF $(@:.o=.d)

$(OBJ_DIR)/%.o: sample/%.cpp
	@$(MKDIR) $(OBJ_DIR)
	$(CXX) -c $< -o $@ $(CFLAGS) -MMD -MP -MF $(@:.o=.d)

$(EXE_DIR)/%.exe: $(OBJ_DIR)/%.o $(MCL_LIBS)
	@$(MKDIR) $(EXE_DIR)
	$(CXX) $< -o $@ $(MCL_LIBS) $(LDFLAGS)

$(EXE_DIR)/mzkp_c_test.exe: $(OBJ_DIR)/mzkp_c_test.o $(MZKP_LIB) $(MCL_LIB)
	@$(MKDIR) $(EXE_DIR)
	$(CXX) $< -o $@ $(MZKP_LIB) $(MCL_LIB) $(LDFLAGS)

$(EXE_DIR)/groth16_c_test.exe: $(OBJ_DIR)/groth16_c_test.o $(MZKP_LIB) $(MCL_LIB)
	@$(MKDIR) $(EXE_DIR)
	$(CXX) $< -o $@ $(MZKP_LIB) $(MCL_LIB) $(LDFLAGS)

sample: $(SAMPLE_EXE)

test: $(TEST_EXE)
	@sh -ec 'for i in $(TEST_EXE); do echo $$i; $$i | grep "ctest:name"; done'

clean:
	$(RM) $(OBJ_DIR) $(LIB_DIR) $(EXE_DIR)

mcl_clean:
	$(MAKE) -C $(MCL_DIR) clean

-include $(wildcard $(OBJ_DIR)/*.d)

.PHONY: all test sample clean mcl_clean
