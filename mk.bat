@echo off
rem usage: mk.bat [-bls12] <source file> [extra options]   : build test\x.cpp or sample\x.cpp to bin\x.exe (static %MCL_DIR%\lib\mcl256.lib and lib\mzkp.lib)
rem        mk.bat [-bls12] all                               : build all the tests and samples
rem        mk.bat [-bls12] test                              : build and run all the tests
rem -bls12 : BLS12-381 without the partner curve (after mklib.bat -bls12). builds to bin381\x.exe with obj381\ (static %MCL_DIR%\lib\mcl.lib, lib381\mzkp.lib and lib381\mclbbs.lib)
rem set USE_CLANG=2 (mklib clang=2 leaves it) to compile with clang-cl instead of cl
set MZKP_BLS12=0
if "%1"=="-bls12" set MZKP_BLS12=1
if "%1"=="-bls12" shift
call "%~dp0setvar.bat"
if "%USE_CLANG%"=="2" (
  set CXX=clang-cl
  set LOCAL_CFLAGS=%CLANG_CFLAGS%
  set LOCAL_LDFLAGS=%LDFLAGS% %CLANG_RT_LIB%
) else (
  set CXX=cl
  set LOCAL_CFLAGS=%CFLAGS%
  set LOCAL_LDFLAGS=%LDFLAGS%
)
set LOCAL_CFLAGS=%LOCAL_CFLAGS% /DMCL_DONT_EXPORT
set OBJ_DIR=obj%MZKP_SUF%
set EXE_DIR=bin%MZKP_SUF%
set LIBS=lib%MZKP_SUF%\mzkp.lib "%MCL_DIR%\lib\mcl%MCL_SUF%.lib"
set TEST_SRC=r1cs_test poseidon_test nifs_test cs_test gadget_test nova_test mzkp_c_test spartan_test compressed_test hyperkzg_test ppsnark_test direct_test circom_test logup_test matmul_test dense_test mlp_test cnn_test zkcnn_test groth16_test groth16_c_test
set SAMPLE_SRC=hashchain
rem BLS12-381 : the same tests as make MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256 (no IVC, no circom_test)
if "%MZKP_BLS12%"=="1" (
  set LIBS=lib381\mzkp.lib lib381\mclbbs.lib "%MCL_DIR%\lib\mcl%MCL_SUF%.lib"
  set TEST_SRC=r1cs_test poseidon_test nifs_test cs_test spartan_test hyperkzg_test ppsnark_test direct_test sha256_test logup_test matmul_test dense_test mlp_test cnn_test zkcnn_test chacha20_test bignum_test poly1305_test chacha20poly1305_test aes_test jpki_test hidden_test zksnark_test groth16_test groth16_c_test
  set SAMPLE_SRC=sha256 gen_ptau
)
if not exist %EXE_DIR% mkdir %EXE_DIR%
if not exist %OBJ_DIR% mkdir %OBJ_DIR%

if "%1"=="" (
  echo "mk [-bls12] <source file> [extra options] | mk [-bls12] all | mk [-bls12] test"
  goto exit
)
if "%1"=="all" (
  for %%i in (%TEST_SRC%) do call :build test\%%i.cpp
  for %%i in (%SAMPLE_SRC%) do call :build sample\%%i.cpp
  goto exit
)
if "%1"=="test" (
  for %%i in (%TEST_SRC%) do call :build test\%%i.cpp
  for %%i in (%TEST_SRC%) do (
    echo %EXE_DIR%\%%i.exe
    %EXE_DIR%\%%i.exe | findstr "ctest:name"
  )
  goto exit
)
call :build %1 %2 %3 %4
goto exit

:build
set SRC=%1
set EXE=%SRC:.cpp=.exe%
set EXE=%EXE:.c=.exe%
call set EXE=%%EXE:test\=%EXE_DIR%\%%
call set EXE=%%EXE:sample\=%EXE_DIR%\%%
echo %CXX% %LOCAL_CFLAGS% %1 %2 %3 %4 /Fo:%OBJ_DIR%\ /Fe:%EXE% %LIBS% /link %LOCAL_LDFLAGS%
     %CXX% %LOCAL_CFLAGS% %1 %2 %3 %4 /Fo:%OBJ_DIR%\ /Fe:%EXE% %LIBS% /link %LOCAL_LDFLAGS%
exit /b

:exit
