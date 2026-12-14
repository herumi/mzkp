@echo off
rem usage: mk.bat [-bls12|-384] <source file> [extra options]   : build test\x.cpp or sample\x.cpp to bin\x.exe (static, links only lib\mzkp256.lib)
rem        mk.bat [-bls12|-384] all                               : build all the tests and samples
rem        mk.bat [-bls12|-384] test                              : build and run all the tests
rem -bls12: BLS12-381 without the partner curve (after mklib.bat -bls12). builds to bin384_256\x.exe with obj384_256\ and lib\mzkp384_256.lib
rem -384: BN382 and Grumpkin382 (after mklib.bat -384). builds to bin384\x.exe with obj384\ and lib\mzkp384.lib
rem set USE_CLANG=2 (mklib clang=2 leaves it) to compile with clang-cl instead of cl
set MZKP_SUF=256
if "%1"=="-bls12" set MZKP_SUF=384_256
if "%1"=="-384" set MZKP_SUF=384
if "%1"=="-bls12" shift
if "%1"=="-384" shift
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
set OBJ_DIR=obj%MZKP_DIR_SUF%
set EXE_DIR=bin%MZKP_DIR_SUF%
rem the only library to link (it contains mcl)
set LIBS=lib\mzkp%MZKP_SUF%.lib
rem the lists are the same as TEST_SRC and SAMPLE_SRC of Makefile
set TEST_SRC=r1cs_test poseidon_test nifs_test cs_test gadget_test nova_test mzkp_c_test spartan_test compressed_test hyperkzg_test ppsnark_test direct_test circom_test sha256_test logup_test matmul_test dense_test mlp_test cnn_test zkcnn_test pbkdf2_test chacha20_test bignum_test poly1305_test chacha20poly1305_test aes_test jpki_test hidden_test zksnark_test groth16_test groth16_c_test
set SAMPLE_SRC=hashchain sha256 pbkdf2 gen_ptau
rem BLS12-381: no IVC (nova_test, compressed_test, mzkp_c_test, gadget_test, pbkdf2_test), no circom_test (the data are those of BN254)
if "%MZKP_SUF%"=="384_256" (
  set TEST_SRC=r1cs_test poseidon_test nifs_test cs_test spartan_test hyperkzg_test ppsnark_test direct_test sha256_test logup_test matmul_test dense_test mlp_test cnn_test zkcnn_test chacha20_test bignum_test poly1305_test chacha20poly1305_test aes_test jpki_test hidden_test zksnark_test groth16_test groth16_c_test
  set SAMPLE_SRC=sha256 gen_ptau
)
rem BN382: no circom_test, no Groth16 (groth16_test, groth16_c_test)
if "%MZKP_SUF%"=="384" (
  set TEST_SRC=r1cs_test poseidon_test nifs_test cs_test gadget_test nova_test mzkp_c_test spartan_test compressed_test hyperkzg_test ppsnark_test direct_test sha256_test logup_test matmul_test dense_test mlp_test cnn_test zkcnn_test pbkdf2_test chacha20_test bignum_test poly1305_test chacha20poly1305_test aes_test jpki_test hidden_test zksnark_test
)
if not exist %EXE_DIR% mkdir %EXE_DIR%
if not exist %OBJ_DIR% mkdir %OBJ_DIR%

if "%1"=="" (
  echo "mk [-bls12|-384] <source file> [extra options] | mk [-bls12|-384] all | mk [-bls12|-384] test"
  goto exit
)
if not exist %LIBS% (
  echo %LIBS% is not found: run mklib.bat with the same option
  exit /b 1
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
    if exist %EXE_DIR%\%%i.exe (
      %EXE_DIR%\%%i.exe | findstr "ctest:name"
    ) else (
      echo build error
    )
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
rem remove the old one so that a build error does not leave a stale exe to run
if exist %EXE% del /q %EXE%
echo %CXX% %LOCAL_CFLAGS% %1 %2 %3 %4 /Fo:%OBJ_DIR%\ /Fe:%EXE% %LIBS% /link %LOCAL_LDFLAGS%
     %CXX% %LOCAL_CFLAGS% %1 %2 %3 %4 /Fo:%OBJ_DIR%\ /Fe:%EXE% %LIBS% /link %LOCAL_LDFLAGS%
exit /b

:exit
