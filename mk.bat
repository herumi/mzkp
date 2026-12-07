@echo off
call "%~dp0setvar.bat"
rem usage: mk.bat <source file> [extra options]   : build test\x.cpp or sample\x.cpp to bin\x.exe (static %MCL_DIR%\lib\mcl256.lib and lib\mzkp.lib)
rem        mk.bat all                               : build all the tests and samples
rem        mk.bat test                              : build and run all the tests
rem set USE_CLANG=2 (mklib clang=2 leaves it) to compile with clang-cl instead of cl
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
set LIBS=lib\mzkp.lib "%MCL_DIR%\lib\mcl256.lib"
set TEST_SRC=r1cs_test poseidon_test nifs_test cs_test gadget_test nova_test mzkp_c_test spartan_test compressed_test hyperkzg_test ppsnark_test direct_test circom_test logup_test matmul_test dense_test mlp_test cnn_test zkcnn_test groth16_test groth16_c_test
set SAMPLE_SRC=hashchain
if not exist bin mkdir bin
if not exist obj mkdir obj

if "%1"=="" (
  echo "mk <source file> [extra options] | mk all | mk test"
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
    echo bin\%%i.exe
    bin\%%i.exe | findstr "ctest:name"
  )
  goto exit
)
call :build %1 %2 %3 %4
goto exit

:build
set SRC=%1
set EXE=%SRC:.cpp=.exe%
set EXE=%EXE:.c=.exe%
set EXE=%EXE:test\=bin\%
set EXE=%EXE:sample\=bin\%
echo %CXX% %LOCAL_CFLAGS% %1 %2 %3 %4 /Fo:obj\ /Fe:%EXE% %LIBS% /link %LOCAL_LDFLAGS%
     %CXX% %LOCAL_CFLAGS% %1 %2 %3 %4 /Fo:obj\ /Fe:%EXE% %LIBS% /link %LOCAL_LDFLAGS%
exit /b

:exit
