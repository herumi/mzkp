@echo off
rem usage: mklib.bat [clang=(0|1|2)]
rem builds lib\mcl256.lib of %MCL_DIR% by the mklib.bat of mcl with -256 -grumpkin (MCL_FP_BIT=256, MCL_USE_GRUMPKIN=1, static ; obj256\ and lib\mcl256.lib under %MCL_DIR%), then lib\mzkp.lib (the C API: mzkp.h and groth16.h) in this folder
rem clang=... is passed to the mklib.bat of mcl ; USE_CLANG remains in the environment so that a following mk.bat uses the same compiler
call "%~dp0setvar.bat"
echo MCL_DIR=%MCL_DIR%
pushd "%MCL_DIR%"
call "%MCL_DIR%\mklib.bat" -256 -grumpkin %*
set RET=%ERRORLEVEL%
popd
if not "%RET%"=="0" exit /b %RET%
if not exist "%MCL_DIR%\lib\mcl256.lib" (
  echo %MCL_DIR%\lib\mcl256.lib is not built : the mklib.bat of %MCL_DIR% needs the -256 option ^(mcl after v4.43^). set MCL_DIR=..\mcl to use a newer checkout.
  exit /b 1
)
rem the setvar.bat of mcl has overwritten CFLAGS etc.
call "%~dp0setvar.bat"
if "%USE_CLANG%"=="2" (
  set CXX=clang-cl
  set LOCAL_CFLAGS=%CLANG_CFLAGS%
) else (
  set CXX=cl
  set LOCAL_CFLAGS=%CFLAGS%
)
set LOCAL_CFLAGS=%LOCAL_CFLAGS% /DMCL_DONT_EXPORT
echo CXX=%CXX%
echo CFLAGS=%LOCAL_CFLAGS%
if not exist obj mkdir obj
if not exist lib mkdir lib
if not exist bin mkdir bin
%CXX% /c %LOCAL_CFLAGS% src\mzkp.cpp /Foobj\mzkp.obj
%CXX% /c %LOCAL_CFLAGS% src\mzkp_groth16.cpp /Foobj\mzkp_groth16.obj
del /q lib\mzkp.lib 2>nul
echo lib /nologo /OUT:lib\mzkp.lib /Brepro /nodefaultlib obj\mzkp.obj obj\mzkp_groth16.obj
lib /nologo /OUT:lib\mzkp.lib /Brepro /nodefaultlib obj\mzkp.obj obj\mzkp_groth16.obj
