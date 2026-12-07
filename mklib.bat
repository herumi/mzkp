@echo off
rem usage: mklib.bat [-bls12] [clang=(0|1|2)]
rem builds lib\mcl256.lib of %MCL_DIR% by the mklib.bat of mcl with -256 -grumpkin (MCL_FP_BIT=256, MCL_USE_GRUMPKIN=1, static; obj256\ and lib\mcl256.lib under %MCL_DIR%), then lib\mzkp.lib (the C API: mzkp.h and groth16.h) in this folder
rem -bls12 : BLS12-381 without the partner curve. builds lib\mcl.lib of %MCL_DIR% (MCL_FP_BIT=384 MCL_FR_BIT=256), then lib381\mzkp.lib (the C API of Groth16 only) and lib381\mclbbs.lib (src\bbs.cpp of mcl, for mzkp/bbs.hpp) in this folder
rem clang=... is passed to the mklib.bat of mcl; USE_CLANG remains in the environment so that a following mk.bat uses the same compiler
set MZKP_BLS12=0
if "%1"=="-bls12" set MZKP_BLS12=1
call "%~dp0setvar.bat"
echo MCL_DIR=%MCL_DIR%
set MCL_MKLIB_OPT=-256 -grumpkin
if "%MZKP_BLS12%"=="1" set MCL_MKLIB_OPT=
pushd "%MCL_DIR%"
rem the mklib.bat of mcl ignores -bls12
call "%MCL_DIR%\mklib.bat" %MCL_MKLIB_OPT% %*
set RET=%ERRORLEVEL%
popd
if not "%RET%"=="0" exit /b %RET%
rem the setvar.bat of mcl has overwritten CFLAGS etc.
call "%~dp0setvar.bat"
if not exist "%MCL_DIR%\lib\mcl%MCL_SUF%.lib" (
  echo %MCL_DIR%\lib\mcl%MCL_SUF%.lib is not built : the mklib.bat of %MCL_DIR% needs the -256 option ^(mcl after v4.43^). set MCL_DIR=..\mcl to use a newer checkout.
  exit /b 1
)
if "%USE_CLANG%"=="2" (
  set CXX=clang-cl
  set LOCAL_CFLAGS=%CLANG_CFLAGS%
) else (
  set CXX=cl
  set LOCAL_CFLAGS=%CFLAGS%
)
set LOCAL_CFLAGS=%LOCAL_CFLAGS% /DMCL_DONT_EXPORT
set OBJ_DIR=obj%MZKP_SUF%
set LIB_DIR=lib%MZKP_SUF%
echo CXX=%CXX%
echo CFLAGS=%LOCAL_CFLAGS%
if not exist %OBJ_DIR% mkdir %OBJ_DIR%
if not exist %LIB_DIR% mkdir %LIB_DIR%
if not exist bin%MZKP_SUF% mkdir bin%MZKP_SUF%
rem mzkp.cpp (the IVC) needs the partner curve
set MZKP_OBJ=%OBJ_DIR%\mzkp_groth16.obj
if not "%MZKP_BLS12%"=="1" (
  set MZKP_OBJ=%OBJ_DIR%\mzkp.obj %MZKP_OBJ%
  %CXX% /c %LOCAL_CFLAGS% src\mzkp.cpp /Fo%OBJ_DIR%\mzkp.obj
)
%CXX% /c %LOCAL_CFLAGS% src\mzkp_groth16.cpp /Fo%OBJ_DIR%\mzkp_groth16.obj
del /q %LIB_DIR%\mzkp.lib 2>nul
echo lib /nologo /OUT:%LIB_DIR%\mzkp.lib /Brepro /nodefaultlib %MZKP_OBJ%
lib /nologo /OUT:%LIB_DIR%\mzkp.lib /Brepro /nodefaultlib %MZKP_OBJ%
if not "%MZKP_BLS12%"=="1" goto exit
rem the BBS signature of mcl (BLS12-381 only). mcl before the commitment extension of bbs does not have what mzkp/bbs.hpp needs.
del /q %LIB_DIR%\mclbbs.lib 2>nul
if not exist "%MCL_DIR%\src\bbs.cpp" (
  echo %MCL_DIR%\src\bbs.cpp is not found : %LIB_DIR%\mclbbs.lib is not built. set MCL_DIR=..\mcl to use a newer checkout.
  exit /b 1
)
%CXX% /c %LOCAL_CFLAGS% "%MCL_DIR%\src\bbs.cpp" /Fo%OBJ_DIR%\bbs.obj
echo lib /nologo /OUT:%LIB_DIR%\mclbbs.lib /Brepro /nodefaultlib %OBJ_DIR%\bbs.obj
lib /nologo /OUT:%LIB_DIR%\mclbbs.lib /Brepro /nodefaultlib %OBJ_DIR%\bbs.obj

:exit
