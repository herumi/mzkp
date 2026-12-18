@echo off
rem usage: mklib.bat [-bls12|-384] [clang=(0|1|2)]
rem builds one library lib\mzkp%MZKP_SUF%.lib which contains mcl (built by the mklib.bat of %MCL_DIR%, static) and the C API of mzkp, the same as lib/libmzkp*.a of Makefile
rem (no option): lib\mzkp256.lib. BN254 and Grumpkin. mcl256.lib (-256 -grumpkin), mzkp.h (the IVC) and groth16.h
rem -bls12: lib\mzkp384_256.lib. BLS12-381 without the partner curve. mcl.lib (MCL_FP_BIT=384 MCL_FR_BIT=256), groth16.h and the BBS signature of mcl (src\bbs.cpp, for mzkp/bbs.hpp)
rem -384: lib\mzkp384.lib. BN382 and Grumpkin382. mcl384.lib (-grumpkin382) and mzkp.h (the IVC)
rem clang=... is passed to the mklib.bat of mcl; USE_CLANG remains in the environment so that a following mk.bat uses the same compiler
set MZKP_SUF=256
if "%1"=="-bls12" set MZKP_SUF=384_256
if "%1"=="-384" set MZKP_SUF=384
call "%~dp0setvar.bat"
echo MCL_DIR=%MCL_DIR%
set MCL_MKLIB_OPT=-256 -grumpkin
if "%MZKP_SUF%"=="384_256" set MCL_MKLIB_OPT=
if "%MZKP_SUF%"=="384" set MCL_MKLIB_OPT=-grumpkin382
pushd "%MCL_DIR%"
rem the mklib.bat of mcl ignores -bls12 and -384
call "%MCL_DIR%\mklib.bat" %MCL_MKLIB_OPT% %*
set RET=%ERRORLEVEL%
popd
if not "%RET%"=="0" exit /b %RET%
rem the setvar.bat of mcl has overwritten CFLAGS etc.
call "%~dp0setvar.bat"
set MCL_LIB=%MCL_DIR%\lib\mcl%MCL_SUF%.lib
if not exist "%MCL_LIB%" (
  echo %MCL_LIB% is not built: the mklib.bat of %MCL_DIR% may be too old. set MCL_DIR=..\mcl to use a newer checkout.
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
set OBJ_DIR=obj%MZKP_DIR_SUF%
set LIB_DIR=lib
set MZKP_LIB=%LIB_DIR%\mzkp%MZKP_SUF%.lib
echo CXX=%CXX%
echo CFLAGS=%LOCAL_CFLAGS%
if not exist %OBJ_DIR% mkdir %OBJ_DIR%
if not exist %LIB_DIR% mkdir %LIB_DIR%
if not exist bin%MZKP_DIR_SUF% mkdir bin%MZKP_DIR_SUF%
del /q %MZKP_LIB% 2>nul
rem the objects are the same as MZKP_OBJ of Makefile
rem mzkp_common.cpp (mzkp/common.h) is in every library
set MZKP_OBJ=%OBJ_DIR%\mzkp_common.obj
%CXX% /c %LOCAL_CFLAGS% src\mzkp_common.cpp /Fo%OBJ_DIR%\mzkp_common.obj
if errorlevel 1 exit /b 1
rem mzkp.cpp (the IVC) needs the partner curve
if "%MZKP_SUF%"=="384_256" goto skip_ivc
set MZKP_OBJ=%MZKP_OBJ% %OBJ_DIR%\mzkp.obj
%CXX% /c %LOCAL_CFLAGS% src\mzkp.cpp /Fo%OBJ_DIR%\mzkp.obj
if errorlevel 1 exit /b 1
:skip_ivc
rem groth16.hpp supports BN254 and BLS12-381 (not BN382)
if "%MZKP_SUF%"=="384" goto skip_groth16
set MZKP_OBJ=%MZKP_OBJ% %OBJ_DIR%\mzkp_groth16.obj
%CXX% /c %LOCAL_CFLAGS% src\mzkp_groth16.cpp /Fo%OBJ_DIR%\mzkp_groth16.obj
if errorlevel 1 exit /b 1
:skip_groth16
rem the BBS signature of mcl (BLS12-381 only). mcl before the commitment extension of bbs does not have what mzkp/bbs.hpp needs.
if not "%MZKP_SUF%"=="384_256" goto skip_bbs
if not exist "%MCL_DIR%\src\bbs.cpp" (
  echo %MCL_DIR%\src\bbs.cpp is not found: %MZKP_LIB% is not built. set MCL_DIR=..\mcl to use a newer checkout.
  exit /b 1
)
set MZKP_OBJ=%MZKP_OBJ% %OBJ_DIR%\bbs.obj
%CXX% /c %LOCAL_CFLAGS% "%MCL_DIR%\src\bbs.cpp" /Fo%OBJ_DIR%\bbs.obj
if errorlevel 1 exit /b 1
:skip_bbs
rem lib takes a .lib as an input and copies its objects, so mcl is merged without extracting it
echo lib /nologo /OUT:%MZKP_LIB% /Brepro /nodefaultlib %MZKP_OBJ% "%MCL_LIB%"
lib /nologo /OUT:%MZKP_LIB% /Brepro /nodefaultlib %MZKP_OBJ% "%MCL_LIB%"
