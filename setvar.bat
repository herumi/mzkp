@echo off
rem common variables for mklib.bat / mk.bat of mzkp: MCL_DIR, then the CFLAGS etc. of the setvar.bat of mcl plus the options of mzkp
rem MZKP_SUF (mklib.bat / mk.bat set it by their option): the name of the configuration, the same as Makefile
rem   256 (no option): BN254 and Grumpkin (MCL_FP_BIT=256 MCL_FR_BIT=256 MCL_USE_GRUMPKIN=1)
rem   384_256 (-bls12): BLS12-381 without the partner curve (MCL_FP_BIT=384 MCL_FR_BIT=256 MCL_USE_GRUMPKIN=0)
rem   384 (-384): BN382 and Grumpkin382 (MCL_FP_BIT=384 MCL_FR_BIT=384 MCL_USE_GRUMPKIN=2)
rem the library is lib\mzkp%MZKP_SUF%.lib
rem MZKP_DIR_SUF: the suffix of obj%MZKP_DIR_SUF%\ and bin%MZKP_DIR_SUF%\ (empty for 256, else MZKP_SUF)
rem MCL_DIR: the mcl checkout to build against. src\mcl (the submodule) if it is populated, else ..\mcl. set MCL_DIR beforehand to override.
if not defined MCL_DIR (
  if exist "%~dp0src\mcl\include\mcl\op.hpp" (
    set MCL_DIR=%~dp0src\mcl
  ) else (
    set MCL_DIR=%~dp0..\mcl
  )
)
if not "%MZKP_SUF%"=="384_256" if not "%MZKP_SUF%"=="384" set MZKP_SUF=256
set MCL_FP_BIT=256
set MCL_FR_BIT=256
set MCL_USE_GRUMPKIN=1
set MZKP_DIR_SUF=%MZKP_SUF%
if "%MZKP_SUF%"=="256" set MZKP_DIR_SUF=
if "%MZKP_SUF%"=="384_256" (
  set MCL_FP_BIT=384
  set MCL_USE_GRUMPKIN=0
)
if "%MZKP_SUF%"=="384" (
  set MCL_FP_BIT=384
  set MCL_FR_BIT=384
  set MCL_USE_GRUMPKIN=2
)
rem MCL_SUF of the setvar.bat of mcl: lib\mcl256.lib (256), lib\mcl.lib (384_256), lib\mcl384.lib (384) under %MCL_DIR%
call "%MCL_DIR%\setvar.bat"
rem mzkp requires C++17; -I./include of mcl's CFLAGS is relative to the cwd (this folder), so only the include of mcl is added
set CFLAGS=%CFLAGS% /std:c++17 /Zc:__cplusplus /D_CRT_SECURE_NO_WARNINGS -I%MCL_DIR%\include
set CLANG_CFLAGS=%CLANG_CFLAGS% /std:c++17 /Zc:__cplusplus /D_CRT_SECURE_NO_WARNINGS -I%MCL_DIR%\include
