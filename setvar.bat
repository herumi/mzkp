@echo off
rem common variables for mklib.bat / mk.bat of mzkp : MCL_DIR, then the CFLAGS etc. of the setvar.bat of mcl plus the options of mzkp
rem MZKP_BLS12 (mklib.bat / mk.bat set it by the -bls12 option) : 1 = BLS12-381 without the partner curve (MCL_FP_BIT=384 MCL_FR_BIT=256 MCL_USE_GRUMPKIN=0), else BN254 and Grumpkin (MCL_FP_BIT=256 MCL_USE_GRUMPKIN=1)
rem MZKP_SUF : the suffix of obj%MZKP_SUF%\, lib%MZKP_SUF%\ and bin%MZKP_SUF%\ (381 for BLS12-381, empty for BN254)
rem MCL_DIR : the mcl checkout to build against. src\mcl (the submodule) if it is populated, else ..\mcl. set MCL_DIR beforehand to override.
if not defined MCL_DIR (
  if exist "%~dp0src\mcl\include\mcl\op.hpp" (
    set MCL_DIR=%~dp0src\mcl
  ) else (
    set MCL_DIR=%~dp0..\mcl
  )
)
if "%MZKP_BLS12%"=="1" (
  set MCL_FP_BIT=384
  set MCL_FR_BIT=256
  set MCL_USE_GRUMPKIN=0
  set MZKP_SUF=381
) else (
  set MCL_FP_BIT=256
  set MCL_FR_BIT=256
  set MCL_USE_GRUMPKIN=1
  set MZKP_SUF=
)
call "%MCL_DIR%\setvar.bat"
rem mzkp requires C++17; -I./include of mcl's CFLAGS is relative to the cwd (this folder), so only the include of mcl is added
set CFLAGS=%CFLAGS% /std:c++17 /Zc:__cplusplus /D_CRT_SECURE_NO_WARNINGS -I%MCL_DIR%\include
set CLANG_CFLAGS=%CLANG_CFLAGS% /std:c++17 /Zc:__cplusplus /D_CRT_SECURE_NO_WARNINGS -I%MCL_DIR%\include
