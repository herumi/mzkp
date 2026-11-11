@echo off
rem common variables for mklib.bat / mk.bat of mnova : MCL_DIR, then the CFLAGS etc. of the setvar.bat of mcl with MCL_FP_BIT=256 MCL_USE_GRUMPKIN=1 plus the options of mnova
rem MCL_DIR : the mcl checkout to build against. src\mcl (the submodule) if it is populated, else ..\mcl. set MCL_DIR beforehand to override.
if not defined MCL_DIR (
  if exist "%~dp0src\mcl\include\mcl\op.hpp" (
    set MCL_DIR=%~dp0src\mcl
  ) else (
    set MCL_DIR=%~dp0..\mcl
  )
)
set MCL_FP_BIT=256
set MCL_USE_GRUMPKIN=1
call "%MCL_DIR%\setvar.bat"
rem mnova requires C++17 ; -I./include of mcl's CFLAGS is relative to the cwd (this folder), so only the include of mcl is added
set CFLAGS=%CFLAGS% /std:c++17 /Zc:__cplusplus /D_CRT_SECURE_NO_WARNINGS -I%MCL_DIR%\include
set CLANG_CFLAGS=%CLANG_CFLAGS% /std:c++17 /Zc:__cplusplus /D_CRT_SECURE_NO_WARNINGS -I%MCL_DIR%\include
