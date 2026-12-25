@echo off
setlocal
if /i "%VSCMD_ARG_TGT_ARCH%"=="x64" goto compile
set "vswhere=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%vswhere%" goto missing
for /f "usebackq tokens=*" %%i in (`"%vswhere%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "tools=%%i"
if not defined tools goto missing
call "%tools%\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
:compile
cl /nologo /O2 /MT /LD /std:c11 /Fo"%~dpn1.obj" "%~dp0playback.c" /link /OUT:"%~f1" /IMPLIB:"%~dpn1.lib"
exit /b %errorlevel%
:missing
echo Install the Visual Studio C++ x64 build tools and Windows SDK to build miniaudio. 1>&2
exit /b 1
