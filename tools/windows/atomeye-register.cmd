@echo off
rem Offer AtomEye in "Open with" for configuration files (.xyz, .extxyz,
rem .cfg, .pdb), for the user who runs this. Nothing else is changed: the
rem program that opens those files by default stays what it was.
rem
rem   atomeye-register.cmd        add (run it again after moving the folder)
rem   atomeye-register.cmd /u     take away again
setlocal
set "EXE=%~dp0A.exe"
set "CLS=HKCU\Software\Classes"
if /i "%~1"=="/u" goto unregister
if not exist "%EXE%" (
    echo A.exe is not in the folder of this script.
    exit /b 1
)
reg add "%CLS%\AtomEye.Configuration" /ve /d "Atomistic configuration" /f >nul || exit /b 1
reg add "%CLS%\AtomEye.Configuration\shell\open" /v FriendlyAppName /d "AtomEye" /f >nul || exit /b 1
reg add "%CLS%\AtomEye.Configuration\shell\open\command" /ve /d "\"%EXE%\" \"%%1\"" /f >nul || exit /b 1
for %%e in (xyz extxyz cfg pdb) do (
    reg add "%CLS%\.%%e\OpenWithProgids" /v AtomEye.Configuration /t REG_NONE /f >nul || exit /b 1
)
echo AtomEye is now offered under "Open with" for .xyz, .extxyz, .cfg and .pdb files.
exit /b 0

:unregister
for %%e in (xyz extxyz cfg pdb) do (
    reg delete "%CLS%\.%%e\OpenWithProgids" /v AtomEye.Configuration /f >nul 2>nul
)
reg delete "%CLS%\AtomEye.Configuration" /f >nul 2>nul
echo AtomEye is no longer offered under "Open with".
exit /b 0
