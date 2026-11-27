@echo off
setlocal
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0complexome-run.ps1" %*
exit /b %ERRORLEVEL%

