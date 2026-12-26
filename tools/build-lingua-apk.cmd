@echo off
rem Build assets\lingua\thorntales-lingua.apk from android\lingua: see build-lingua-apk.ps1
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0build-lingua-apk.ps1" %*
pause
