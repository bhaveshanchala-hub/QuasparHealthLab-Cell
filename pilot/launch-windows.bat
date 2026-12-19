@echo off
rem Double-click to open Studio or run pilot\launch-windows.bat [WORKSPACE] [PORT].
rem launch_studio.py installs numpy==1.26.4 once, then uses workspace.py to serve locally.
setlocal DisableDelayedExpansion
cd /d "%~dp0.." || goto failed
py -3.12 -I -c "import sys; sys.exit(sys.version_info[:2] != (3, 12))" >nul 2>&1
if not errorlevel 1 goto launcher
python -I -c "import sys; sys.exit(sys.version_info[:2] != (3, 12))" >nul 2>&1
if errorlevel 1 goto missing
python -I pilot\launch_studio.py %*
if errorlevel 1 goto failed
exit /b 0
:launcher
py -3.12 -I pilot\launch_studio.py %*
if errorlevel 1 goto failed
exit /b 0
:missing
echo Helios needs Python 3.12. Install it from https://www.python.org/downloads/ and try again.
:failed
echo Helios could not start. See the message above for details.
if "%HELIOS_NO_BROWSER%"=="1" exit /b 1
if not "%QHL_NO_BROWSER%"=="1" pause
exit /b 1
