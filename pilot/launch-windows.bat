@echo off
rem QHL pilot launcher - Windows. Double-click this file, or run it from PowerShell:
rem    pilot\launch-windows.bat [PARTICIPANT_ID] [PORT]
rem Creates a NumPy-only Python 3.12 virtual environment (once) and serves the
rem local vaccine-cases page on 127.0.0.1. Everything stays on this machine.
setlocal
cd /d "%~dp0\.."

set "PART=%~1"
if "%PART%"=="" set "PART=P1"
set "PORT=%~2"
if "%PORT%"=="" set "PORT=8787"

py -3.12 --version >nul 2>&1
if errorlevel 1 (
  echo QHL needs Python 3.12. Install it from https://www.python.org/downloads/ and run this again.
  exit /b 1
)

if not exist ".venv" (
  echo Creating the Python environment ^(first run only^)...
  py -3.12 -m venv .venv
)
".venv\Scripts\python.exe" -m pip install --upgrade pip >nul
".venv\Scripts\python.exe" -m pip install numpy==1.26.4 >nul

set "WORK=%USERPROFILE%\qhl-pilot\%PART%"
if not exist "%WORK%" mkdir "%WORK%"

echo.
echo QHL is starting at:  http://127.0.0.1:%PORT%/vaccine-cases
echo Private case files:  %WORK%   (outside the project; delete to reset)
echo Stop the server with Ctrl-C.
echo.

start "" "http://127.0.0.1:%PORT%/vaccine-cases"
".venv\Scripts\python.exe" src\workspace.py --work-dir "%WORK%" serve --port %PORT%
