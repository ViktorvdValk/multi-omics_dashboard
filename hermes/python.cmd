@echo off
rem Runs this project's Python for the current Windows user.
rem The environment lives in %LOCALAPPDATA%\venvs\<repo folder name> and is
rem created by hermes\install-hermes.cmd. Usage:
rem   hermes\python.cmd script.py
rem   hermes\python.cmd -m pytest
setlocal
for %%I in ("%~dp0..") do set "REPO_NAME=%%~nxI"
set "VENV_PY=%LOCALAPPDATA%\venvs\%REPO_NAME%\Scripts\python.exe"
if not exist "%VENV_PY%" (
    echo The Python environment for %REPO_NAME% is not installed for user %USERNAME%. 1>&2
    echo Double-click "Start dashboard.cmd" once (or run hermes\install-hermes.cmd) to create it. 1>&2
    exit /b 1
)
"%VENV_PY%" %*
exit /b %ERRORLEVEL%
