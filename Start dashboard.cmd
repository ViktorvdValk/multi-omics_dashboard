@echo off
rem Skin multi-omics dashboard - double-click this file to start it.
rem Keep the window that opens while you work; close it to stop the dashboard.
rem The work is done by launch\start-dashboard.ps1: it finds your Anaconda environment with Streamlit
rem (or the project environment from hermes\install-hermes.cmd) and starts app.py.
rem Wrong environment picked? Set the user environment variable MULTIOMICS_CONDA_ENV to its name or folder.
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0launch\start-dashboard.ps1"
rem Exit code 2: the script already showed its message and waited. Anything else non-zero (for example
rem PowerShell could not run the script): keep the window open so the error can be read.
if errorlevel 1 if not errorlevel 2 pause
