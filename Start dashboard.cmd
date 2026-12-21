@echo off
rem ===========================================================================
rem  Skin multi-omics dashboard - double-click this file to start it.
rem
rem  It looks for a Python with Streamlit (your Anaconda, or else the project's
rem  own environment made by hermes\install-hermes.cmd), starts the dashboard
rem  and opens it in your browser. Keep the black window open while you work;
rem  close it to stop the dashboard.
rem
rem  Normally nothing needs to be set. If the wrong Anaconda environment is
rem  picked, set the Windows environment variable MULTIOMICS_CONDA_ENV (for your
rem  user only) to the name of the right one, e.g. myenv, or base.
rem ===========================================================================
setlocal EnableExtensions
title Skin multi-omics dashboard
set "CONDA_ENV=%MULTIOMICS_CONDA_ENV%"
set "PY="

pushd "%~dp0"
if errorlevel 1 goto :nofolder

rem --- 1. Anaconda / Miniconda: where is it installed? ------------------------
set "CONDA_ROOT="
if defined CONDA_EXE for %%I in ("%CONDA_EXE%\..\..") do if exist "%%~fI\Scripts\activate.bat" set "CONDA_ROOT=%%~fI"
for %%D in ("%LOCALAPPDATA%\anaconda3" "%USERPROFILE%\anaconda3" "%ProgramData%\anaconda3" "%LOCALAPPDATA%\miniconda3" "%USERPROFILE%\miniconda3" "%ProgramData%\miniconda3" "%LOCALAPPDATA%\miniforge3" "%USERPROFILE%\miniforge3" "%ProgramData%\miniforge3" "C:\anaconda3" "C:\miniconda3") do (
    if not defined CONDA_ROOT if exist "%%~D\Scripts\activate.bat" set "CONDA_ROOT=%%~D"
)
if not defined CONDA_ROOT goto :try_venv

rem --- 2. Which environment? The one named in MULTIOMICS_CONDA_ENV, else the
rem        first environment with a recent Streamlit (st.navigation), else base.
set "ENV_PATH="
if not defined CONDA_ENV goto :auto_env
if /i "%CONDA_ENV%"=="base" set "ENV_PATH=%CONDA_ROOT%"
if /i not "%CONDA_ENV%"=="base" set "ENV_PATH=%CONDA_ROOT%\envs\%CONDA_ENV%"
if not exist "%ENV_PATH%\python.exe" goto :env_not_found
goto :use_conda

:auto_env
for /d %%E in ("%CONDA_ROOT%\envs\*") do (
    if not defined ENV_PATH if exist "%%~E\Lib\site-packages\streamlit\navigation" set "ENV_PATH=%%~E"
)
if not defined ENV_PATH if exist "%CONDA_ROOT%\Lib\site-packages\streamlit\navigation" set "ENV_PATH=%CONDA_ROOT%"
if not defined ENV_PATH goto :try_venv

:use_conda
echo Using Anaconda environment: %ENV_PATH%
rem Activating sets PATH to the environment's DLL folders, like the Anaconda
rem prompt does; without it numpy, pandas or pyarrow can fail to load.
call "%CONDA_ROOT%\Scripts\activate.bat" "%ENV_PATH%"
set "PY=%ENV_PATH%\python.exe"
goto :check

rem --- 3. No Anaconda with Streamlit: the project's own environment ----------
:try_venv
for %%I in ("%~dp0.") do set "REPO_NAME=%%~nxI"
set "VENV_PY=%LOCALAPPDATA%\venvs\%REPO_NAME%\Scripts\python.exe"
if not exist "%VENV_PY%" goto :no_python
echo Using the project environment: %LOCALAPPDATA%\venvs\%REPO_NAME%
set "PY=%VENV_PY%"

rem --- 4. Check the packages, then start ---------------------------------------
:check
"%PY%" -c "import streamlit, plotly, pandas, numpy, scipy, openpyxl" 2>nul
if errorlevel 1 goto :missing_packages

rem Streamlit asks for an e-mail address the very first time; answer it once.
if not exist "%USERPROFILE%\.streamlit" mkdir "%USERPROFILE%\.streamlit"
if not exist "%USERPROFILE%\.streamlit\credentials.toml" (
    > "%USERPROFILE%\.streamlit\credentials.toml" echo [general]
    >> "%USERPROFILE%\.streamlit\credentials.toml" echo email = ""
)

echo.
echo   Starting the dashboard. It opens in your browser in a few seconds.
echo   Keep this window open while you use it; close this window to stop it.
echo.
"%PY%" -m streamlit run app.py --server.headless false --browser.gatherUsageStats false
if errorlevel 1 goto :crashed
popd
exit /b 0

rem --- Problems: explain, and keep the window open so it can be read -----------
:nofolder
echo Cannot open the dashboard folder: %~dp0
goto :fail

:env_not_found
echo The Anaconda environment "%CONDA_ENV%" was not found in %CONDA_ROOT%\envs
echo Check the name in the environment variable MULTIOMICS_CONDA_ENV, or remove that variable.
goto :fail

:no_python
echo No Python with Streamlit was found on this computer.
echo  - If you use Anaconda: open the Anaconda Prompt and run   conda install streamlit plotly openpyxl
echo  - Or ask the maintainer to run hermes\install-hermes.cmd for your account.
goto :fail

:missing_packages
echo Python found (%PY%), but packages the dashboard needs are missing:
"%PY%" -c "import importlib.util as u; print('   ' + ', '.join(m for m in ['streamlit','plotly','pandas','numpy','scipy','openpyxl'] if u.find_spec(m) is None))"
echo Install them in the Anaconda Prompt with   conda install streamlit plotly openpyxl scipy
goto :fail

:crashed
echo.
echo The dashboard stopped with an error; the messages above say why.

:fail
echo.
pause
popd
exit /b 1
