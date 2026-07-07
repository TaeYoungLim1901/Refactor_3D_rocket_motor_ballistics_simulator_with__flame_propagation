@echo off
setlocal
REM ===========================================================================
REM  run_simulator.bat -- one-click setup + launch for the
REM  3D Solid Rocket Motor Internal Ballistics Simulator.
REM
REM  Everything is anchored on this script's own folder (%~dp0), so the whole
REM  project can be copied to any machine or folder and simply double-clicked;
REM  no paths are hardcoded and it does not matter what directory it is run from.
REM ===========================================================================

REM Run from the project root (this script's location) regardless of caller CWD.
pushd "%~dp0"

echo ===========================================================================
echo   3D Solid Rocket Motor Internal Ballistics Simulator
echo ===========================================================================

REM --- 1. Create the virtual environment if it does not already exist ---------
if exist "venv\Scripts\python.exe" goto venv_ready
echo [setup] Creating virtual environment in .\venv ...
python -m venv venv
if errorlevel 1 goto no_python
:venv_ready

REM --- 2. Activate the virtual environment ------------------------------------
call "venv\Scripts\activate.bat"
if errorlevel 1 goto activate_failed

REM --- 3. Install dependencies ------------------------------------------------
echo [setup] Installing dependencies from requirements.txt ...
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
if errorlevel 1 goto pip_failed

REM --- 4. Launch the simulator ------------------------------------------------
REM  rocket_sim uses a src/ layout, so put src on PYTHONPATH to make the
REM  package importable without a separate install step.
echo [run] Launching the simulator GUI ...
set "PYTHONPATH=%~dp0src"
python -m rocket_sim.gui.app
if errorlevel 1 goto run_failed

popd
endlocal
exit /b 0

:no_python
echo.
echo [ERROR] Could not create the virtual environment.
echo         Install Python 3.13 and ensure it is on your PATH ("python --version").
goto fail

:activate_failed
echo.
echo [ERROR] Could not activate the virtual environment.
echo         Delete the "venv" folder and run this script again.
goto fail

:pip_failed
echo.
echo [ERROR] Installing dependencies failed. See the pip output above.
goto fail

:run_failed
echo.
echo [ERROR] The simulator exited with an error. See the output above.
goto fail

:fail
popd
echo.
pause
endlocal
exit /b 1
