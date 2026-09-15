@echo off
setlocal
title Green #32 Search
pushd "%~dp0"
if errorlevel 1 goto folder_error

where cargo >nul 2>&1
if errorlevel 1 goto missing_rust

echo Building and running Green #32 Search...
echo The first run may take a few minutes to download and compile dependencies.
echo Example: exhaustive search with p=17.
echo.
call cargo run --release --locked -- --p 17 --method exhaustive
if errorlevel 1 goto run_error

echo.
echo Finished. Results are shown above.
popd
pause
exit /b 0

:missing_rust
echo Rust is not installed or Cargo is not on PATH.
echo Install Rust from https://rustup.rs and follow the Windows setup prompts.
echo Then close this window and double-click Run.bat again.
goto failure

:run_error
echo.
echo The program could not finish. See the error above.
echo If this is your first Rust setup, check that the Windows C++ build tools are installed.
goto failure

:folder_error
echo Could not open the project folder. Extract the whole ZIP before running this file.
pause
exit /b 1

:failure
popd
pause
exit /b 1
