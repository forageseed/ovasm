@echo off
setlocal

cargo auditable install --locked --no-track --bins --root "%LIBRARY_PREFIX%" --path .
if errorlevel 1 exit /b 1
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
if errorlevel 1 exit /b 1

set "OVASM_SEEDDB=%LIBRARY_PREFIX%\share\ovasm\seeddb"
if not exist "%OVASM_SEEDDB%" mkdir "%OVASM_SEEDDB%"
if errorlevel 1 exit /b 1
copy /y "seeddb\full-eukaryota.ovseed" "%OVASM_SEEDDB%\full-eukaryota.ovseed"
if errorlevel 1 exit /b 1
