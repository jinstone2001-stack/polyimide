@echo off
setlocal
cd /d "%~dp0"
set "PSPI_URL=http://127.0.0.1:8765"
powershell.exe -NoProfile -Command "try { $r=Invoke-RestMethod ($env:PSPI_URL+'/api/health') -TimeoutSec 2; if ($r.app -eq 'pspi-askcos') {exit 0} } catch {}; exit 1"
if not errorlevel 1 (
  if /i not "%~1"=="--no-browser" start "" "%PSPI_URL%"
  echo PSPI Designer is already running at %PSPI_URL%
  exit /b 0
)
echo Starting PSPI Designer with Ubuntu WSL. Keep this window open.
echo Open %PSPI_URL% if the browser does not open. Press Ctrl+C to stop.
if /i not "%~1"=="--no-browser" start "" /min powershell.exe -NoProfile -WindowStyle Hidden -Command "foreach ($i in 1..30) { try { $r=Invoke-RestMethod ($env:PSPI_URL+'/api/health') -TimeoutSec 2; if ($r.app -eq 'pspi-askcos') {Start-Process $env:PSPI_URL; exit} } catch {}; Start-Sleep -Seconds 1 }"
wsl.exe -d Ubuntu --cd "%CD%" -- python3 -B -u server.py
if errorlevel 1 (
  echo Check Ubuntu WSL, Python 3.10+ and port 8765. See README.md.
  if /i not "%~1"=="--no-browser" pause
  exit /b 1
)
