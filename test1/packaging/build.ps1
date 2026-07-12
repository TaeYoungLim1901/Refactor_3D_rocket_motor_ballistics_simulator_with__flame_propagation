# Build the RocketDuck onedir bundle and PROVE it works (MASTER_PLAN Step 8.1).
#
#   powershell -ExecutionPolicy Bypass -File packaging\build.ps1
#
# A PyInstaller build "succeeding" means nothing -- it will happily produce a
# bundle that dies the first time skimage's lazy loader is touched. So this
# always finishes by running the frozen exe's --selftest and failing the build
# on a nonzero exit code.
#
# PowerShell 5.1: no `&&`.

$ErrorActionPreference = "Stop"

$Packaging = Split-Path -Parent $MyInvocation.MyCommand.Path
$Project   = Split-Path -Parent $Packaging
$Python    = Join-Path $Project "venv\Scripts\python.exe"
$Spec      = Join-Path $Packaging "rocket_sim.spec"
$Dist      = Join-Path $Project "dist"
$Work      = Join-Path $Project "build"
$Exe       = Join-Path $Dist "RocketDuck\RocketDuck.exe"

if (-not (Test-Path $Python)) {
    throw "venv python not found at $Python"
}

Write-Host "== building RocketDuck (onedir) ==" -ForegroundColor Cyan
Write-Host "   python : $Python"
Write-Host "   spec   : $Spec"

# The package lives in src/, and the spec's pathex only affects the FROZEN
# import graph -- PyInstaller's own analysis runs in this process.
$env:PYTHONPATH = Join-Path $Project "src"

& $Python -m PyInstaller $Spec --noconfirm --distpath $Dist --workpath $Work
if ($LASTEXITCODE -ne 0) { throw "PyInstaller failed with exit code $LASTEXITCODE" }

if (-not (Test-Path $Exe)) { throw "expected exe not found at $Exe" }

$size = (Get-ChildItem -Recurse (Join-Path $Dist "RocketDuck") |
         Measure-Object -Property Length -Sum).Sum / 1MB
Write-Host ("== built: {0}  ({1:N0} MB) ==" -f $Exe, $size) -ForegroundColor Cyan

Write-Host "== selftest (frozen) ==" -ForegroundColor Cyan
# The exe is windowed (console=False), so its stdout does not attach to this
# console. Redirect it to a file, print it, and gate on the exit code.
$log = Join-Path $Dist "selftest.log"
$proc = Start-Process -FilePath $Exe -ArgumentList "--selftest" `
    -Wait -PassThru -NoNewWindow -RedirectStandardOutput $log `
    -RedirectStandardError (Join-Path $Dist "selftest.err")
Get-Content $log | Write-Host
$err = Get-Content (Join-Path $Dist "selftest.err") -ErrorAction SilentlyContinue
if ($err) { $err | Write-Host -ForegroundColor DarkYellow }

if ($proc.ExitCode -ne 0) {
    throw "SELFTEST FAILED (exit $($proc.ExitCode)) -- the bundle is broken; see $log"
}
Write-Host "== selftest passed ==" -ForegroundColor Green
Write-Host ""
Write-Host "Ship: $(Join-Path $Dist 'RocketDuck')"
Write-Host "Run : $Exe"
