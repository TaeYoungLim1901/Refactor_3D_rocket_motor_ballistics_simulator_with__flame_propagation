# Clones openMotor at the pinned commit and installs the compileless mathlib shim.
#
# The clone is a black-box reference (MASTER_PLAN D8): it is gitignored, never
# imported by rocket_sim, and only ever driven by gen_golden.py to produce the
# CSVs in tests/golden/openmotor/. openMotor is GPLv3; we reuse its *data*
# (propellant constants) and reimplement its formulas, we do not copy its code.
#
# Re-running is safe: an existing clone is fetched and reset to the pin.

$ErrorActionPreference = 'Stop'

$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$repo = Join-Path $here 'openMotor'
$pin = (Get-Content (Join-Path $here 'PINNED_COMMIT.txt')).Trim()

# git is not on PATH on this machine (test1/CLAUDE.md).
$git = 'C:\Users\livde\AppData\Local\GitHubDesktop\app-3.6.2\resources\app\git\cmd\git.exe'
if (-not (Test-Path $git)) { $git = 'git' }

if (-not (Test-Path $repo)) {
    & $git clone --branch staging https://github.com/reilleya/openMotor.git $repo
}
& $git -C $repo fetch origin staging
& $git -C $repo checkout --detach $pin

$actual = (& $git -C $repo rev-parse HEAD).Trim()
if ($actual -ne $pin) { throw "clone is at $actual, expected $pin" }

# motorlib.grains.bates imports mathlib at module scope, and mathlib imports a
# Cython extension that needs an MSVC toolchain this machine does not have.
# shim/_find_perimeter_cy.py is a transliteration of that extension.
Copy-Item (Join-Path $here 'shim\_find_perimeter_cy.py') `
          (Join-Path $repo 'mathlib\_find_perimeter_cy.py') -Force

Write-Host "openMotor pinned at $pin, mathlib shim installed."
