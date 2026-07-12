# test1 — 3D SRM Internal Ballistics Simulator

3D level-set solid rocket motor simulator: KNSB propellant, chamber ODE,
quasi-1D erosive burning, PySide6 GUI. **This `test1/` tree is the active
working line. The root `src/rocket_sim/` is a separate LEGACY version — never
edit it.**

## Active refactor (read before any work)

A phased refactor toward a unified openMotor-superset simulator is in
progress. **`test1/docs/MASTER_PLAN.md` is the binding plan**: phase steps,
status checklist, fixed architecture decisions (D1–D12), tolerances, and
workflow rules. Execute the next unchecked step there; update its status
table in the same commit.

## openMotor reference harness

`tools/openmotor_compare/` drives a pinned openMotor clone to produce
`tests/golden/openmotor/*.csv`. The clone is gitignored; `clone.ps1` recreates
it and installs `shim/_find_perimeter_cy.py` (without which `import motorlib`
fails — it ships a Cython extension and there is no MSVC toolchain here). No
separate venv: the test1 venv already has every motorlib dependency.
**`docs/openmotor_notes.md` is the transcript** of openMotor's semantics,
constants and property names, all read off the pinned clone. Read it before
writing anything that has to agree with openMotor. Nothing under `src/` may
import the clone.

## Environment (hard-won facts — do not rediscover)

- **PySide6, not PyQt5**: `Signal`/`Slot`, `app.exec()`. Never use PyQt5 APIs.
- **NumPy 2.x**: `np.trapz` was removed → use `np.trapezoid`.
- Interpreter: `test1\venv\Scripts\python.exe` with `PYTHONPATH=test1\src`.
  The venv is **Python 3.14.6** (not 3.13 — pycache tags say cpython-314).
- Run GUI: `test1\run_simulator.bat` (or `python -m rocket_sim.gui.app`).
- **Bash tool: `cd /d/vibecoding/test1 &&` first, every time.** Its cwd resets to
  the repo root, where the LEGACY `tests/conftest.py` gets picked up and fails
  with `ModuleNotFoundError: skfmm`.

## Packaging (Step 8.1/8.2)

`packaging\build.ps1` → `dist\RocketDuck\RocketDuck.exe` (onedir, ~806 MB).
PyInstaller 6.21 works on py3.14; the plan's separate build venv is not needed.
**The build fails unless the frozen exe's `--selftest` exits 0** — and that is
load-bearing, not ceremony: a PyInstaller bundle starts fine and dies three
clicks into the UI. It already caught a real one (animation export). Read
`packaging/README.md` before touching the spec; the imageio metadata story there
is the one to know.
- Tests: `python -m pytest test1/tests/` (pytest 9 available in the venv).
- `QT_QPA_PLATFORM=offscreen` works for pure-Qt/matplotlib code but **VTK
  (QtInteractor in viz_panel) crashes offscreen** ("failed to get valid pixel
  format"). GUI-construction smoke tests that import `main_window` must run
  on the native platform with a script that never enters the event loop.
- git is not on PATH; use
  `C:\Users\livde\AppData\Local\GitHubDesktop\app-3.6.2\resources\app\git\cmd\git.exe`.
- PowerShell 5.1: no `&&`; multiline commit messages via single-quoted
  here-strings (`@'...'@`, closing `'@` at column 0) and **no double quotes
  inside the message** (they break native-exe argument passing).
- Never `git add test1/` wholesale by directory when unsure — venv and
  artifacts are gitignored, but stage source files explicitly.

## Verification protocol

- Every functional change: `python -m pytest test1/tests/`. The golden
  regression `tests/test_3d_regression.py` reruns the GUI-default BATES case
  (igniter on and off) headlessly and compares it bit-for-bit against
  `tests/golden/*.csv`. Regenerate those goldens **only** from a step that
  intentionally changes physics: `python tools/gen_3d_baseline.py`.
- Physics changes must state expected deviation up front (e.g. the Step 5
  loss chain lowered thrust by exactly −1.37%, Pc unchanged <0.03%), and the
  commit message must carry the measured numbers.
- `test1/motor_data.csv` is a superseded Step-3-era GUI export kept only for
  historical reference; do not verify against it.
- Each step = one commit; user confirms in the GUI before the next step.
