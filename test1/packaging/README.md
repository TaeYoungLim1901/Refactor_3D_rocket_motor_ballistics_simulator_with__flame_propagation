# Packaging — RocketSim onedir (MASTER_PLAN Step 8.1)

```powershell
powershell -ExecutionPolicy Bypass -File packaging\build.ps1
```

Output: `dist\RocketSim\RocketSim.exe` (windowed). The build **fails** unless the
frozen exe's `--selftest` exits 0 — see below for why that gate is not optional.

| file | role |
|---|---|
| `rocket_sim.spec` | the onedir spec: datas, hiddenimports, excludes |
| `rthook_env.py` | PyInstaller **runtime** hook — runs inside the frozen app |
| `build.ps1` | build + verify. Fails the build on a bad bundle. |
| `../src/rocket_sim/selftest.py` | the 10 checks `--selftest` runs |

## The py3.14 risk is void

MASTER_PLAN §Phase 8 planned for PyInstaller not supporting Python 3.14 and
budgeted a separate py3.12/3.13 build venv. Not needed: **PyInstaller 6.21.0
installs and builds on the project's py3.14.6 venv.** (Same outcome as the 6.4a
rocketcea spike — the "no wheel for 3.14" assumption was stale both times.)
Both are pinned in `requirements.txt`.

## Why `--selftest` exists

A PyInstaller bundle does not fail by refusing to start. It starts fine and then
dies three clicks into the UI, when something that was never statically
importable turns out not to have been collected. This project has four such
landmines, and the selftest steps on all of them deliberately:

- **`skimage` is a `lazy_loader` package.** `skimage.measure` resolves at
  *attribute access*, not import, so PyInstaller's import graph never sees it. A
  bundle missing it imports `skimage` happily and dies on the user's first 3D
  step, inside marching cubes. `collect_submodules("skimage")` in the spec.
- **numba's cache is written next to the source module.** The kernels are
  `@njit(cache=True)`, and inside a bundle the "source" is a read-only PYZ
  archive — possibly under `Program Files`. Without `rthook_env.py` pointing
  `NUMBA_CACHE_DIR` at `%LOCALAPPDATA%\rocket_sim\numba_cache`, numba either
  errors or silently recompiles every kernel on *every launch* (~4 s of JIT
  before the window appears).
- **The thermochem tables resolve through `Path(__file__).parents[1]/"data"`.**
  That path only exists if the spec maps them to `rocket_sim/data` exactly.
- **VTK's Python surface is dynamically imported.** `collect_all("vtkmodules")`.

The exe is built `console=False`, so `--selftest`'s stdout does not attach to a
terminal. **The exit code is the contract**; `build.ps1` redirects the output to
`dist\selftest.log` and gates on the code.

The one thing the selftest cannot cover is the VTK interactor itself, which needs
a real display. It builds `MainWindow` (all 499 widgets — that catches a missing
hidden import anywhere under `gui/`) but never calls `show()` or `exec()`, and
never toggles the 3D View checkbox that lazily starts VTK. That is what the human
gate is for: run the exe, tick **3D View**, run a 3D sim, export an animation.

## Size: ~721 MB, and that is what it costs

| | MB |
|---|---|
| `vtk.libs` | 263 |
| `llvmlite` | 115 |
| `PySide6` | 102 |
| `scipy` + `scipy.libs` | 67 |
| `vtkmodules` | 47 |
| everything else | ~127 |

All three big ones are load-bearing: VTK is the 3D view, llvmlite is numba's LLVM
(the level-set kernels are the hot loop), PySide6 is the GUI. PySide6 is already
lean — its largest single file is `opengl32sw.dll` (19.7 MB), the **software
OpenGL fallback**, which is exactly what VTK needs on a machine with no usable GPU
driver. Do not "optimize" it away.

Trimming VTK by hand is the single easiest way to produce a bundle that passes
every check here and then dies on a user's machine. If you try it, the bar is:
`build.ps1` green **and** a human runs a 3D sim + an animation export.

`onedir`, not `onefile`: onefile re-unpacks ~700 MB to a temp directory on every
launch, which takes seconds and throws away the numba cache each time.

## Excludes

`PyQt5` / `PyQt6` / `PySide2` (pyvistaqt and matplotlib both probe for a Qt
binding and must find exactly one), `tkinter`, test machinery, and `rocketcea` —
the 6.4a spike only; the shipped thermochemistry is the baked JSON, and
`ext/thermochem.points_for` falls back to it on `ImportError` by design.
