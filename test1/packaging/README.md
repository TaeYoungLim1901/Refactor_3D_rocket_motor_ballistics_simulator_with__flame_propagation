# Packaging — RocketDuck onedir (MASTER_PLAN Step 8.1)

```powershell
powershell -ExecutionPolicy Bypass -File packaging\build.ps1
```

Output: `dist\RocketDuck\RocketDuck.exe` (windowed). The build **fails** unless the
frozen exe's `--selftest` exits 0 — see below for why that gate is not optional.

| file | role |
|---|---|
| `rocket_sim.spec` | the onedir spec: datas, hiddenimports, excludes |
| `rthook_env.py` | PyInstaller **runtime** hook — runs inside the frozen app |
| `build.ps1` | build + verify. Fails the build on a bad bundle. |
| `version_info.py` | the Windows VERSIONINFO resource |
| `rocket_sim.ico` | the icon — generated, see below |
| `../src/rocket_sim/selftest.py` | the 11 checks `--selftest` runs |

## Icon and version

`rocket_sim.ico` is **generated**, by `tools/make_icon.py`, from the simulator's
own `grain_shapes.core_boundary_radius` — it is a real star-grain cross-section,
the same `r(θ)` the level set is seeded from, not a lookalike. Rerun the tool if
the star parameterization ever changes.

**Custom icon:** `python tools/make_icon.py --from your_image.png` — anything
Pillow reads; non-square images are padded to square with transparency, ≥ 256 px
looks sharpest. The tool writes both the exe resource (`rocket_sim.ico`) and the
runtime window icon (`src/rocket_sim/data/icon.png`, set on the QApplication in
`gui/app.py` — title bar, Alt-Tab and source-tree runs never read the exe
resource). Rebuild afterwards. Windows Explorer **caches** exe icons: if the old
icon lingers on the new exe, rename the exe or restart Explorer — the file is
correct.

The exe's version comes from `rocket_sim.__version__` (one place), through
`version_info.py`, so the Properties tab and Help ▸ About cannot drift apart.
`version_info.py` is **imported by the spec** and handed to `EXE(version=...)` as
a `VSVersionInfo` object. Do not pass its *path* instead: that code path `eval()`s
the file as a single bare expression and a module with imports in it dies with
`Failed to deserialize VSVersionInfo from text-based representation!`.

## The py3.14 risk is void

MASTER_PLAN §Phase 8 planned for PyInstaller not supporting Python 3.14 and
budgeted a separate py3.12/3.13 build venv. Not needed: **PyInstaller 6.21.0
installs and builds on the project's py3.14.6 venv.** (Same outcome as the 6.4a
rocketcea spike — the "no wheel for 3.14" assumption was stale both times.)
Both are pinned in `requirements.txt`.

## Why `--selftest` exists

A PyInstaller bundle does not fail by refusing to start. It starts fine and then
dies three clicks into the UI, when something that was never statically
importable turns out not to have been collected. This project has five such
landmines, and the selftest steps on all of them deliberately:

- **`skimage` is a `lazy_loader` package.** `skimage.measure` resolves at
  *attribute access*, not import, so PyInstaller's import graph never sees it. A
  bundle missing it imports `skimage` happily and dies on the user's first 3D
  step, inside marching cubes. `collect_submodules("skimage")` in the spec.
- **`imageio` reads its own metadata at import time** — and this one actually
  shipped. See below; it is the most instructive failure in the whole build.
- **numba's cache is written next to the source module.** The kernels are
  `@njit(cache=True)`, and inside a bundle the "source" is a read-only PYZ
  archive — possibly under `Program Files`. Without `rthook_env.py` pointing
  `NUMBA_CACHE_DIR` at `%LOCALAPPDATA%\rocket_sim\numba_cache`, numba either
  errors or silently recompiles every kernel on *every launch* (~4 s of JIT
  before the window appears).
- **The thermochem tables resolve through `Path(__file__).parents[1]/"data"`.**
  That path only exists if the spec maps them to `rocket_sim/data` exactly.
- **The ENTRY SCRIPT's `__file__` is `_MEIPASS/app.py` — the top of the bundle,
  not `rocket_sim/gui/`.** Package modules keep a correct `__file__` frozen
  (that is why the thermochem pattern above works); the entry script alone does
  not. The runtime window icon was resolved from the entry script's `__file__`
  and silently pointed at a nonexistent file — QIcon does not raise, so the
  window had no icon and the taskbar showed a fallback while Explorer (reading
  the exe resource) showed the right one. Resolve shipped assets through a
  **package** anchor (`paths.PACKAGE_ROOT`), never from the entry script, and
  note the selftest check rasterizes the icon rather than testing existence —
  being in the bundle was never the claim; being *found at runtime* is.
- **VTK's Python surface is dynamically imported.** `collect_all("vtkmodules")`.

### The imageio failure, and why the error message lied

The first 8.1 build passed every check above and then could not export an
animation — in *either* format — while export worked fine from source. The
message the user saw was:

    ModuleNotFoundError: Install imageio to use `open_gif` with:
                            pip install imageio

imageio *was* installed. The message was pointing at the wrong thing entirely.

```
imageio/__init__.py:21     __version__ = get_version("imageio")
```

imageio reads **its own dist-info metadata at import time**. `collect_submodules`
collects a package's *code* but not its *metadata*, so in the bundle that call
raised `importlib.metadata.PackageNotFoundError` — and:

```python
>>> issubclass(PackageNotFoundError, ModuleNotFoundError)
True
```

So pyvista's guard

```python
try:
    from imageio import get_writer
except ModuleNotFoundError:
    raise ModuleNotFoundError('Install imageio to use `open_gif` ...')
```

caught a *metadata* error and re-raised it as a *missing package*.

**Rule: any package that resolves its own `__version__` through
`importlib.metadata` needs `copy_metadata`, i.e. `collect_all`, not
`collect_submodules`.** And `PackageNotFoundError` being a `ModuleNotFoundError`
means a bare `except ModuleNotFoundError` around an import will mislabel it.

This is exactly why the selftest writes *real files* rather than importing
`imageio` and calling it a day.

The exe is built `console=False`, so `--selftest`'s stdout does not attach to a
terminal. **The exit code is the contract**; `build.ps1` redirects the output to
`dist\selftest.log` and gates on the code.

The one thing the selftest cannot cover is the VTK interactor itself, which needs
a real display. It builds `MainWindow` (all 499 widgets — that catches a missing
hidden import anywhere under `gui/`) but never calls `show()` or `exec()`, and
never toggles the 3D View checkbox that lazily starts VTK. That is what the human
gate is for: run the exe, tick **3D View**, run a 3D sim, export an animation.

## Size: ~806 MB, and that is what it costs

| | MB |
|---|---|
| `vtk.libs` | 263 |
| `llvmlite` | 115 |
| `PySide6` | 102 |
| `imageio_ffmpeg` (the ffmpeg binary) | 84 |
| `scipy` + `scipy.libs` | 67 |
| `vtkmodules` | 47 |
| everything else | ~128 |

All of these are load-bearing: VTK is the 3D view, llvmlite is numba's LLVM (the
level-set kernels are the hot loop), PySide6 is the GUI, and ffmpeg is `.mp4`
export. PySide6 is already lean — its largest single file is `opengl32sw.dll`
(19.7 MB), the **software OpenGL fallback**, which is exactly what VTK needs on a
machine with no usable GPU driver. Do not "optimize" it away.

The one genuinely optional 84 MB is ffmpeg. Dropping `imageio_ffmpeg` from the
spec's collect loop and from `requirements.txt` gets the bundle back to ~721 MB
and leaves `.gif` export working; `.mp4` then raises a clean RuntimeError from
`animation.export_meshes`. That is a product decision, not a technical one — it
is bundled because "pip install imageio-ffmpeg" is not advice you can give
someone whose entire relationship with this program is an .exe.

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
