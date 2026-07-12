"""PyInstaller runtime hook: runs INSIDE the frozen app, before rocket_sim is
imported. Fixes the two environment assumptions a bundle breaks.

1. numba's cache. The level-set kernels are @njit(cache=True), and numba writes
   that cache NEXT TO THE SOURCE MODULE by default. In a bundle the source is a
   read-only PYZ archive inside the install directory (which may be under
   Program Files), so numba cannot write there: it either warns and recompiles
   the kernels on every single launch -- ~10 s of JIT before the window appears
   -- or errors outright. Point it at the user's local app data instead, which
   is writable and persists, so only the FIRST launch pays for compilation.

2. Qt binding. pyvistaqt/matplotlib both auto-detect a Qt binding and will pick
   whichever they find first. The bundle only ships PySide6 (PyQt5/PyQt6 are in
   the spec's excludes), so say so explicitly rather than relying on probe order.
"""

import os
import pathlib
import tempfile

_APP = "rocket_sim"


def _numba_cache_dir():
    base = os.environ.get("LOCALAPPDATA")
    root = pathlib.Path(base) if base else pathlib.Path.home() / ".cache"
    return root / _APP / "numba_cache"


if "NUMBA_CACHE_DIR" not in os.environ:
    target = _numba_cache_dir()
    try:
        target.mkdir(parents=True, exist_ok=True)
    except OSError:
        # A locked-down or roaming profile: fall back to a temp dir. The cache
        # is then per-session (slow first sim each launch) but the app still
        # runs, which is the point -- never let a cache path kill startup.
        target = pathlib.Path(tempfile.gettempdir()) / f"{_APP}_numba_cache"
        try:
            target.mkdir(parents=True, exist_ok=True)
        except OSError:
            target = None
    if target is not None:
        os.environ["NUMBA_CACHE_DIR"] = str(target)

os.environ.setdefault("QT_API", "pyside6")
