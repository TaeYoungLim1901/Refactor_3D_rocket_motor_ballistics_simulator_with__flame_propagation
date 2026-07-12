# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller onedir spec for RocketSim (MASTER_PLAN Step 8.1).

Build with packaging/build.ps1, not by hand -- it pins PYTHONPATH and then runs
the frozen exe's --selftest, which is the only thing that actually proves the
bundle works (see rocket_sim/selftest.py for why importing is not enough).

onedir, not onefile: onefile unpacks ~400 MB of VTK to a temp dir on EVERY
launch, which takes seconds and defeats the numba cache. MASTER_PLAN D-decision.
"""

import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_all, collect_submodules

PROJECT = Path(SPECPATH).parent          # noqa: F821 -- SPECPATH is injected
SRC = PROJECT / "src"

# The version resource is built as an OBJECT and handed to EXE(version=...).
# Passing this file's PATH instead makes PyInstaller eval() it as one bare
# expression, which a module with imports cannot be.
sys.path.insert(0, str(PROJECT / "packaging"))
from version_info import VERSION_INFO      # noqa: E402

datas = [
    # ext/thermochem.py resolves these as Path(__file__).parents[1]/"data",
    # so they MUST land at rocket_sim/data/... inside the bundle.
    (str(SRC / "rocket_sim" / "data"), "rocket_sim/data"),
]
binaries = []
hiddenimports = []

# VTK/pyvista ship most of their surface as data + dynamically imported
# submodules; the import graph cannot see them. This is the bulk of the bundle.
for package in ("vtkmodules", "pyvista", "pyvistaqt"):
    pkg_datas, pkg_binaries, pkg_hidden = collect_all(package)
    datas += pkg_datas
    binaries += pkg_binaries
    hiddenimports += pkg_hidden

# skimage is a `lazy_loader` package: `skimage.measure` et al. are resolved at
# ATTRIBUTE ACCESS, not import, so PyInstaller's static graph never sees them.
# Without this the bundle imports skimage happily and then dies the first time
# marching cubes runs -- i.e. on the user's first 3D step.
hiddenimports += collect_submodules("skimage")

# imageio (animation export) must be collect_all, NOT collect_submodules --
# collect_all is the one that also calls copy_metadata, and imageio NEEDS ITS
# OWN METADATA AT IMPORT TIME:
#
#     imageio/__init__.py:21   __version__ = get_version("imageio")
#
# Without the dist-info, that raises importlib.metadata.PackageNotFoundError,
# which is a SUBCLASS OF ModuleNotFoundError -- so pyvista's
#
#     try: from imageio import get_writer
#     except ModuleNotFoundError: raise ModuleNotFoundError("Install imageio...")
#
# swallowed it and told the user to install a package that was already there.
# That is the 8.1 gate failure: export worked from source and died in the exe,
# with a message that pointed at the wrong thing entirely.
#
# imageio_ffmpeg ships the ffmpeg BINARY (~88 MB). It is bundled because "pip
# install imageio-ffmpeg" is not advice you can give someone running an exe.
for package in ("imageio", "imageio_ffmpeg"):
    pkg_datas, pkg_binaries, pkg_hidden = collect_all(package)
    datas += pkg_datas
    binaries += pkg_binaries
    hiddenimports += pkg_hidden

hiddenimports += [
    "lazy_loader",
    "skfmm",
    "scipy.integrate",
    "scipy.ndimage",
    "scipy.special",
    "matplotlib.backends.backend_qtagg",
    "platformdirs",
    "yaml",
    "ezdxf",              # DXF grain import (lazy in grain_shapes)
]

a = Analysis(
    [str(SRC / "rocket_sim" / "gui" / "app.py")],
    pathex=[str(SRC)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[str(PROJECT / "packaging" / "rthook_env.py")],
    excludes=[
        # Exactly one Qt binding ships. pyvistaqt/matplotlib probe for others.
        "PyQt5", "PyQt6", "PySide2",
        "tkinter",
        # Dev-only: never reachable from the GUI entry point, but scipy/numba
        # pull test machinery in transitively if it is importable.
        "pytest", "_pytest", "IPython", "jupyter", "notebook",
        "rocketcea",      # 6.4a spike only; the shipped tables are baked JSON
    ],
    noarchive=False,
    optimize=0,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="RocketDuck",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,            # UPX corrupts some VTK DLLs; not worth the risk
    console=False,        # windowed: --selftest reports through the EXIT CODE
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    # Step 8.2. The icon is a star-grain cross-section drawn from the
    # simulator's own core_boundary_radius -- regenerate with tools/make_icon.py.
    icon=str(PROJECT / "packaging" / "rocket_sim.ico"),
    version=VERSION_INFO,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    name="RocketDuck",
)
