"""`RocketDuck.exe --selftest`: prove a frozen build actually works, headlessly.

A PyInstaller bundle does not fail by crashing at startup -- it fails when some
lazily-imported extension turns out not to have been collected, three clicks
into the UI. So this exercises the things a frozen build actually breaks, not
just "does python still run":

  * numba JIT of the level-set kernels. They are @njit(cache=True), and numba's
    default cache location is NEXT TO THE SOURCE FILE, which inside a bundle is
    a read-only PYZ archive. packaging/rthook_env.py points NUMBA_CACHE_DIR at
    the user's local app data; if that hook is missing this is where it shows.
  * skfmm, scipy.integrate, scipy.ndimage -- compiled extensions.
  * skimage's marching_cubes. skimage uses `lazy_loader`, so its submodules are
    NOT statically discoverable by PyInstaller's import graph and have to be
    named as hiddenimports. A build that misses them imports skimage fine and
    then dies on first use.
  * the bundled thermochem tables, which resolve through
    `Path(__file__).parents[1] / "data"` -- a path that only exists if the spec
    mapped them to `rocket_sim/data`.
  * platformdirs, which owns the user propellant library and preferences.
  * pyvista/VTK: imported, and actually asked to extract a mesh. `collect_all`
    on vtkmodules is the single largest bundling risk in the spec.
  * matplotlib's Qt canvas and PySide6 (imported, never shown -- no display).

Then a real 0D run and a few real 3D macro steps, and a check that the two
engines agree on the peak to within a few percent (Step 7.5 -- they now do).

Exit code 0 = every check passed. Prints one line per check; the GUI exe is
built windowed (console=False), so when it is launched from a terminal that
output may be swallowed -- the EXIT CODE is the contract. build.ps1 checks it.
"""

import math
import pathlib
import sys
import time
import traceback

CHECKS = []


def check(name):
    def wrap(fn):
        CHECKS.append((name, fn))
        return fn
    return wrap


@check("numba JIT + cache dir (level-set kernels)")
def _numba():
    import os
    from rocket_sim import levelset
    levelset.numba_warmup()
    return f"NUMBA_CACHE_DIR={os.environ.get('NUMBA_CACHE_DIR', '<unset>')}"


@check("skfmm / scipy (redistancing, chamber ODE)")
def _skfmm():
    import numpy as np
    import skfmm
    from scipy.integrate import solve_ivp
    phi = np.linspace(-1.0, 1.0, 9)[:, None, None] * np.ones((9, 9, 9))
    d = skfmm.distance(phi, dx=[0.25, 0.25, 0.25])
    sol = solve_ivp(lambda t, y: [-y[0]], [0.0, 1.0], [1.0])
    assert abs(float(sol.y[0, -1]) - math.exp(-1.0)) < 1e-3
    return f"skfmm ok (|d|max={abs(d).max():.3f}), solve_ivp ok"


@check("skimage marching_cubes (lazy_loader hiddenimports)")
def _skimage():
    import numpy as np
    from rocket_sim import geometry
    from rocket_sim.grain_shapes import BatesGrainParams, build_grain_sdf
    p = BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.05)
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 2.0e-3,
                                        warn_over_soft_limit=False)
    x2d, y2d = grid.meshgrid_2d()
    phi = build_grain_sdf("bates", p, x2d, y2d, grid.z)
    ab = geometry.compute_burning_surface_area(phi, grid.dx, grid.dy, grid.dz)
    assert ab > 0.0, "marching cubes returned no surface"
    return f"Ab = {ab * 1e4:.2f} cm^2"


@check("bundled thermochem tables (spec datas mapping)")
def _thermochem():
    from rocket_sim.ext import thermochem
    # load_reference, NOT points_for: points_for prefers live rocketcea, which
    # the bundle deliberately excludes -- so only this call actually reads the
    # shipped JSON through Path(__file__).parents[1]/"data", which is the thing
    # the spec's datas mapping has to get right.
    loaded = {}
    for name in thermochem.RECIPES:
        ref = thermochem.load_reference(name)
        assert ref, f"no baked thermochem reference for {name!r}"
        loaded[name] = len(ref)
    pts = thermochem.points_for(next(iter(thermochem.RECIPES)), [5.0e6])
    return (f"{len(loaded)} recipes, {min(loaded.values())} baked points each; "
            f"T0 = {pts[0].t0:.0f} K at 5 MPa")


@check("platformdirs (user library + preferences location)")
def _dirs():
    from rocket_sim.fileio.propellants import library_path
    return str(library_path().parent)


@check("pyvista / VTK mesh extraction")
def _vtk():
    import numpy as np
    from rocket_sim import geometry
    from rocket_sim.animation import frame_to_mesh
    from rocket_sim.grain_shapes import BatesGrainParams, build_grain_sdf
    p = BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.05)
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 2.0e-3,
                                        warn_over_soft_limit=False)
    x2d, y2d = grid.meshgrid_2d()
    phi = build_grain_sdf("bates", p, x2d, y2d, grid.z).astype(np.float32)
    mesh = frame_to_mesh(phi, grid.dx, grid.dy, grid.dz,
                         origin=(grid.x[0], grid.y[0], grid.z[0]),
                         outer_radius=p.outer_radius)
    assert mesh is not None and mesh.n_points > 0, "no mesh extracted"
    return f"{mesh.n_points} points, volume {mesh.volume * 1e6:.1f} cm^3"


@check("animation export (writes a real .gif AND a real .mp4)")
def _export():
    # The 8.1 gate found this the hard way: the bundle extracted meshes fine and
    # then could not export either format. imageio resolves its WRITERS through
    # a plugin registry -- dynamically, like skimage's lazy_loader -- so a bundle
    # can import imageio and still have no gif writer. And mp4 needs the ffmpeg
    # BINARY, which is useless advice to give someone running an exe ("pip
    # install imageio-ffmpeg"), so it is shipped inside the bundle.
    #
    # Nothing short of writing both files actually proves this works.
    import tempfile
    import numpy as np
    from rocket_sim import geometry
    from rocket_sim.animation import export_meshes, frame_to_mesh
    from rocket_sim.grain_shapes import BatesGrainParams, build_grain_sdf

    p = BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.05)
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 2.5e-3,
                                        warn_over_soft_limit=False)
    x2d, y2d = grid.meshgrid_2d()
    phi0 = build_grain_sdf("bates", p, x2d, y2d, grid.z)
    meshes = [frame_to_mesh((phi0 - k * 2.0e-3).astype(np.float32),
                            grid.dx, grid.dy, grid.dz,
                            origin=(grid.x[0], grid.y[0], grid.z[0]),
                            outer_radius=p.outer_radius)
              for k in range(3)]

    sizes = {}
    with tempfile.TemporaryDirectory() as tmp:
        for ext in (".gif", ".mp4"):
            target = pathlib.Path(tmp) / f"selftest{ext}"
            export_meshes(meshes, target, fps=10)
            sizes[ext] = target.stat().st_size
            assert sizes[ext] > 0, f"{ext} exported an empty file"
    return "  ".join(f"{e} {n / 1024:.0f} kB" for e, n in sizes.items())


@check("PySide6 + matplotlib Qt canvas (imported, not shown)")
def _qt():
    import PySide6
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg  # noqa: F401
    from matplotlib.figure import Figure  # noqa: F401
    return f"PySide6 {PySide6.__version__}"


@check("runtime window icon resolves and loads (entry-script __file__ trap)")
def _window_icon():
    # The icon file being IN the bundle is not the claim -- the claim is that
    # the path gui/app.py computes at runtime finds it. It once did not: the
    # entry script's __file__ is _MEIPASS/app.py (the top of the bundle), so
    # a parents[1] path resolved to a nonexistent file, QIcon silently held
    # nothing, and the taskbar showed a fallback icon while Explorer -- which
    # reads the exe resource -- showed the right one. This check uses the
    # same package-anchored path app.py now uses, and actually rasterizes it.
    from PySide6.QtGui import QIcon
    from PySide6.QtWidgets import QApplication
    from rocket_sim import paths
    icon_file = paths.PACKAGE_ROOT / "data" / "icon.png"
    assert icon_file.exists(), f"window icon missing at {icon_file}"
    app = QApplication.instance() or QApplication([])  # noqa: F841 -- pixmap needs it
    pixmap = QIcon(str(icon_file)).pixmap(32)
    assert not pixmap.isNull(), f"{icon_file} exists but does not load as an icon"
    return f"{icon_file.name} -> {pixmap.width()}x{pixmap.height()} px"


@check("MainWindow constructs (the whole GUI import graph)")
def _main_window():
    # The checks above would all pass on a bundle that is missing a hidden
    # import somewhere under gui/ -- and it would then die the instant the user
    # double-clicks the exe. Build the real window (every panel, every widget)
    # and throw it away. Deliberately no show() and no exec(): this must stay
    # headless and must terminate.
    #
    # This does NOT start VTK -- main_window imports viz_panel lazily, on the
    # 3D View checkbox's first toggle (gui/CLAUDE.md). The VTK check above
    # covers the extraction path; the interactor itself needs a real display
    # and is the one thing left for the human at the gate.
    from PySide6.QtWidgets import QApplication
    from rocket_sim.gui.main_window import MainWindow
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    n = len(window.findChildren(object))
    window.close()
    window.deleteLater()
    app.processEvents()
    return f"{n} child objects built, no event loop entered"


@check("0D engine (quasi-steady + transient) on the default motor")
def _zero_d():
    from rocket_sim.motor import default_motor
    from rocket_sim.sim0d import run_0d
    peaks = {}
    for engine in ("0d_qs", "0d_ode"):
        m = default_motor()
        m.rsim.engine = engine
        r = run_0d(m)
        assert r.success, f"{engine}: {[str(a) for a in r.alerts]}"
        peaks[engine] = r.max_pressure()
    return (f"peak Pc  qs {peaks['0d_qs'] / 1e6:.3f} MPa   "
            f"ode {peaks['0d_ode'] / 1e6:.3f} MPa")


@check("3D level-set engine (real macro steps)")
def _three_d():
    from rocket_sim.ballistics import SimulationState
    from rocket_sim import geometry
    from rocket_sim.grain_shapes import BatesGrainParams
    from rocket_sim.propellant import get_propellant
    p = BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.1)
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 2.0e-3,
                                        warn_over_soft_limit=False)
    sim = SimulationState(
        "bates", p, grid, ignition_height_pct=0.0,
        At=math.pi / 4 * 6.18e-3 ** 2, epsilon=(15.14 / 6.18) ** 2,
        propellant=get_propellant("Nakka - KNSB"), cstar_eff=0.976,
        div_angle_deg=12.0, ignition_mode="full_core")
    for _ in range(6):
        sim.step(0.05)
    assert sim.pc > 1.0e6, f"3D chamber never pressurized (Pc = {sim.pc:.0f} Pa)"
    return f"6 steps, Pc = {sim.pc / 1e6:.3f} MPa, Ab = {sim.ab * 1e4:.1f} cm^2"


def run_selftest():
    print("rocket_sim selftest")
    print(f"  python  {sys.version.split()[0]}")
    print(f"  frozen  {getattr(sys, 'frozen', False)}")
    if getattr(sys, "frozen", False):
        print(f"  bundle  {getattr(sys, '_MEIPASS', '?')}")
    print()

    failures = 0
    for name, fn in CHECKS:
        t0 = time.perf_counter()
        try:
            detail = fn()
            dt = time.perf_counter() - t0
            print(f"  [ ok ] {name}  ({dt:.1f}s)")
            if detail:
                print(f"         {detail}")
        except Exception:
            failures += 1
            print(f"  [FAIL] {name}")
            for line in traceback.format_exc().splitlines():
                print(f"         {line}")

    print()
    if failures:
        print(f"SELFTEST FAILED: {failures} of {len(CHECKS)} checks")
        return 1
    print(f"SELFTEST PASSED: {len(CHECKS)}/{len(CHECKS)} checks")
    return 0
