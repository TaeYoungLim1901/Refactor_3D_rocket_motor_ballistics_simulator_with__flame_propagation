"""Phase 2: standalone pyvista viewer for visually confirming burnback shapes.

Either recomputes the level-set live (mode="live") or replays snapshots dumped
by the Phase 1 CLI (mode="from-snapshots"). Not wired to ballistics or the GUI.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pyvista as pv

from rocket_sim import geometry, grain_shapes, ignition, levelset
from rocket_sim.cli import build_params


def phi_to_solid_volume(phi, dx, dy, dz, origin=(0.0, 0.0, 0.0), outer_radius=None):
    """Extract the *entire 3D solid volume* of unburned propellant (phi >= 0)
    as a pv.UnstructuredGrid, via clip_scalar -- not contour()/flying_edges,
    which only ever extracts a thin isosurface shell. The distinction matters
    physically here, not just visually: because the grain is case-bonded
    (everything outside the core void is treated as solid, all the way to
    and beyond the true OD -- see grain_shapes.build_2d_cross_section_mask),
    the old contour() call only ever found the *inner bore* surface -- it
    rendered a hollow open tube, never the true solid rod with the core
    hollowed out of it. clip_scalar keeps the whole phi>=0 region (bore
    surface out to the true OD, axially 0 to length), which is what actually
    shows a solid block of fuel being dynamically hollowed out as it burns.

    outer_radius, if given, additionally clips the rendered mesh to the true
    cylindrical envelope (sqrt(x^2+y^2) <= outer_radius). This is a
    render-only clip, deliberately NOT a change to phi/the physics field:
    the square-cornered look it fixes comes from the simulation grid being
    a Cartesian bounding box slightly larger than the round grain (see
    geometry.make_grid's radial_margin) with everything beyond the case-
    bonded OD treated as solid *case material* in phi (so it never
    registers as a spurious burning surface -- see grain_shapes.py). That
    exterior material is real solid volume as far as Vc/Ab bookkeeping is
    concerned (treating it as void there would incorrectly inflate the free
    /gas volume by the whole bounding-box margin); it just isn't part of
    the grain's true outer profile, so the *viewer* clips it away instead.

    Returns None only if nothing solid remains (fully burned through) --
    deliberately NOT if phi.min() >= 0.0 (fully solid, pre-ignition): that
    is exactly the intact-grain case this function most needs to render,
    unlike the old isosurface guard this replaces (an isosurface literally
    cannot be extracted from a field with no zero crossing; a volume clip
    has no such restriction and should show the whole intact grain then).
    """
    grid = pv.ImageData()
    grid.dimensions = phi.shape
    grid.spacing = (dx, dy, dz)
    grid.origin = origin
    grid.point_data["phi"] = phi.ravel(order="F")

    if outer_radius is not None:
        nx, ny, nz = phi.shape
        x = origin[0] + np.arange(nx) * dx
        y = origin[1] + np.arange(ny) * dy
        x3d, y3d, _ = np.meshgrid(x, y, np.arange(nz), indexing="ij")
        radial_margin = outer_radius - np.sqrt(x3d**2 + y3d**2)
        grid.point_data["radial_margin"] = radial_margin.ravel(order="F")

    solid = grid.clip_scalar(scalars="phi", value=0.0, invert=False)
    if outer_radius is not None and solid.n_points > 0:
        solid = solid.clip_scalar(scalars="radial_margin", value=0.0, invert=False)
    if solid.n_points == 0:
        return None
    return solid


def build_plotter():
    plotter = pv.Plotter()
    plotter.add_axes()
    plotter.set_background("white")
    return plotter


def _live_snapshots(shape, ignition_height_pct, resolution, n_steps, dt_macro, fixed_r_m_s,
                     outer_radius, core_or_inner_radius, length, star_points, point_radius,
                     fillet_radius=0.0, v_flame=ignition.V_FLAME_SPREAD):
    """Fixed-rate demo mode: not ballistics-coupled (no quasi-1D/erosive
    burning), but still gated by the dynamic ignition/flame-spread field so
    this standalone viewer also demonstrates requirement 1's propagation,
    not just a static burnback shape."""
    params = build_params(shape, outer_radius, core_or_inner_radius, length,
                           star_points, point_radius, fillet_radius)
    grid = geometry.make_grid(outer_radius, length, resolution, resolution, resolution)
    x2d, y2d = grid.meshgrid_2d()
    phi = grain_shapes.build_grain_sdf(shape, params, x2d, y2d, grid.z)
    od_inhibited_mask = geometry.compute_inhibited_mask(grid, shape, params)
    z_seed = ignition.seed_height_to_z(ignition_height_pct, length)
    t_ignite = ignition.compute_ignition_time_field(grid, shape, params, z_seed, v_flame)

    t_sim = 0.0
    snapshots = [phi.copy()]
    for _ in range(n_steps):
        active_mask = ignition.compute_active_mask(t_ignite, t_sim)
        F_field = np.where(od_inhibited_mask | ~active_mask, 0.0, fixed_r_m_s)
        phi = levelset.advance_levelset(phi, grid.dx, grid.dy, grid.dz, F_field,
                                         od_inhibited_mask, dt_total=dt_macro)
        t_sim += dt_macro
        snapshots.append(phi.copy())
    return grid, snapshots


def _snapshots_from_dir(snapshot_dir):
    snapshot_dir = Path(snapshot_dir)
    meta = json.loads((snapshot_dir / "meta.json").read_text())
    grid = geometry.SimulationGrid(meta["nx"], meta["ny"], meta["nz"],
                                    meta["dx"], meta["dy"], meta["dz"])
    files = sorted(snapshot_dir.glob("phi_step_*.npy"))
    snapshots = [np.load(f) for f in files]
    return grid, snapshots


def run_interactive_viewer(shape="bates", ignition_height_pct=0.0, resolution=48,
                            n_steps=30, dt_macro=0.1, fixed_r_m_s=0.003,
                            outer_radius=0.03, core_or_inner_radius=0.01, length=0.10,
                            star_points=5, point_radius=0.018, fillet_radius=0.0,
                            mode="live", snapshot_dir=None, v_flame=ignition.V_FLAME_SPREAD):
    if mode == "live":
        grid, snapshots = _live_snapshots(
            shape, ignition_height_pct, resolution, n_steps, dt_macro, fixed_r_m_s,
            outer_radius, core_or_inner_radius, length, star_points, point_radius,
            fillet_radius=fillet_radius, v_flame=v_flame,
        )
    elif mode == "from-snapshots":
        grid, snapshots = _snapshots_from_dir(snapshot_dir)
    else:
        raise ValueError(f"unknown mode: {mode!r}")

    origin = (grid.x[0], grid.y[0], grid.z[0])
    plotter = build_plotter()

    # One persistent dataset bound to a single actor added once, below,
    # OUTSIDE the slider-update loop. The callback only shallow-copies the
    # newly extracted geometry into it in place (bumping its MTime, so the
    # smooth-shading pipeline and mapper re-execute on render) -- never
    # remove_actor()/add_mesh() per tick, whose actor churn made the view
    # flicker and re-fit the camera as the grain shrank.
    display = pv.UnstructuredGrid()

    def update(index):
        index = int(round(index))
        phi = snapshots[index]
        mesh = phi_to_solid_volume(phi, grid.dx, grid.dy, grid.dz, origin=origin,
                                    outer_radius=outer_radius)
        if mesh is not None:
            display.shallow_copy(mesh)
        else:
            # fully burned through: an empty grid renders as nothing while
            # the actor and camera stay untouched
            display.shallow_copy(pv.UnstructuredGrid())

    update(0)
    # The solid volume only ever shrinks as the burn proceeds, so frame 0 is
    # the maximal mesh: if it is empty, every frame is, and the scene stays
    # legitimately blank. reset_camera=False on the one-time add plus a
    # single explicit reset_camera(): the viewport is framed once on the
    # full grain and never auto-rescales during slider updates.
    if display.n_points > 0:
        plotter.add_mesh(display, name="grain", color="tan", smooth_shading=True,
                         reset_camera=False)
        plotter.reset_camera()
    plotter.add_slider_widget(update, [0, len(snapshots) - 1], value=0,
                               title="timestep", fmt="%.0f")
    plotter.show()


def main():
    parser = argparse.ArgumentParser(description="Phase 2 standalone pyvista burnback viewer")
    parser.add_argument("--shape", choices=["bates", "star"], default="bates")
    parser.add_argument("--ignition-height-pct", type=float, default=0.0,
                         help="axial ignition seed location, 0-100 percent of length")
    parser.add_argument("--outer-radius", type=float, default=0.03, help="meters")
    parser.add_argument("--core-radius", type=float, default=0.01,
                         help="BATES core radius, or Star valley (root) circle radius, meters")
    parser.add_argument("--length", type=float, default=0.10, help="meters")
    parser.add_argument("--star-points", type=int, default=5)
    parser.add_argument("--point-radius", type=float, default=0.018,
                         help="Star point tip circle radius, meters")
    parser.add_argument("--fillet-radius", type=float, default=0.0,
                         help="Star tip/valley fillet radius, meters")
    parser.add_argument("--resolution", type=int, default=48, help="voxels per axis")
    parser.add_argument("--n-steps", type=int, default=30)
    parser.add_argument("--dt-macro", type=float, default=0.1, help="seconds")
    parser.add_argument("--fixed-r-m-s", type=float, default=0.003,
                         help="placeholder constant burn rate, m/s")
    parser.add_argument("--v-flame", type=float, default=ignition.V_FLAME_SPREAD,
                         help="flame-spread velocity, m/s")
    parser.add_argument("--mode", choices=["live", "from-snapshots"], default="live")
    parser.add_argument("--snapshot-dir", default=None)
    args = parser.parse_args()

    levelset.numba_warmup()
    run_interactive_viewer(
        shape=args.shape, ignition_height_pct=args.ignition_height_pct, resolution=args.resolution,
        n_steps=args.n_steps, dt_macro=args.dt_macro, fixed_r_m_s=args.fixed_r_m_s,
        outer_radius=args.outer_radius, core_or_inner_radius=args.core_radius,
        length=args.length, star_points=args.star_points, point_radius=args.point_radius,
        fillet_radius=args.fillet_radius,
        mode=args.mode, snapshot_dir=args.snapshot_dir, v_flame=args.v_flame,
    )


if __name__ == "__main__":
    main()
