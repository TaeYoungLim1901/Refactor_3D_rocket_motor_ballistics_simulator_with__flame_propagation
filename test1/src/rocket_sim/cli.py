"""Phase 1 CLI harness: exercise the geometry + level-set engine with no GUI.

Uses a fixed, hardcoded test burn rate (ballistics isn't wired in until Phase 3).
Dumps phi snapshots + metadata to an output directory for the Phase 2 viewer.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from rocket_sim import geometry, grain_shapes, ignition, levelset, paths


def build_params(shape, outer_radius, core_or_inner_radius, length,
                  star_points, point_radius, fillet_radius=0.0):
    if shape == "bates":
        return grain_shapes.BatesGrainParams(
            outer_radius=outer_radius, core_radius=core_or_inner_radius, length=length,
        )
    elif shape == "star":
        return grain_shapes.StarGrainParams(
            outer_radius=outer_radius, core_radius=core_or_inner_radius,
            point_radius=point_radius, star_points=star_points,
            fillet_radius=fillet_radius, length=length,
        )
    raise ValueError(f"unknown shape: {shape!r}")


def run(args):
    params = build_params(
        args.shape, args.outer_radius, args.core_radius, args.length,
        args.star_points, args.point_radius, args.fillet_radius,
    )
    grid = geometry.make_grid(args.outer_radius, args.length, args.resolution,
                               args.resolution, args.resolution)
    x2d, y2d = grid.meshgrid_2d()
    phi = grain_shapes.build_grain_sdf(args.shape, params, x2d, y2d, grid.z)
    od_inhibited_mask = geometry.compute_inhibited_mask(grid, args.shape, params)
    z_seed = ignition.seed_height_to_z(args.ignition_height_pct, args.length)
    t_ignite = ignition.compute_ignition_time_field(grid, args.shape, params, z_seed, args.v_flame)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = {
        "shape": args.shape,
        "ignition_height_pct": args.ignition_height_pct,
        "nx": grid.nx, "ny": grid.ny, "nz": grid.nz,
        "dx": grid.dx, "dy": grid.dy, "dz": grid.dz,
        "n_macro_steps": args.n_macro_steps,
        "dt_macro": args.dt_macro,
    }
    (out_dir / "meta.json").write_text(json.dumps(meta, indent=2))

    print(f"shape={args.shape} ignition_height_pct={args.ignition_height_pct} "
          f"grid={grid.nx}x{grid.ny}x{grid.nz}")
    np.save(out_dir / "phi_step_0000.npy", phi)

    t_sim = 0.0
    for step in range(1, args.n_macro_steps + 1):
        active_mask = ignition.compute_active_mask(t_ignite, t_sim)
        combined_mask = od_inhibited_mask | ~active_mask
        ab = geometry.compute_burning_surface_area(phi, grid.dx, grid.dy, grid.dz,
                                                    inhibited_mask=combined_mask)
        vc = geometry.compute_free_volume(phi, grid.voxel_volume)
        F_field = np.where(combined_mask, 0.0, args.fixed_r_m_s)
        phi = levelset.advance_levelset(
            phi, grid.dx, grid.dy, grid.dz, F_field, od_inhibited_mask,
            dt_total=args.dt_macro,
        )
        t_sim += args.dt_macro
        print(f"step {step:4d}  Ab={ab:.6e} m^2  Vc={vc:.6e} m^3  "
              f"phi_min={phi.min():.4e}  phi_max={phi.max():.4e}")
        np.save(out_dir / f"phi_step_{step:04d}.npy", phi)


def main():
    parser = argparse.ArgumentParser(description="Phase 1 level-set burnback harness")
    parser.add_argument("--shape", choices=["bates", "star"], default="bates")
    parser.add_argument("--ignition-height-pct", type=float, default=0.0,
                         help="axial ignition seed location, 0-100 percent of length")
    parser.add_argument("--v-flame", type=float, default=ignition.V_FLAME_SPREAD,
                         help="flame-spread velocity, m/s")
    parser.add_argument("--outer-radius", type=float, default=0.03, help="meters")
    parser.add_argument("--core-radius", type=float, default=0.01,
                         help="BATES core radius, or Star valley (root) circle radius, meters")
    parser.add_argument("--length", type=float, default=0.10, help="meters")
    parser.add_argument("--star-points", type=int, default=5)
    parser.add_argument("--point-radius", type=float, default=0.018,
                         help="Star point tip circle radius, meters")
    parser.add_argument("--fillet-radius", type=float, default=0.0,
                         help="Star tip/valley fillet radius, meters")
    parser.add_argument("--resolution", type=int, default=48,
                         help="voxels per axis")
    parser.add_argument("--n-macro-steps", type=int, default=20)
    parser.add_argument("--dt-macro", type=float, default=0.1, help="seconds")
    parser.add_argument("--fixed-r-m-s", type=float, default=0.003,
                         help="placeholder constant burn rate, m/s")
    parser.add_argument("--out-dir", default=str(paths.OUTPUTS_DIR / "phase1"),
                         help="output directory for phi snapshots (defaults to "
                              "<project>/outputs/phase1, resolved relative to the "
                              "package so it is independent of the launch directory)")
    args = parser.parse_args()

    levelset.numba_warmup()
    run(args)


if __name__ == "__main__":
    main()
