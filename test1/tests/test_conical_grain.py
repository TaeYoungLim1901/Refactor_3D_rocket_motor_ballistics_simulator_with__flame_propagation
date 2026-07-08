"""Invariants for the conical grain: linearly tapered circular core.

Conical is the only shape whose cross-section varies along z, so it uses a
dedicated 3D analytic SDF (_conical_sdf) rather than the 2D extrude path.
"""

import numpy as np
import pytest

from rocket_sim import geometry
from rocket_sim.grain_shapes import (
    MASK_ONLY_SHAPES,
    ConicalGrainParams,
    build_grain_sdf,
    core_boundary_polylines,
    validate_conical_params,
)

MM = 1.0e-3


def conical(fwd=8.0, aft=14.0):
    return ConicalGrainParams(outer_radius=30 * MM, forward_core_radius=fwd * MM,
                              aft_core_radius=aft * MM, length=100 * MM)


def test_conical_uses_dedicated_sdf_not_the_mask_path():
    # conical has its own 3D SDF path and (since G5) supports partial
    # ignition via the cone-wall distance -- it is NOT a mask-only shape.
    assert "conical" not in MASK_ONLY_SHAPES


def test_core_radius_taper():
    """phi=0 crossing radius at interior z-slices matches r_c(z) = r_fwd +
    m z. (The exact caps z=0/length are all-phi<=0 burning faces with no
    radial crossing, and the grid overshoots z=length by up to one voxel,
    so the taper is checked strictly inside (0, length).)"""
    p = conical(8.0, 14.0)
    m = (p.aft_core_radius - p.forward_core_radius) / p.length
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 0.7 * MM)
    x2d, y2d = grid.meshgrid_2d()
    phi = build_grain_sdf("conical", p, x2d, y2d, grid.z)
    j0 = int(np.argmin(np.abs(grid.y)))
    xline = grid.x[grid.x >= 0]
    ix0 = np.where(grid.x >= 0)[0][0]
    for z_target in (0.1 * p.length, 0.5 * p.length, 0.9 * p.length):
        k = int(np.argmin(np.abs(grid.z - z_target)))
        r_expect = p.forward_core_radius + m * grid.z[k]
        col = phi[ix0:, j0, k]
        cross = np.where(np.diff(np.sign(col)))[0]
        assert cross.size >= 1, (z_target, "no crossing")
        r_cross = xline[cross[0]]
        assert abs(r_cross - r_expect) < 1.0 * MM, (z_target, r_cross, r_expect)


def test_signed_distance_scale():
    """phi is a true perpendicular distance: |phi| grows ~1 mm per mm away
    from the wall (unit gradient), not stretched by the taper."""
    p = conical(10.0, 10.0)   # zero taper -> straight cylinder, m = 0
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 1.0 * MM)
    x2d, y2d = grid.meshgrid_2d()
    phi = build_grain_sdf("conical", p, x2d, y2d, grid.z)
    k = grid.nz // 2
    j0 = int(np.argmin(np.abs(grid.y)))
    # true radial distance uses the actual y of this column (an even grid
    # puts j0 half a voxel off the axis), so phi == hypot(x, y0) - 10mm
    r = np.hypot(grid.x, grid.y[j0])
    sel = (np.abs(grid.x) > 2 * MM) & (np.abs(grid.x) < 25 * MM)
    resid = phi[sel, j0, k] - (r[sel] - 10 * MM)
    assert np.max(np.abs(resid)) < 1e-12


def test_export_forward_and_aft_circles():
    p = conical(8.0, 14.0)
    loops = core_boundary_polylines("conical", p, 1.0 * MM)
    assert len(loops) == 2
    r0 = np.hypot(loops[0][:, 0], loops[0][:, 1]).mean()
    r1 = np.hypot(loops[1][:, 0], loops[1][:, 1]).mean()
    assert abs(r0 - 8 * MM) < 1e-9 and abs(r1 - 14 * MM) < 1e-9


def test_validation():
    with pytest.raises(ValueError):
        validate_conical_params(conical(0.0, 14.0))     # zero radius
    with pytest.raises(ValueError):
        validate_conical_params(conical(8.0, 31.0))     # web <= 0


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-v"]))
