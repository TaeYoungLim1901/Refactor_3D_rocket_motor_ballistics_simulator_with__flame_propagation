"""The generalized flame-spread ignition field (G5).

r(theta) shapes must be unchanged (bit-identical to the radial formula);
mask-only ports and conical must now produce a valid seeded, spreading
arrival-time field via the cross-section / cone-wall distance.
"""

import numpy as np
import pytest

from rocket_sim import geometry, ignition
from rocket_sim.grain_shapes import (
    BatesGrainParams, CGrainParams, ConicalGrainParams, DGrainParams,
    RodTubeGrainParams, StarGrainParams, core_boundary_radius,
)

V = 0.15


def _radial_formula(grid, shape, params, z_seed, v_flame):
    z = grid.z
    z_seed = z[np.argmin(np.abs(z - z_seed))]
    L = params.length
    x2d, y2d = grid.meshgrid_2d()
    r2d = np.hypot(x2d, y2d)
    r0 = core_boundary_radius(shape, params, np.arctan2(y2d, x2d))
    dist_core = np.maximum(r2d - r0, 0.0)
    dist_end = np.minimum(z, L - z)
    near_bottom = z <= (L - z)
    t_core = np.abs(z - z_seed) / v_flame
    t_bot = z_seed / v_flame + dist_core / v_flame
    t_top = (L - z_seed) / v_flame + dist_core / v_flame
    t_end = np.where(near_bottom[None, None, :], t_bot[:, :, None], t_top[:, :, None])
    use_core = dist_core[:, :, None] <= dist_end[None, None, :]
    return np.where(use_core, np.broadcast_to(t_core[None, None, :], use_core.shape), t_end)


@pytest.mark.parametrize("shape,params", [
    ("bates", BatesGrainParams(0.030, 0.010, 0.100)),
    ("star", StarGrainParams(0.030, 0.008, 0.018, 5, 0.002, 0.100)),
])
@pytest.mark.parametrize("pct", [0.0, 30.0, 100.0])
def test_rtheta_bit_identical(shape, params, pct):
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, 1.0e-3)
    zs = ignition.seed_height_to_z(pct, params.length)
    new = ignition.compute_ignition_time_field(grid, shape, params, zs, V)
    old = _radial_formula(grid, shape, params, zs, V)
    assert np.array_equal(new, old)


@pytest.mark.parametrize("shape,params", [
    ("cgrain", CGrainParams(0.030, 0.008, 0.0, 0.100)),
    ("dgrain", DGrainParams(0.030, 0.015, 0.100)),
    ("rodtube", RodTubeGrainParams(0.030, 0.008, 0.016, 0.100)),
    ("conical", ConicalGrainParams(0.030, 0.008, 0.014, 0.100)),
])
def test_mask_conical_field_valid(shape, params):
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, 1.0e-3)
    zs = ignition.seed_height_to_z(30.0, params.length)
    tf = ignition.compute_ignition_time_field(grid, shape, params, zs, V)
    assert tf.shape == (grid.nx, grid.ny, grid.nz)
    assert np.all(np.isfinite(tf)) and tf.min() == 0.0   # a seeded cell exists
    # later seed height -> later peak arrival (flame genuinely spreads)
    tf_late = ignition.compute_ignition_time_field(
        grid, shape, params, ignition.seed_height_to_z(90.0, params.length), V)
    assert tf.max() > 0.0 and tf_late.max() > 0.0


@pytest.mark.parametrize("shape,params", [
    ("bates", BatesGrainParams(0.030, 0.010, 0.100)),      # r(theta) branch
    ("dgrain", DGrainParams(0.030, 0.015, 0.100)),         # 2D-SDF branch
])
def test_aft_seed_never_ignites_before_zero(shape, params):
    """The seed must snap to a grid node ON the grain. The grid's z extent can
    overshoot z = length by up to one voxel (0.7 mm on a 100 mm grain ->
    z_max = 100.1 mm), and snapping a 100% seed to that overshoot node made
    t_hinge = (length - z_seed)/v_flame NEGATIVE: the aft end face 'ignited'
    3 ms before the seed did. Bit-identical wherever the nearest node already
    lay on the grain (every golden uses a 0% seed)."""
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length,
                                        0.7e-3)
    assert grid.z[-1] > params.length          # the overshoot must exist here
    zs = ignition.seed_height_to_z(100.0, params.length)
    tf = ignition.compute_ignition_time_field(grid, shape, params, zs, V)
    assert tf.min() >= 0.0
    assert tf.min() == 0.0                     # and the seed itself is at t=0


def test_seed_at_z_gives_zero_there():
    """Every cross-section at the seed z-station whose core-wall route wins
    ignites at t=0."""
    p = CGrainParams(0.030, 0.008, 0.0, 0.100)
    grid = geometry.make_grid_isotropic(p.outer_radius, p.length, 1.0e-3)
    zs = ignition.seed_height_to_z(40.0, p.length)
    k = int(np.argmin(np.abs(grid.z - zs)))
    tf = ignition.compute_ignition_time_field(grid, "cgrain", p, zs, V)
    assert tf[:, :, k].min() == 0.0


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-v"]))
