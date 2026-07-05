import numpy as np
import pytest

from rocket_sim import geometry, grain_shapes


def test_inhibited_mask_is_od_only(bates_params):
    """Core and both end faces are never statically inhibited or statically
    exposed anymore -- see ignition.py for the dynamic, time-varying gating
    that replaced the old ignition_region concept."""
    grid = geometry.make_grid(bates_params.outer_radius, bates_params.length, 40, 40, 40)
    mask = geometry.compute_inhibited_mask(grid, "bates", bates_params)

    cx = cy = grid.nx // 2  # near the grain axis
    core_z_mid = grid.nz // 2
    assert not mask[cx, cy, core_z_mid]

    # a cell in the propellant annulus (not near axis, not near OD) adjacent to
    # the bottom/top end face
    r_idx = grid.nx // 2 + int(0.02 / grid.dx)  # partway between core and OD radius
    assert not mask[r_idx, cy, 0]
    assert not mask[r_idx, cy, grid.nz - 1]


def test_od_always_inhibited(bates_params):
    grid = geometry.make_grid(bates_params.outer_radius, bates_params.length, 40, 40, 40)
    mask = geometry.compute_inhibited_mask(grid, "bates", bates_params)
    mid_z = grid.nz // 2
    assert mask[0, grid.ny // 2, mid_z]  # grid edge is beyond OD, must be inhibited


def test_free_volume_zero_for_all_solid():
    phi = np.ones((6, 6, 6))
    assert geometry.compute_free_volume(phi, voxel_volume=1.0) == 0.0


def test_free_volume_counts_voided_voxels():
    phi = np.ones((4, 4, 4))
    phi[0, 0, 0] = -1.0
    phi[1, 1, 1] = -1.0
    assert geometry.compute_free_volume(phi, voxel_volume=2.0) == 4.0


def test_compute_burning_surface_profile_sums_to_total_area(bates_params):
    grid = geometry.make_grid(bates_params.outer_radius, bates_params.length, 40, 40, 40)
    x2d, y2d = grid.meshgrid_2d()
    phi = grain_shapes.build_grain_sdf("bates", bates_params, x2d, y2d, grid.z)
    inhibited = geometry.compute_inhibited_mask(grid, "bates", bates_params)

    ab_total, pb_profile = geometry.compute_burning_surface_profile(
        phi, grid.dx, grid.dy, grid.dz, inhibited_mask=inhibited)

    assert ab_total > 0.0
    assert abs(np.sum(pb_profile) * grid.dz - ab_total) < 1e-6 * ab_total


def test_compute_port_area_profile_matches_free_volume(bates_params):
    grid = geometry.make_grid(bates_params.outer_radius, bates_params.length, 40, 40, 40)
    x2d, y2d = grid.meshgrid_2d()
    phi = grain_shapes.build_grain_sdf("bates", bates_params, x2d, y2d, grid.z)

    area_profile = geometry.compute_port_area_profile(phi, grid.dx, grid.dy)
    vc = geometry.compute_free_volume(phi, grid.voxel_volume)

    assert vc > 0.0
    assert abs(np.sum(area_profile) * grid.dz - vc) < 1e-9 * vc


def test_burning_surface_area_zero_when_no_crossing():
    phi = np.ones((8, 8, 8))
    assert geometry.compute_burning_surface_area(phi, 1.0, 1.0, 1.0) == 0.0
    phi2 = -np.ones((8, 8, 8))
    assert geometry.compute_burning_surface_area(phi2, 1.0, 1.0, 1.0) == 0.0


def test_burning_surface_profile_zero_when_no_crossing():
    phi = np.ones((8, 8, 8))
    ab_total, pb_profile = geometry.compute_burning_surface_profile(phi, 1.0, 1.0, 1.0)
    assert ab_total == 0.0
    assert np.all(pb_profile == 0.0)
