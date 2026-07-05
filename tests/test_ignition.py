import numpy as np
import pytest

from rocket_sim import geometry, ignition
from rocket_sim.grain_shapes import core_boundary_radius

V_FLAME = 0.2


def _grid(params, resolution=41):
    # odd resolution: grid.x/grid.y then have a coordinate exactly at 0,
    # so a "theta=0, y=0" test point isn't off by half a grid cell.
    return geometry.make_grid(params.outer_radius, params.length, resolution, resolution, resolution)


def test_full_ring_seeded_simultaneously(bates_params):
    """At the seed height, every angle around the core wall should ignite
    at (approximately) the same instant -- the seed is the full ring/
    perimeter, not a single point."""
    grid = _grid(bates_params)
    z_seed = ignition.seed_height_to_z(50.0, bates_params.length)
    t_ignite = ignition.compute_ignition_time_field(grid, "bates", bates_params, z_seed, V_FLAME)

    k_seed = int(np.argmin(np.abs(grid.z - z_seed)))
    ix_core = int(np.argmin(np.abs(grid.x - bates_params.core_radius)))

    values = []
    for iy in range(grid.ny):
        y = grid.y[iy]
        if abs(y) > bates_params.core_radius * 0.9:
            continue
        values.append(t_ignite[ix_core, iy, k_seed])
    assert np.allclose(values, 0.0, atol=1e-9)


def test_core_wall_route_matches_flame_spread_formula(bates_params):
    """Core-wall points, at z away from either end, ignite at
    |z - z_seed| / V_f. Restricted to a comfortably-interior z range: right
    at an end (or within about a cell of it), whether the core-wall or
    end-face route applies is a genuine (and separately tested) boundary
    case, not what this test is checking."""
    grid = _grid(bates_params)
    z_seed = ignition.seed_height_to_z(50.0, bates_params.length)
    t_ignite = ignition.compute_ignition_time_field(grid, "bates", bates_params, z_seed, V_FLAME)

    ix_core = int(np.argmin(np.abs(grid.x - bates_params.core_radius)))
    cy = grid.ny // 2
    assert grid.y[cy] == 0.0  # odd resolution guarantees this

    for k in range(grid.nz // 4, 3 * grid.nz // 4):
        z = grid.z[k]
        expected = abs(z - z_seed) / V_FLAME
        assert t_ignite[ix_core, cy, k] == pytest.approx(expected, abs=1e-9)


def test_bates_end_face_route_is_exact(bates_params):
    """For BATES, the end-face route (radial spread from the core-wall
    hinge) is exact: t = t_hinge + (r - core_radius) / V_f."""
    grid = _grid(bates_params)
    z_seed = ignition.seed_height_to_z(0.0, bates_params.length)  # seed at the bottom hinge itself
    t_ignite = ignition.compute_ignition_time_field(grid, "bates", bates_params, z_seed, V_FLAME)

    cy = grid.ny // 2
    assert grid.y[cy] == 0.0
    ix_core = int(np.argmin(np.abs(grid.x - bates_params.core_radius)))
    for ix in range(ix_core, grid.nx):
        r = grid.x[ix]
        if r <= bates_params.core_radius:
            continue
        expected = 0.0 + (r - bates_params.core_radius) / V_FLAME
        assert t_ignite[ix, cy, 0] == pytest.approx(expected, abs=1e-9)


def test_interior_slice_independent_of_radius(bates_params):
    """A z-slice strictly interior (far from either end) should show the
    SAME ignition time at every radius -- material at that z-station,
    however deep, inherits the z-station's core-wall ignition time rather
    than a separately (and incorrectly) end-face-derived value. This is a
    regression test for a bug where a naive min() of both routes let the
    end-face formula leak an erroneously early time into interior slices."""
    grid = _grid(bates_params)
    z_seed = ignition.seed_height_to_z(0.0, bates_params.length)
    t_ignite = ignition.compute_ignition_time_field(grid, "bates", bates_params, z_seed, V_FLAME)

    cy = grid.ny // 2
    k_mid = grid.nz // 2
    ix_core = int(np.argmin(np.abs(grid.x - bates_params.core_radius)))
    values = t_ignite[ix_core:, cy, k_mid]
    assert np.allclose(values, values[0], atol=1e-9)
    assert values[0] == pytest.approx(grid.z[k_mid] / V_FLAME, abs=1e-9)


def test_star_end_face_route_is_conservative_upper_bound(star_params):
    """For STAR, the closed-form end-face route is a conservative upper
    bound on the true nearest-ignited-boundary Euclidean distance (the
    boundary is scalloped, not circular, so 'radially outward at the same
    angle' need not be the true nearest path near the valleys)."""
    grid = _grid(star_params, resolution=49)
    z_seed = ignition.seed_height_to_z(0.0, star_params.length)
    t_ignite = ignition.compute_ignition_time_field(grid, "star", star_params, z_seed, V_FLAME)

    cy = grid.ny // 2
    assert grid.y[cy] == 0.0

    n_theta = 720
    theta_samples = np.linspace(0, 2 * np.pi, n_theta, endpoint=False)
    r0_samples = core_boundary_radius("star", star_params, theta_samples)
    bx = r0_samples * np.cos(theta_samples)
    by = r0_samples * np.sin(theta_samples)

    r0_at_theta0 = core_boundary_radius("star", star_params, 0.0)  # boundary AT the query angle
    checked = 0
    for ix in range(grid.nx // 2, grid.nx, 4):
        r = grid.x[ix]
        if r <= r0_at_theta0:
            continue  # still inside the (angle-dependent) core void at theta=0
        x, y = r, 0.0
        true_nearest_dist = np.min(np.sqrt((bx - x) ** 2 + (by - y) ** 2))
        true_arrival = true_nearest_dist / V_FLAME  # t_hinge=0 since z_seed=0

        closed_form = t_ignite[ix, cy, 0]
        assert closed_form >= true_arrival - 1e-6
        checked += 1
    assert checked > 0


def test_full_core_ignition_field_is_all_zero(bates_params):
    grid = _grid(bates_params)
    t_ignite = ignition.compute_full_core_ignition_time_field(grid)
    assert t_ignite.shape == (grid.nx, grid.ny, grid.nz)
    assert np.all(t_ignite == 0.0)
    assert np.all(ignition.compute_active_mask(t_ignite, t_sim=0.0))


def test_compute_active_mask_elementwise():
    t_ignite = np.array([0.0, 0.5, 1.0, 2.0])
    assert list(ignition.compute_active_mask(t_ignite, t_sim=1.0)) == [True, True, True, False]


def test_v_flame_must_be_positive(bates_params):
    grid = _grid(bates_params)
    with pytest.raises(ValueError):
        ignition.compute_ignition_time_field(grid, "bates", bates_params, z_seed=0.0, v_flame=0.0)
