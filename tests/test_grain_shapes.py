import numpy as np
from scipy import integrate

from rocket_sim import geometry, grain_shapes, ignition

V_FLAME = 0.2  # m/s, fast enough that a modest t_sim covers a useful ignited length


def _build(shape, params, resolution):
    grid = geometry.make_grid(params.outer_radius, params.length,
                               resolution, resolution, resolution)
    x2d, y2d = grid.meshgrid_2d()
    phi = grain_shapes.build_grain_sdf(shape, params, x2d, y2d, grid.z)
    return grid, phi


def _core_wall_only_active_mask(grid, shape, params, t_sim, v_flame=V_FLAME):
    """Seed ignition at the midpoint and evaluate well before the flame
    reaches either end face, isolating a purely core-wall-active scenario
    (requirement 1: the ends must not ignite until the front reaches them)."""
    assert t_sim < params.length / (2.0 * v_flame), "t_sim would reach an end face"
    od_inhibited = geometry.compute_inhibited_mask(grid, shape, params)
    z_seed = ignition.seed_height_to_z(50.0, params.length)
    t_ignite = ignition.compute_ignition_time_field(grid, shape, params, z_seed, v_flame)
    active = ignition.compute_active_mask(t_ignite, t_sim)
    return od_inhibited | ~active


def test_bates_core_wall_ignited_length_matches_flame_spread_rate(bates_params):
    """The ignited (and hence burning) core-wall length at time t_sim should
    match 2*V_f*t_sim exactly (requirement 1's flame-spread-rate contract),
    with the resulting Ab converging to the analytic lateral-surface formula
    for that ignited length as resolution increases."""
    t_sim = 0.15  # well within length/(2*V_FLAME) = 0.10/(2*0.2) = 0.25s
    ignited_length = 2.0 * V_FLAME * t_sim
    analytic = 2.0 * np.pi * bates_params.core_radius * ignited_length

    errors = []
    for resolution in (32, 64):
        grid, phi = _build("bates", bates_params, resolution)
        combined_mask = _core_wall_only_active_mask(grid, "bates", bates_params, t_sim)
        ab = geometry.compute_burning_surface_area(phi, grid.dx, grid.dy, grid.dz,
                                                     inhibited_mask=combined_mask)
        errors.append(abs(ab - analytic) / analytic)

    assert errors[0] < 0.20
    assert errors[1] < errors[0]


def test_bates_full_surface_area_matches_analytic_once_fully_ignited(bates_params):
    """Once the flame has had time to reach and cross both end faces, Ab
    should converge to lateral + both end-cap areas."""
    lateral = 2.0 * np.pi * bates_params.core_radius * bates_params.length
    end_caps = 2.0 * np.pi * (bates_params.outer_radius**2 - bates_params.core_radius**2)
    analytic = lateral + end_caps

    grid, phi = _build("bates", bates_params, 56)
    od_inhibited = geometry.compute_inhibited_mask(grid, "bates", bates_params)
    z_seed = ignition.seed_height_to_z(0.0, bates_params.length)
    t_ignite = ignition.compute_ignition_time_field(grid, "bates", bates_params, z_seed, V_FLAME)
    active = ignition.compute_active_mask(t_ignite, t_sim=1.0e6)  # arbitrarily far: fully ignited
    combined_mask = od_inhibited | ~active

    ab = geometry.compute_burning_surface_area(phi, grid.dx, grid.dy, grid.dz,
                                                inhibited_mask=combined_mask)
    assert abs(ab - analytic) / analytic < 0.15


def test_star_core_wall_ignited_length_matches_numeric_arc_length(star_params):
    n = star_params.star_points

    def r_of_theta(theta):
        folded = ((n * theta + np.pi) % (2 * np.pi)) - np.pi
        triangle = 1.0 - np.abs(folded) / np.pi
        return star_params.inner_radius + star_params.point_depth * triangle

    def dr_dtheta(theta, h=1e-6):
        return (r_of_theta(theta + h) - r_of_theta(theta - h)) / (2 * h)

    def ds(theta):
        r = r_of_theta(theta)
        drdt = dr_dtheta(theta)
        return np.sqrt(r**2 + drdt**2)

    perimeter, _ = integrate.quad(ds, 0.0, 2 * np.pi, limit=200,
                                   points=np.linspace(0, 2 * np.pi, 2 * n + 1))

    t_sim = 0.15  # well within star_params.length / (2*V_FLAME) = 0.25s
    ignited_length = 2.0 * V_FLAME * t_sim
    analytic = perimeter * ignited_length

    grid, phi = _build("star", star_params, 64)
    combined_mask = _core_wall_only_active_mask(grid, "star", star_params, t_sim)
    ab = geometry.compute_burning_surface_area(phi, grid.dx, grid.dy, grid.dz,
                                                inhibited_mask=combined_mask)

    assert abs(ab - analytic) / analytic < 0.15


def test_core_boundary_radius_matches_cross_section_mask(star_params):
    """core_boundary_radius(theta) (extracted for ignition.py's reuse) must
    stay consistent with build_2d_cross_section_mask's actual solid/void
    boundary -- sample points just inside/outside r0_core(theta) and check
    they land on the expected side of the mask."""
    theta = np.linspace(0, 2 * np.pi, 37, endpoint=False)
    r0 = grain_shapes.core_boundary_radius("star", star_params, theta)

    eps = 1e-5
    x_in = (r0 - eps) * np.cos(theta)
    y_in = (r0 - eps) * np.sin(theta)
    x_out = (r0 + eps) * np.cos(theta)
    y_out = (r0 + eps) * np.sin(theta)

    mask_in = grain_shapes.build_2d_cross_section_mask("star", star_params, x_in, y_in)
    mask_out = grain_shapes.build_2d_cross_section_mask("star", star_params, x_out, y_out)

    assert np.all(~mask_in)  # just inside the core boundary: void (not solid)
    assert np.all(mask_out)  # just outside: solid


def test_burning_surface_area_zero_when_no_crossing():
    phi = np.ones((8, 8, 8))
    assert geometry.compute_burning_surface_area(phi, 1.0, 1.0, 1.0) == 0.0
    phi2 = -np.ones((8, 8, 8))
    assert geometry.compute_burning_surface_area(phi2, 1.0, 1.0, 1.0) == 0.0
