"""The initial signed-distance field's zero set (Step 3.3).

Everything the level set does is downstream of where phi=0 sits at t=0. It used
to be reconstructed from a boolean mask, which cannot know where inside a cell
the boundary lies, so the surface was quantized to the grid: marching cubes then
measured a staircase, A_b(0) ran +3% to +5% high, and refining the grid did not
help. `core_zero_field_2d` places the zero set on the true port boundary
analytically, and `core_sdf_2d` fast-marches it into a distance.

These tests check the two properties everything else depends on:
  1. the field's SIGN reproduces the solid mask exactly (no geometry moved), and
  2. its ZERO SET is the analytic boundary, not a pixel staircase.
"""

import math

import numpy as np
import pytest

from rocket_sim.grain_shapes import (
    BatesGrainParams, CGrainParams, DGrainParams, DxfGrainParams,
    FinocylGrainParams, MoonGrainParams, RodTubeGrainParams, StarGrainParams,
    XCoreGrainParams, build_2d_cross_section_mask, core_sdf_2d,
    core_zero_field_2d)

MM = 1.0e-3
R = 30 * MM

_CIRCLE = np.column_stack([12 * MM * np.cos(np.linspace(0, 2 * math.pi, 361)[:-1]),
                           12 * MM * np.sin(np.linspace(0, 2 * math.pi, 361)[:-1])])

SHAPES = {
    "bates": BatesGrainParams(R, 10 * MM, 100 * MM),
    "star": StarGrainParams(R, 8 * MM, 18 * MM, 6, 1.5 * MM, 100 * MM),
    "finocyl": FinocylGrainParams(R, 9 * MM, 5, 3 * MM, 8 * MM, 100 * MM),
    "moon": MoonGrainParams(R, 10 * MM, 5 * MM, 100 * MM),
    "xcore": XCoreGrainParams(R, 4 * MM, 20 * MM, 100 * MM),
    "cgrain": CGrainParams(R, 8 * MM, 0.0, 100 * MM),
    "dgrain": DGrainParams(R, 5 * MM, 100 * MM),
    "rodtube": RodTubeGrainParams(R, 10 * MM, 20 * MM, 100 * MM),
    "dxf": DxfGrainParams(R, 100 * MM, _CIRCLE),
}


def _grid(n=401):
    centers = np.linspace(-1.15 * R, 1.15 * R, n)
    x, y = np.meshgrid(centers, centers, indexing="ij")
    return x, y, float(centers[1] - centers[0])


@pytest.mark.parametrize("shape", sorted(SHAPES))
def test_the_seed_sign_reproduces_the_solid_mask(shape):
    """phi > 0 = solid. If this drifts, the grain itself has changed shape."""
    x, y, _ = _grid()
    field = core_zero_field_2d(shape, SHAPES[shape], x, y)
    mask = build_2d_cross_section_mask(shape, SHAPES[shape], x, y)
    assert np.array_equal(field > 0.0, mask)


@pytest.mark.parametrize("shape", sorted(SHAPES))
def test_redistancing_preserves_the_sign_everywhere(shape):
    """skfmm must move the values, never the interface."""
    x, y, cell = _grid()
    field = core_zero_field_2d(shape, SHAPES[shape], x, y)
    sdf = core_sdf_2d(shape, SHAPES[shape], x, y, cell, cell)
    assert np.array_equal(np.sign(sdf), np.sign(field))


def test_a_circular_core_seeds_its_own_exact_distance():
    """`r - r_c` IS the signed distance for a BATES, so redistancing it must be
    a no-op to within the fast marcher's first-order truncation."""
    params = SHAPES["bates"]
    x, y, cell = _grid()
    exact = np.hypot(x, y) - params.core_radius
    assert np.array_equal(core_zero_field_2d("bates", params, x, y), exact)

    sdf = core_sdf_2d("bates", params, x, y, cell, cell)
    near_front = np.abs(exact) < 5 * cell
    assert np.max(np.abs(sdf - exact)[near_front]) < 0.25 * cell


def test_the_mask_only_ports_are_clipped_to_the_outer_diameter():
    """`_port_mask_2d` intersects every port with the OD disk, so outside the
    grain the field must read solid -- that is the case, and it must never
    appear as a burning surface."""
    x, y, _ = _grid()
    outside = np.hypot(x, y) > R
    for shape in ("cgrain", "dgrain", "rodtube", "dxf"):
        field = core_zero_field_2d(shape, SHAPES[shape], x, y)
        assert np.all(field[outside] > 0.0), shape


def test_the_dxf_field_is_the_exact_distance_to_its_polygon():
    """A 360-gon of radius 12 mm is a circle to 1e-4 relative, so the polygon
    distance must reproduce `r - 12 mm` away from the vertices."""
    x, y, _ = _grid()
    field = core_zero_field_2d("dxf", SHAPES["dxf"], x, y)
    radius = np.hypot(x, y)
    interior = (radius > 2 * MM) & (radius < R)
    assert np.max(np.abs(field - (radius - 12 * MM))[interior]) < 1e-5


def test_the_slot_ports_place_their_walls_where_the_parameters_say():
    """Zero crossings, read straight off the analytic field."""
    x, y, _ = _grid()

    # The flat face sits at x = slot_offset, so the field is offset - x there.
    dgrain = core_zero_field_2d("dgrain", SHAPES["dgrain"], x, y)
    near_axis = (np.abs(y) < 1e-9) & (np.abs(x) < 4 * MM)
    assert np.allclose(dgrain[near_axis], (5 * MM - x)[near_axis])

    rodtube = core_zero_field_2d("rodtube", SHAPES["rodtube"], x, y)
    radius = np.hypot(x, y)
    inside_rod = radius < 10 * MM
    assert np.allclose(rodtube[inside_rod], (10 * MM - radius)[inside_rod])
    in_wall = radius > 20 * MM
    assert np.allclose(rodtube[in_wall], (radius - 20 * MM)[in_wall])
