"""Invariants for the G2 mask-only grain shapes: cgrain, dgrain, rodtube.

These ports are not star-shaped about the motor axis, so they bypass r(theta)
entirely: the 2D solid mask is built directly. The level set is NOT seeded from
that mask -- see `grain_shapes.core_zero_field_2d` and tests/test_core_sdf.py.
"""

import math

import numpy as np
import pytest

from rocket_sim.grain_shapes import (
    MASK_ONLY_SHAPES,
    CGrainParams,
    DGrainParams,
    RodTubeGrainParams,
    build_2d_cross_section_mask,
    build_grain_sdf,
    core_boundary_radius,
    validate_cgrain_params,
    validate_dgrain_params,
    validate_rodtube_params,
)

MM = 1.0e-3


def grids():
    n = 121
    x = np.linspace(-35 * MM, 35 * MM, n)
    xx, yy = np.meshgrid(x, x, indexing="ij")
    return x, xx, yy


def at(x, xx_val, yy_val):
    return (int(np.argmin(np.abs(x - xx_val))), int(np.argmin(np.abs(x - yy_val))))


def cgrain(w=8.0, off=0.0):
    return CGrainParams(outer_radius=30 * MM, slot_width=w * MM,
                        slot_offset=off * MM, length=100 * MM)


def dgrain(off=15.0):
    return DGrainParams(outer_radius=30 * MM, slot_offset=off * MM, length=100 * MM)


def rodtube(rod=8.0, bore=16.0):
    return RodTubeGrainParams(outer_radius=30 * MM, rod_radius=rod * MM,
                              core_radius=bore * MM, length=100 * MM)


def test_cgrain_mask():
    x, xx, yy = grids()
    solid = build_2d_cross_section_mask("cgrain", cgrain(), xx, yy)
    assert not solid[at(x, 20 * MM, 0.0)]          # inside the slot: gas
    assert solid[at(x, -20 * MM, 0.0)]             # opposite side: solid
    assert solid[at(x, 20 * MM, 10 * MM)]          # beside the slot: solid
    assert solid[at(x, 34 * MM, 0.0)]              # beyond OD: case (solid)


def test_dgrain_mask():
    x, xx, yy = grids()
    solid = build_2d_cross_section_mask("dgrain", dgrain(), xx, yy)
    assert not solid[at(x, 20 * MM, 0.0)]          # beyond the flat: gas
    assert solid[at(x, 10 * MM, 0.0)]              # inside the flat: solid
    assert solid[at(x, 0.0, 0.0)]                  # axis: solid (D body)


def test_rodtube_mask():
    x, xx, yy = grids()
    solid = build_2d_cross_section_mask("rodtube", rodtube(), xx, yy)
    assert solid[at(x, 4 * MM, 0.0)]               # inside the rod: solid
    assert not solid[at(x, 12 * MM, 0.0)]          # annular port: gas
    assert solid[at(x, 22 * MM, 0.0)]              # tube web: solid


def test_sdf_signs_full_pipeline():
    x, xx, yy = grids()
    z = np.linspace(0.0, 0.1, 41)
    for shape, params, port_pt, solid_pt in [
        ("cgrain", cgrain(), (20 * MM, 0.0), (-20 * MM, 0.0)),
        ("dgrain", dgrain(), (22 * MM, 0.0), (-10 * MM, 0.0)),
        ("rodtube", rodtube(), (12 * MM, 0.0), (22 * MM, 0.0)),
    ]:
        phi = build_grain_sdf(shape, params, xx, yy, z)
        ip = at(x, *port_pt)
        isld = at(x, *solid_pt)
        assert phi[ip[0], ip[1], 20] < 0.0, shape
        assert phi[isld[0], isld[1], 20] > 0.0, shape


def test_no_r_theta_for_mask_shapes():
    for shape, params in [("cgrain", cgrain()), ("dgrain", dgrain()),
                          ("rodtube", rodtube())]:
        assert shape in MASK_ONLY_SHAPES
        with pytest.raises(ValueError, match="not star-shaped"):
            core_boundary_radius(shape, params, np.array([0.0]))


def test_validation():
    with pytest.raises(ValueError):
        validate_cgrain_params(cgrain(off=31.0))       # offset beyond OD
    with pytest.raises(ValueError):
        validate_dgrain_params(dgrain(off=0.0))        # flat through the axis
    with pytest.raises(ValueError):
        validate_rodtube_params(rodtube(rod=16.0, bore=16.0))  # rod == bore


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-v"]))
