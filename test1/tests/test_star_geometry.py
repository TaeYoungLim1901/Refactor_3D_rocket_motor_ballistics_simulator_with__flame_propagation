"""Invariants for the CAD-style star port boundary r(theta) (plan Step 7).

The construction guarantees, by design: tips exactly on the point_radius
circle, valleys exactly on the core_radius circle, straight tangent flanks,
C0 continuity at the arc/flank junctions, monotone decrease across the
half-sector, and N-fold periodicity. Each is asserted here directly.
"""

import math

import numpy as np
import pytest

from rocket_sim.grain_shapes import (
    StarGrainParams,
    core_boundary_radius,
    validate_star_params,
)

MM = 1.0e-3


def make_params(rf_mm=0.0, n=5):
    return StarGrainParams(
        outer_radius=30.0 * MM, core_radius=8.0 * MM, point_radius=18.0 * MM,
        star_points=n, fillet_radius=rf_mm * MM, length=100.0 * MM,
    )


@pytest.mark.parametrize("rf_mm", [0.0, 1.0, 2.0])
@pytest.mark.parametrize("n", [3, 5, 8])
def test_tip_and_valley_anchors(rf_mm, n):
    p = make_params(rf_mm, n)
    beta = math.pi / n
    r = core_boundary_radius("star", p, np.array([0.0, beta]))
    assert abs(r[0] - p.point_radius) < 1e-12   # tip apex on R_p circle
    assert abs(r[1] - p.core_radius) < 1e-12    # valley bottom on R_c circle


@pytest.mark.parametrize("rf_mm", [0.0, 1.0, 2.0, 3.0])
def test_monotone_and_continuous_across_sector(rf_mm):
    p = make_params(rf_mm)
    beta = math.pi / p.star_points
    u = np.linspace(0.0, beta, 20001)
    r = core_boundary_radius("star", p, u)
    # bounded by the anchor circles
    assert r.max() <= p.point_radius + 1e-12
    assert r.min() >= p.core_radius - 1e-12
    # monotone non-increasing tip -> valley
    assert np.all(np.diff(r) <= 1e-12)
    # C0 continuity everywhere (max jump between adjacent dense samples
    # bounded by slope*du; 20001 samples over ~0.63 rad -> du ~ 3e-5)
    assert np.max(np.abs(np.diff(r))) < 5e-6


def test_rf_zero_degenerates_to_straight_flank():
    p = make_params(0.0)
    n = p.star_points
    beta = math.pi / n
    # closed-form polar line through A = (R_p, 0) and V = R_c*(cos b, sin b)
    ax, ay = p.point_radius, 0.0
    vx, vy = p.core_radius * math.cos(beta), p.core_radius * math.sin(beta)
    tx, ty = vx - ax, vy - ay
    nx, ny = -ty, tx
    norm = math.hypot(nx, ny)
    c = (nx * ax + ny * ay) / norm
    if c < 0.0:  # orient the unit normal away from the origin
        nx, ny, c = -nx, -ny, -c
    h = c
    phi = math.atan2(ny, nx)
    u = np.linspace(1e-6, beta - 1e-6, 999)
    r = core_boundary_radius("star", p, u)
    r_line = h / np.cos(u - phi)
    assert np.max(np.abs(r - r_line)) < 1e-12


def test_periodicity():
    p = make_params(2.0)
    theta = np.linspace(0.0, 2.0 * math.pi, 1013)
    r0 = core_boundary_radius("star", p, theta)
    r1 = core_boundary_radius("star", p, theta + 2.0 * math.pi / p.star_points)
    assert np.max(np.abs(r0 - r1)) < 1e-12


def test_fillet_rounds_the_tip():
    """With a fillet the boundary must leave the tip more gently: r at a
    small angle off the tip axis is strictly larger than the sharp
    (rf = 0) polygon flank there."""
    u_probe = np.array([0.02])
    r_sharp = core_boundary_radius("star", make_params(0.0), u_probe)[0]
    r_fillet = core_boundary_radius("star", make_params(3.0), u_probe)[0]
    assert r_fillet > r_sharp


def test_validation_rejects_impossible_geometry():
    with pytest.raises(ValueError):
        validate_star_params(make_params(5.1))  # rf >= (R_p - R_c)/2
    # feasibility is stricter than the plan's D >= 2 r_f bound: for extreme
    # fillets the tangency ordering inverts (tip tangency angle passes the
    # valley one) even though the tangent line exists -- must be rejected,
    # not silently drawn discontinuous.
    with pytest.raises(ValueError):
        validate_star_params(make_params(4.0, n=5))
    with pytest.raises(ValueError):
        validate_star_params(make_params(4.0, n=8))  # here even D < 2 r_f
    bad = StarGrainParams(outer_radius=30 * MM, core_radius=8 * MM,
                          point_radius=31 * MM, star_points=5,
                          fillet_radius=0.0, length=0.1)
    with pytest.raises(ValueError):
        validate_star_params(bad)               # web <= 0
    bad2 = StarGrainParams(outer_radius=30 * MM, core_radius=18 * MM,
                           point_radius=8 * MM, star_points=5,
                           fillet_radius=0.0, length=0.1)
    with pytest.raises(ValueError):
        validate_star_params(bad2)              # R_p <= R_c


def test_scalar_and_2d_theta_shapes():
    p = make_params(1.0)
    r_scalar = core_boundary_radius("star", p, 0.0)
    assert np.shape(r_scalar) == ()
    theta_2d = np.linspace(0, 2 * math.pi, 64).reshape(8, 8)
    r_2d = core_boundary_radius("star", p, theta_2d)
    assert r_2d.shape == (8, 8)


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-v"]))
