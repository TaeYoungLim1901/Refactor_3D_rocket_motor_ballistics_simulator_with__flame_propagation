"""Invariants for the G1 grain shapes: finocyl, moon burner, x-core.

All three are star-shaped about the motor axis, so the shared r(theta)
boundary + mask -> EDT -> extrude pipeline and the ignition arrival-time
field apply unchanged. Closed-form anchor values are asserted per shape.
"""

import math

import numpy as np
import pytest

from rocket_sim.grain_shapes import (
    FinocylGrainParams,
    MoonGrainParams,
    XCoreGrainParams,
    build_grain_sdf,
    core_boundary_radius,
    validate_finocyl_params,
    validate_moon_params,
    validate_xcore_params,
)

MM = 1.0e-3


def finocyl(core=10.0, n=6, w=4.0, lf=10.0):
    return FinocylGrainParams(outer_radius=30 * MM, core_radius=core * MM,
                              fin_count=n, fin_width=w * MM, fin_length=lf * MM,
                              length=100 * MM)


def moon(core=10.0, off=4.0):
    return MoonGrainParams(outer_radius=30 * MM, core_radius=core * MM,
                           core_offset=off * MM, length=100 * MM)


def xcore(w=8.0, sl=40.0):
    return XCoreGrainParams(outer_radius=30 * MM, slot_width=w * MM,
                            slot_length=sl * MM, length=100 * MM)


# ---------------- finocyl ----------------

def test_finocyl_anchors():
    p = finocyl()
    beta = math.pi / p.fin_count
    r = core_boundary_radius("finocyl", p, np.array([0.0, beta]))
    assert abs(r[0] - (p.core_radius + p.fin_length)) < 1e-12  # fin tip
    assert abs(r[1] - p.core_radius) < 1e-12                   # between fins


def test_finocyl_fin_width_and_periodicity():
    p = finocyl()
    # just inside the slot flank: r = half_w / sin(u) at angles where the
    # side wall governs; sample where sin(u)*r_tip > half_w
    u = np.array([0.3])
    r = core_boundary_radius("finocyl", p, u)
    expect = max(p.core_radius, (p.fin_width / 2.0) / math.sin(0.3))
    assert abs(r[0] - expect) < 1e-12
    theta = np.linspace(0, 2 * math.pi, 733)
    r0 = core_boundary_radius("finocyl", p, theta)
    r1 = core_boundary_radius("finocyl", p, theta + 2 * math.pi / p.fin_count)
    assert np.max(np.abs(r0 - r1)) < 1e-12
    assert r0.min() >= p.core_radius - 1e-12
    # the farthest boundary point is the slot corner, hypot(tip, half-width)
    r_corner = math.hypot(p.core_radius + p.fin_length, p.fin_width / 2.0)
    assert r0.max() <= r_corner + 1e-12


def test_finocyl_validation():
    with pytest.raises(ValueError):
        validate_finocyl_params(finocyl(core=10.0, w=25.0))     # half-width >= core
    with pytest.raises(ValueError):
        validate_finocyl_params(finocyl(core=10.0, lf=25.0))    # tips beyond OD


# ---------------- moon ----------------

def test_moon_anchors():
    p = moon()
    r = core_boundary_radius("moon", p, np.array([0.0, math.pi]))
    assert abs(r[0] - (p.core_offset + p.core_radius)) < 1e-12  # toward offset
    assert abs(r[1] - (p.core_radius - p.core_offset)) < 1e-12  # away from it


def test_moon_is_the_offset_circle():
    p = moon()
    theta = np.linspace(0, 2 * math.pi, 541)
    r = core_boundary_radius("moon", p, theta)
    # every boundary point must be at distance R_c from the offset center
    x, y = r * np.cos(theta), r * np.sin(theta)
    dist = np.hypot(x - p.core_offset, y)
    assert np.max(np.abs(dist - p.core_radius)) < 1e-12


def test_moon_validation():
    with pytest.raises(ValueError):
        validate_moon_params(moon(core=10.0, off=10.0))   # axis outside core
    with pytest.raises(ValueError):
        validate_moon_params(moon(core=27.0, off=4.0))    # web <= 0


# ---------------- xcore ----------------

def test_xcore_anchors():
    p = xcore()
    a, h = p.slot_length / 2.0, p.slot_width / 2.0
    r = core_boundary_radius(
        "xcore", p, np.array([0.0, math.pi / 2.0, math.pi, math.pi / 4.0]))
    assert abs(r[0] - a) < 1e-12 and abs(r[1] - a) < 1e-12 and abs(r[2] - a) < 1e-12
    # at 45 deg both arms give the side-wall radius h/sin(45)
    assert abs(r[3] - h / math.sin(math.pi / 4.0)) < 1e-12


def test_xcore_symmetry():
    p = xcore()
    theta = np.linspace(0, 2 * math.pi, 613)
    r0 = core_boundary_radius("xcore", p, theta)
    r1 = core_boundary_radius("xcore", p, theta + math.pi / 2.0)
    assert np.max(np.abs(r0 - r1)) < 1e-12


def test_xcore_validation():
    with pytest.raises(ValueError):
        validate_xcore_params(xcore(w=8.0, sl=7.0))   # length <= width
    with pytest.raises(ValueError):
        validate_xcore_params(xcore(sl=61.0))         # tips beyond OD


# ---------------- SDF pipeline sanity ----------------

@pytest.mark.parametrize("shape,params,inside_port", [
    ("finocyl", finocyl(), (0.0, 0.0)),
    ("moon", moon(), (0.0, 0.0)),
    ("xcore", xcore(), (15.0 * MM, 0.0)),   # on the x slot arm
])
def test_sdf_signs(shape, params, inside_port):
    n = 81
    x = np.linspace(-35 * MM, 35 * MM, n)
    xx, yy = np.meshgrid(x, x, indexing="ij")
    z = np.linspace(0.0, params.length, 41)
    phi = build_grain_sdf(shape, params, xx, yy, z)
    ix = int(np.argmin(np.abs(x - inside_port[0])))
    iy = int(np.argmin(np.abs(x - inside_port[1])))
    assert phi[ix, iy, 20] < 0.0          # port interior is gas
    iw = int(np.argmin(np.abs(x - 27 * MM)))
    i0 = int(np.argmin(np.abs(x - 0.0)))
    assert phi[iw, i0, 20] > 0.0          # mid-web is solid


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-v"]))
