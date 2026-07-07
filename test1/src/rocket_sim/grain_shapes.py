"""Propellant grain cross-section geometry and initial signed-distance construction.

Sign convention (fixed here, used everywhere else in the project):
    phi > 0 : solid, unburned propellant
    phi < 0 : burned-away gas region
    phi = 0 : burning front / grain surface

This convention (positive = remaining material) matches phi_t + F|grad phi| = 0
with F = burn rate >= 0 directly: solid phi decreases toward and past zero as
the front sweeps through, with no sign flip needed on F.

Grain axis is the z axis. Cross sections are built in the (x, y) plane and then
extruded along z and capped with flat end faces.
"""

import math
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import distance_transform_edt


@dataclass
class BatesGrainParams:
    outer_radius: float
    core_radius: float
    length: float


@dataclass
class StarGrainParams:
    """CAD-style star port: point tips lie exactly on the point_radius
    circle, valley bottoms exactly on the core_radius circle, straight
    flanks tangent to the fillet circles rounding both tips and valleys
    (fillet_radius = 0 degenerates to a sharp 2N-gon star)."""
    outer_radius: float
    core_radius: float     # R_c: valley (root) circle radius
    point_radius: float    # R_p: point tip circle radius
    star_points: int       # N
    fillet_radius: float   # r_f, applied at tips AND valleys
    length: float


def validate_star_params(p):
    """Raise ValueError for geometrically impossible star parameters."""
    if p.core_radius <= 0.0:
        raise ValueError("star: core radius must be > 0")
    if p.point_radius <= p.core_radius:
        raise ValueError("star: point radius must exceed core radius")
    if p.point_radius >= p.outer_radius:
        raise ValueError("star: point radius must be smaller than the outer radius (web > 0)")
    if p.fillet_radius < 0.0:
        raise ValueError("star: fillet radius must be >= 0")
    if p.fillet_radius >= (p.point_radius - p.core_radius) / 2.0:
        raise ValueError("star: fillet radius must be < (point radius - core radius) / 2")
    _star_flank_geometry(p)  # flank tangent existence/ordering/side checks


def _star_flank_geometry(p):
    """Solve the flank tangent construction for a star sector; raises
    ValueError when no well-formed flank exists.

    Returns (u_t, u_v, h_line, phi_line, ct, cv): tangency angles bounding
    the tip arc / flank / valley arc intervals, the flank line in polar form
    r(u) = h_line / cos(u - phi_line), and the fillet-circle center
    distances.

    Feasibility is STRICTER than the tangent-existence bound D >= 2 r_f from
    the plan: the internal tangent must also touch the tip circle on its
    outer (far-from-origin) side and the valley circle on its inner side,
    with the tangency angles ordered 0 <= u_t <= u_v <= beta. For extreme
    fillets the ordering inverts even though the tangent line itself exists
    (found by test: N=5, R_c=8, R_p=18, r_f=4 mm), which would leave a
    discontinuous boundary -- rejected here instead.
    """
    beta = math.pi / p.star_points
    rp, rc, rf = p.point_radius, p.core_radius, p.fillet_radius
    ct = rp - rf
    cv = rc + rf
    c_tip = np.array([ct, 0.0])
    c_val = np.array([cv * math.cos(beta), cv * math.sin(beta)])
    d_vec = c_val - c_tip
    dist = float(np.hypot(d_vec[0], d_vec[1]))
    if dist < 2.0 * rf:
        raise ValueError("star: fillet radius too large -- the internal common "
                         "tangent between tip and valley fillets does not exist")

    e_ang = math.atan2(d_vec[1], d_vec[0])
    chi = math.asin(2.0 * rf / dist) if rf > 0.0 else 0.0
    mid = 0.5 * (c_tip + c_val)
    tol = 1e-9 * rp
    for s in (1.0, -1.0):
        ang = e_ang + s * chi
        t_hat = np.array([math.cos(ang), math.sin(ang)])
        # tangency point = foot of the perpendicular from each center
        p_tip = mid + float(np.dot(c_tip - mid, t_hat)) * t_hat
        p_val = mid + float(np.dot(c_val - mid, t_hat)) * t_hat
        u_t = math.atan2(p_tip[1], p_tip[0])
        u_v = math.atan2(p_val[1], p_val[0])
        if not (-1e-12 <= u_t <= u_v <= beta + 1e-12):
            continue
        # side checks: the boundary runs on the OUTER side of the tip circle
        # (far intersection, + root) and the INNER side of the valley circle
        # (near intersection, - root); a tangent touching the wrong side
        # passes the ordering test on some degenerate configs but leaves a
        # discontinuous boundary.
        r_tip_outer = ct * math.cos(u_t) + math.sqrt(
            max(rf * rf - (ct * math.sin(u_t)) ** 2, 0.0))
        dv = beta - u_v
        r_val_inner = cv * math.cos(dv) - math.sqrt(
            max(rf * rf - (cv * math.sin(dv)) ** 2, 0.0))
        if (abs(float(np.hypot(p_tip[0], p_tip[1])) - r_tip_outer) > tol
                or abs(float(np.hypot(p_val[0], p_val[1])) - r_val_inner) > tol):
            continue
        n_hat = np.array([-t_hat[1], t_hat[0]])
        c_line = float(np.dot(n_hat, mid))
        if c_line < 0.0:
            n_hat, c_line = -n_hat, -c_line
        phi_line = math.atan2(n_hat[1], n_hat[0])
        return u_t, u_v, c_line, phi_line, ct, cv
    raise ValueError("star: fillet radius too large for a well-formed flank "
                     "(tangency ordering inverts) -- reduce the fillet radius")


def _star_boundary_radius(p, u):
    """r(u) for the star port boundary on the folded sector coordinate
    u in [0, beta], beta = pi/N (u = 0 on a tip axis, u = beta on a valley
    axis). u must be a 1-D float array.

    Construction (see plan section C-7): tip fillet circle of radius r_f
    centered at C_t = (R_p - r_f, 0) (so the rounded tip apex sits exactly
    on the R_p circle); valley fillet circle centered at distance
    R_c + r_f along the valley axis (valley bottom exactly on R_c); the
    flank is the internal common tangent of the two equal-radius circles,
    solved (with feasibility checks) in _star_flank_geometry. Piecewise in
    u: tip arc / straight flank in polar form r = h / cos(u - phi) /
    valley arc.
    """
    beta = math.pi / p.star_points
    rf = p.fillet_radius
    u_t, u_v, h_line, phi_line, ct, cv = _star_flank_geometry(p)

    r = np.empty_like(u)
    tip = u <= u_t
    valley = u >= u_v
    flank = ~(tip | valley)
    r[tip] = ct * np.cos(u[tip]) + np.sqrt(
        np.maximum(rf * rf - (ct * np.sin(u[tip])) ** 2, 0.0))
    r[flank] = h_line / np.cos(u[flank] - phi_line)
    dv = beta - u[valley]
    r[valley] = cv * np.cos(dv) - np.sqrt(
        np.maximum(rf * rf - (cv * np.sin(dv)) ** 2, 0.0))
    return r


def core_boundary_radius(shape, params, theta):
    """r0_core(theta): initial (t=0) core/void boundary radius at the given
    angle(s), radians. theta may be scalar or an array; vectorized.

    Used both to build the cross-section mask below and (in ignition.py) as
    the closed-form flame-arrival-time field's per-angle reference radius --
    kept as a single function so the two never drift apart.
    """
    theta = np.asarray(theta, dtype=float)

    if shape == "bates":
        return params.core_radius + 0.0 * theta
    elif shape == "star":
        validate_star_params(params)
        beta = math.pi / params.star_points
        # fold theta into the half-sector [0, beta]: 0 = tip axis, beta =
        # valley axis (tips at theta = 2*pi*k/N, matching the old branch)
        u = beta - np.abs(np.mod(theta, 2.0 * beta) - beta)
        r = _star_boundary_radius(params, np.atleast_1d(u).ravel().astype(float))
        return r.reshape(np.shape(u))
    else:
        raise ValueError(f"unknown grain shape: {shape!r}")


def build_2d_cross_section_mask(shape, params, x, y):
    """Boolean mask over the (x, y) grid, True where solid propellant.

    shape: "bates" or "star"
    params: BatesGrainParams or StarGrainParams
    x, y: 2D coordinate arrays (meters, meshgrid indexing="ij"), grain axis at x=y=0
    """
    r = np.sqrt(x**2 + y**2)
    theta = np.arctan2(y, x)
    core_mask = r <= core_boundary_radius(shape, params, theta)

    # Everything outside the core void is treated as solid, including beyond
    # outer_radius: the grain is case-bonded, so exterior-to-OD is inert case
    # material, not free/void space. This keeps the OD from ever appearing as
    # a spurious phi=0 crossing; geometry.compute_inhibited_mask separately
    # pins the true OD surface (at r ~= outer_radius) so it never burns.
    return ~core_mask


def sdf_from_mask_2d(mask, dx, dy):
    """Approximate 2D signed distance field from a boolean solid mask.

    mask: True = solid propellant
    Returns phi_2d: positive inside solid, negative in void/exterior.
    """
    dist_inside = distance_transform_edt(mask, sampling=(dx, dy))
    dist_outside = distance_transform_edt(~mask, sampling=(dx, dy))
    return np.where(mask, dist_inside, -dist_outside)


def extrude_and_cap(phi_2d, length, z):
    """Combine a 2D cross-section SDF with flat end caps at z=0 and z=length.

    phi_2d: (nx, ny) signed distance field, positive-inside convention
    z: 1D coordinate array (meters) along the grain axis
    Returns phi_3d: (nx, ny, nz)

    Uses the standard SDF-intersection formula (min of positive-inside fields)
    to combine the extruded cross-section with the axial slab [0, length].
    """
    pos_inside_z = np.minimum(z, length - z)  # positive inside [0, length]
    return np.minimum(phi_2d[:, :, None], pos_inside_z[None, None, :])


def build_grain_sdf(shape, params, x, y, z):
    """Build the full 3D initial signed-distance field for a grain.

    x, y: 2D coordinate arrays (meshgrid indexing="ij") for the cross-section
    z: 1D coordinate array along the grain axis
    """
    mask_2d = build_2d_cross_section_mask(shape, params, x, y)
    phi_2d = sdf_from_mask_2d(mask_2d, x[1, 0] - x[0, 0], y[0, 1] - y[0, 0])
    return extrude_and_cap(phi_2d, params.length, z)
