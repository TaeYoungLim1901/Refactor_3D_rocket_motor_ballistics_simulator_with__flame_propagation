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
import skfmm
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


@dataclass
class FinocylGrainParams:
    """Circular core + N radial rectangular fin slots (openMotor Finocyl)."""
    outer_radius: float
    core_radius: float
    fin_count: int
    fin_width: float      # full slot width, m
    fin_length: float     # radial slot length beyond the core surface, m
    length: float


@dataclass
class MoonGrainParams:
    """Off-center circular core (openMotor Moon Burner). This version
    requires the motor axis to lie inside the core (offset < core radius):
    the shared r(theta) ignition/mask pipeline assumes a port that is
    star-shaped about the origin."""
    outer_radius: float
    core_radius: float
    core_offset: float    # core center distance from the motor axis, m
    length: float


@dataclass
class XCoreGrainParams:
    """Two perpendicular through-slots forming a + (openMotor X Core)."""
    outer_radius: float
    slot_width: float     # full slot width, m
    slot_length: float    # full tip-to-tip slot length, m
    length: float


def validate_bates_params(p):
    """BATES had no validator, so a core wider than the grain was accepted: the
    2D mask came out all-void, m_prop and Ab were 0, and the run produced
    numbers instead of an error."""
    if p.core_radius <= 0.0:
        raise ValueError("bates: core radius must be > 0")
    if p.core_radius >= p.outer_radius:
        raise ValueError("bates: core must stay inside the outer radius (web > 0)")


def validate_finocyl_params(p):
    if p.core_radius <= 0.0:
        raise ValueError("finocyl: core radius must be > 0")
    if p.fin_count < 1:
        raise ValueError("finocyl: fin count must be >= 1")
    if p.fin_width <= 0.0 or p.fin_length <= 0.0:
        raise ValueError("finocyl: fin width and length must be > 0")
    if p.fin_width / 2.0 >= p.core_radius:
        raise ValueError("finocyl: fin half-width must be smaller than the core radius")
    # farthest port point is the slot CORNER, hypot(tip, half-width), not the
    # end-face radius
    if math.hypot(p.core_radius + p.fin_length, p.fin_width / 2.0) >= p.outer_radius:
        raise ValueError("finocyl: fin slot corners must stay inside the outer radius (web > 0)")


def validate_moon_params(p):
    if p.core_radius <= 0.0:
        raise ValueError("moon: core radius must be > 0")
    if p.core_offset < 0.0:
        raise ValueError("moon: core offset must be >= 0")
    if p.core_offset >= p.core_radius:
        raise ValueError("moon: core offset must be smaller than the core radius "
                         "(the motor axis must lie inside the core in this version)")
    if p.core_offset + p.core_radius >= p.outer_radius:
        raise ValueError("moon: core must stay inside the outer radius (web > 0)")


def validate_xcore_params(p):
    if p.slot_width <= 0.0:
        raise ValueError("xcore: slot width must be > 0")
    if p.slot_length <= p.slot_width:
        raise ValueError("xcore: slot length must exceed slot width")
    if math.hypot(p.slot_length / 2.0, p.slot_width / 2.0) >= p.outer_radius:
        raise ValueError("xcore: slot corners must stay inside the outer radius (web > 0)")


def _slot_arm_radius(u, tip, half_w):
    """Boundary radius of a radial rectangular slot arm {0 <= x <= tip,
    |y| <= half_w}, sampled at angle u >= 0 from the arm axis: the ray exits
    through the end face (r = tip/cos u) while tan u <= half_w/tip, else
    through the side wall (r = half_w/sin u). Vectorized; returns 0 where
    the ray misses the arm entirely (u >= pi/2)."""
    u = np.asarray(u, dtype=float)
    c, s = np.cos(u), np.sin(u)
    end_face = s * tip <= c * half_w
    r = np.zeros_like(u)
    np.divide(tip, c, out=r, where=end_face & (c > 0.0))
    side = ~end_face & (s > 0.0)
    np.divide(half_w, s, out=r, where=side)
    return np.where(u < np.pi / 2.0, r, 0.0)


def _finocyl_boundary_radius(p, theta):
    beta = np.pi / p.fin_count
    u = beta - np.abs(np.mod(theta, 2.0 * beta) - beta)   # angle to nearest fin axis
    arm = _slot_arm_radius(u, p.core_radius + p.fin_length, p.fin_width / 2.0)
    return np.maximum(p.core_radius, arm)


def _moon_boundary_radius(p, theta):
    d, rc = p.core_offset, p.core_radius
    # far intersection of the ray with the offset circle (origin inside it)
    return d * np.cos(theta) + np.sqrt(rc * rc - (d * np.sin(theta)) ** 2)


def _xcore_boundary_radius(p, theta):
    half_len, half_w = p.slot_length / 2.0, p.slot_width / 2.0
    # fold to the first quadrant: u_x = angle to the x arm, u_y to the y arm
    c, s = np.abs(np.cos(theta)), np.abs(np.sin(theta))
    u_x = np.arctan2(s, c)
    u_y = np.arctan2(c, s)
    return np.maximum(_slot_arm_radius(u_x, half_len, half_w),
                      _slot_arm_radius(u_y, half_len, half_w))


@dataclass
class CGrainParams:
    """Circular grain with a straight slot to the case wall (openMotor C
    Grain): port = {x >= slot_offset, |y| <= slot_width/2} within the OD."""
    outer_radius: float
    slot_width: float     # full slot width, m
    slot_offset: float    # slot start distance from the axis, m (may be < 0)
    length: float


@dataclass
class DGrainParams:
    """Solid D cross-section (openMotor D Grain): the port is the circular
    segment beyond a flat chord at slot_offset from the axis."""
    outer_radius: float
    slot_offset: float    # chord (flat face) distance from the axis, m
    length: float


@dataclass
class RodTubeGrainParams:
    """Rod and tube (openMotor): annular port between a center rod and the
    tube bore; both rod OD and tube ID burn."""
    outer_radius: float
    rod_radius: float     # rod outer radius, m
    core_radius: float    # tube inner (bore) radius, m
    length: float


# Ports that are NOT star-shaped about the motor axis: no r(theta) exists,
# so build_2d_cross_section_mask builds them as a direct boolean mask and
# core_boundary_radius raises. Partial (flame-spread) ignition still works
# for them via the cross-section SDF (see ignition._core_wall_distance).
MASK_ONLY_SHAPES = frozenset({"cgrain", "dgrain", "rodtube", "dxf"})


@dataclass
class ConicalGrainParams:
    """Linearly tapered circular core (openMotor Conical): core radius goes
    from forward_core_radius at z=0 (head end) to aft_core_radius at
    z=length (nozzle end)."""
    outer_radius: float
    forward_core_radius: float
    aft_core_radius: float
    length: float


def validate_conical_params(p):
    if p.forward_core_radius <= 0.0 or p.aft_core_radius <= 0.0:
        raise ValueError("conical: both core radii must be > 0")
    if max(p.forward_core_radius, p.aft_core_radius) >= p.outer_radius:
        raise ValueError("conical: core radii must be smaller than the outer radius (web > 0)")


@dataclass
class EndBurnerGrainParams:
    """A plain cylinder that burns on one face only (openMotor End Burner).

    It has no port, so it has no cross-section to extrude and no r(theta):
    it is the one shape the 3D level-set stack cannot build (see
    ZERO_D_ONLY_SHAPES in motor.py). The 0D engine handles it analytically --
    A_b is the constant face area and the web is what is left of the length.

    openMotor gives it no inhibitedEnds property at all: the aft face burns,
    the forward face is against the bulkhead. Do not add one.
    """
    outer_radius: float
    length: float


def validate_endburner_params(p):
    if p.outer_radius <= 0.0:
        raise ValueError("endburner: outer radius must be > 0")
    if p.length <= 0.0:
        raise ValueError("endburner: length must be > 0")


@dataclass
class DxfGrainParams:
    """Arbitrary user-supplied core outline (from a DXF): the polygon
    interior is carved out as the port. polygon is (N, 2) in meters,
    already centered on the motor axis (see load_dxf_core_polygon)."""
    outer_radius: float
    length: float
    polygon: np.ndarray


def _polygon_area(poly):
    """Signed shoelace area of an (N, 2) polygon."""
    x, y = poly[:, 0], poly[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def load_dxf_core_polygon(path, unit_scale=1e-3, circle_segments=180):
    """Read the largest closed loop from a DXF as an (N, 2) core-boundary
    polygon in meters, recentered so its bounding-box center is the motor
    axis. unit_scale converts DXF drawing units to meters (default: the DXF
    is in millimetres). LWPOLYLINE / POLYLINE / CIRCLE entities are read;
    the largest by area wins (that is the outer core outline)."""
    import ezdxf

    msp = ezdxf.readfile(path).modelspace()
    best = None  # (area, polygon)
    for e in msp:
        kind = e.dxftype()
        pts = None
        if kind == "LWPOLYLINE":
            pts = [(p[0], p[1]) for p in e.get_points()]
        elif kind == "POLYLINE":
            pts = [(v.dxf.location.x, v.dxf.location.y) for v in e.vertices]
        elif kind == "CIRCLE":
            c, r = e.dxf.center, e.dxf.radius
            ang = np.linspace(0.0, 2.0 * np.pi, circle_segments, endpoint=False)
            pts = list(zip(c.x + r * np.cos(ang), c.y + r * np.sin(ang)))
        if pts and len(pts) >= 3:
            arr = np.asarray(pts, dtype=float)
            area = abs(_polygon_area(arr))
            if best is None or area > best[0]:
                best = (area, arr)
    if best is None:
        raise ValueError(
            "no closed polyline or circle found in the DXF "
            "(supported entities: LWPOLYLINE, POLYLINE, CIRCLE)")
    poly = best[1] * unit_scale
    center = 0.5 * (poly.min(axis=0) + poly.max(axis=0))
    return poly - center


def validate_dxf_params(p):
    if p.polygon is None or len(p.polygon) < 3:
        raise ValueError("dxf: no core polygon loaded (need >= 3 vertices)")
    r_max = float(np.hypot(p.polygon[:, 0], p.polygon[:, 1]).max())
    if r_max >= p.outer_radius:
        raise ValueError(
            f"dxf: core outline (max radius {r_max * 1e3:.1f} mm) must fit "
            f"inside the grain outer radius ({p.outer_radius * 1e3:.1f} mm)")


def core_boundary_polylines(shape, params, voxel_size):
    """Extract the phi=0 core boundary of the INITIAL cross-section as a list
    of (M, 2) polylines in meters -- the actual voxelized core the simulator
    starts from, for CSV export. Works for every shape via the shared 2D SDF
    (no r(theta) assumption)."""
    from skimage import measure

    from rocket_sim import geometry

    if shape == "conical":
        # No single cross-section: export the forward and aft core circles
        # (the two outlines that define the truncated cone).
        theta = np.linspace(0.0, 2.0 * np.pi, 181)
        return [np.column_stack([rc * np.cos(theta), rc * np.sin(theta)])
                for rc in (params.forward_core_radius, params.aft_core_radius)]

    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, voxel_size)
    x2d, y2d = grid.meshgrid_2d()
    mask = build_2d_cross_section_mask(shape, params, x2d, y2d)
    phi2d = sdf_from_mask_2d(mask, grid.dx, grid.dy)
    out = []
    for c in measure.find_contours(phi2d, 0.0):
        # find_contours returns (row, col) float indices into phi2d; row
        # indexes x (grid.x), col indexes y (grid.y). Map back to meters.
        xm = grid.x[0] + c[:, 0] * grid.dx
        ym = grid.y[0] + c[:, 1] * grid.dy
        out.append(np.column_stack([xm, ym]))
    return out


def validate_cgrain_params(p):
    if p.slot_width <= 0.0:
        raise ValueError("cgrain: slot width must be > 0")
    if p.slot_width / 2.0 >= p.outer_radius:
        raise ValueError("cgrain: slot half-width must be smaller than the outer radius")
    if abs(p.slot_offset) >= p.outer_radius:
        raise ValueError("cgrain: slot offset must lie inside the outer radius")


def validate_dgrain_params(p):
    if not 0.0 < p.slot_offset < p.outer_radius:
        raise ValueError("dgrain: flat-face offset must lie between the axis "
                         "and the outer radius")


def validate_rodtube_params(p):
    if not 0.0 < p.rod_radius < p.core_radius < p.outer_radius:
        raise ValueError("rodtube: need 0 < rod radius < bore radius < outer radius")


def _port_mask_2d(shape, params, x, y):
    """True where the initial port (gas) is, for the mask-only shapes."""
    r = np.sqrt(x**2 + y**2)
    if shape == "cgrain":
        validate_cgrain_params(params)
        return ((x >= params.slot_offset)
                & (np.abs(y) <= params.slot_width / 2.0)
                & (r <= params.outer_radius))
    elif shape == "dgrain":
        validate_dgrain_params(params)
        return (x >= params.slot_offset) & (r <= params.outer_radius)
    elif shape == "rodtube":
        validate_rodtube_params(params)
        return (r > params.rod_radius) & (r < params.core_radius)
    elif shape == "dxf":
        validate_dxf_params(params)
        from matplotlib.path import Path
        inside = Path(params.polygon).contains_points(
            np.column_stack([x.ravel(), y.ravel()])).reshape(x.shape)
        return inside & (r <= params.outer_radius)
    raise ValueError(f"not a mask-only shape: {shape!r}")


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

    if shape in MASK_ONLY_SHAPES:
        raise ValueError(
            f"{shape!r} port is not star-shaped about the motor axis -- no "
            "r(theta) exists, so flame-spread (partial) ignition is "
            "unsupported; use full-core ignition")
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
    elif shape == "finocyl":
        validate_finocyl_params(params)
        return _finocyl_boundary_radius(params, theta)
    elif shape == "moon":
        validate_moon_params(params)
        return _moon_boundary_radius(params, theta)
    elif shape == "xcore":
        validate_xcore_params(params)
        return _xcore_boundary_radius(params, theta)
    else:
        raise ValueError(f"unknown grain shape: {shape!r}")


def build_2d_cross_section_mask(shape, params, x, y):
    """Boolean mask over the (x, y) grid, True where solid propellant.

    shape: "bates" or "star"
    params: BatesGrainParams or StarGrainParams
    x, y: 2D coordinate arrays (meters, meshgrid indexing="ij"), grain axis at x=y=0
    """
    if shape in MASK_ONLY_SHAPES:
        # Port built directly as a boolean mask (no r(theta) exists); the
        # EDT below reconstructs the SDF from any mask, so the rest of the
        # pipeline is shape-agnostic.
        return ~_port_mask_2d(shape, params, x, y)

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

    The zero set of this field is quantized to the voxel grid, because a mask
    cannot say where inside a cell the boundary lies. Do NOT use it to seed the
    level set -- `core_sdf_2d` exists for that. It survives only for
    `core_boundary_polylines`, which is a display path.
    """
    dist_inside = distance_transform_edt(mask, sampling=(dx, dy))
    dist_outside = distance_transform_edt(~mask, sampling=(dx, dy))
    return np.where(mask, dist_inside, -dist_outside)


def _signed_polygon_distance(polygon, x, y):
    """Exact distance to a closed polygon's boundary, positive outside it.

    Segments are walked one at a time and reduced with `np.minimum`: a 750x750
    regression map against a few hundred DXF segments would need gigabytes if
    broadcast in one shot.
    """
    from matplotlib.path import Path

    points = np.column_stack([x.ravel(), y.ravel()])
    closest = np.full(points.shape[0], np.inf)
    starts = polygon
    ends = np.roll(polygon, -1, axis=0)
    for start, end in zip(starts, ends):
        edge = end - start
        length_squared = float(edge @ edge)
        if length_squared == 0.0:
            offset = points - start
        else:
            travel = np.clip(((points - start) @ edge) / length_squared, 0.0, 1.0)
            offset = points - (start + travel[:, None] * edge)
        np.minimum(closest, np.hypot(offset[:, 0], offset[:, 1]), out=closest)

    inside = Path(polygon).contains_points(points)
    return np.where(inside, -closest, closest).reshape(x.shape)


def port_field_2d(shape, params, x, y):
    """Positive in the propellant, zero exactly on the PORT WALL, negative in
    the port. The port is NOT clipped to the outer diameter here.

    This is the surface that burns. For `cgrain` and `dgrain` the port runs out
    to the case, and clipping it at the OD would put a slice of the case wall
    into the zero set -- a "burning surface" that is actually the inhibited
    liner. `GrainRegressionMap` therefore seeds from this field and restricts
    to the OD afterwards. On the reference C grain that is the difference
    between a perimeter of +7.1% and one of -0.1%.

    Ports made of an intersection of convex conditions combine with `max`,
    which reproduces the intersection's boundary exactly. It is not a distance
    function; skfmm makes it one.
    """
    radius = np.hypot(x, y)
    if shape == "cgrain":
        validate_cgrain_params(params)
        return np.maximum(params.slot_offset - x,
                          np.abs(y) - params.slot_width / 2.0)
    if shape == "dgrain":
        validate_dgrain_params(params)
        return params.slot_offset - x
    if shape == "rodtube":
        validate_rodtube_params(params)
        return np.maximum(params.rod_radius - radius, radius - params.core_radius)
    if shape == "dxf":
        validate_dxf_params(params)
        return _signed_polygon_distance(params.polygon, x, y)
    # Everything else is star-shaped about the axis, so its port boundary is the
    # graph of r_core(theta) and `r - r_core` vanishes on it exactly.
    return radius - core_boundary_radius(shape, params, np.arctan2(y, x))


def core_zero_field_2d(shape, params, x, y):
    """`port_field_2d` clipped to the grain: positive outside the outer
    diameter, because everything out there is case, not gas.

    This is what the 3D level set is built from, so its sign must reproduce
    `build_2d_cross_section_mask` everywhere. The clip is a no-op for every
    shape whose port already lies inside the OD (all of them except `cgrain`
    and `dgrain`, whose slots reach the case wall).
    """
    return np.maximum(port_field_2d(shape, params, x, y),
                      np.hypot(x, y) - params.outer_radius)


def core_sdf_2d(shape, params, x, y, dx, dy):
    """The 2D cross-section signed distance field, positive in the solid.

    Fast marching from the exact zero set of `core_zero_field_2d`. This is the
    2D form of the Step 1.5 fix: seeding from a boolean mask snaps the interface
    to cell boundaries, and marching cubes then measures a staircase -- A_b(0)
    ran +3% to +5% high and did not converge under grid refinement (reference
    star at 1.4/1.0/0.7/0.5 mm: +3.29/+4.26/+4.51/+4.35%). Seeding from the true
    boundary converges: -2.55/-1.68/-1.01/-0.65%.

    Redistancing is what makes the field a DISTANCE, and the level set needs
    that, not just a correct zero set: the front is advanced by `phi -= r*dt`,
    which moves the surface by exactly r*dt only where |grad phi| = 1.
    `r - r_core(theta)` has |grad phi| > 1 near a star's sharp tips, so the raw
    field would under-advance the front there. (Its A_b(0) is in fact a hair
    better -- -0.56% vs -0.65% at 0.5 mm -- which measures the surface, not the
    speed it moves at. Do not be tempted.)
    """
    return skfmm.distance(core_zero_field_2d(shape, params, x, y), dx=[dx, dy])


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


def _conical_sdf(params, x, y, z):
    """3D SDF for a linearly tapered (conical) circular core -- the only
    shape whose cross-section varies along z, so it cannot use the 2D
    extrude path. The core radius is r_c(z) = r_fwd + m z (m = slope), and
    the cone wall's signed perpendicular distance in the (r, z) half-plane
    is (r - r_c(z)) / sqrt(1 + m^2) (positive = solid, matching phi > 0).
    Intersected with the axial slab [0, length] via the same min-of-
    positive-inside-fields rule extrude_and_cap uses."""
    validate_conical_params(params)
    m = (params.aft_core_radius - params.forward_core_radius) / params.length
    r2d = np.sqrt(x**2 + y**2)
    rc_z = params.forward_core_radius + m * z            # (nz,)
    phi_wall = (r2d[:, :, None] - rc_z[None, None, :]) / math.sqrt(1.0 + m * m)
    pos_inside_z = np.minimum(z, params.length - z)
    return np.minimum(phi_wall, pos_inside_z[None, None, :])


def build_grain_sdf(shape, params, x, y, z):
    """Build the full 3D initial signed-distance field for a grain.

    x, y: 2D coordinate arrays (meshgrid indexing="ij") for the cross-section
    z: 1D coordinate array along the grain axis
    """
    if shape == "endburner":
        raise ValueError(
            "endburner has no port and no cross-section; it is a 0D-only shape "
            "(motor.ZERO_D_ONLY_SHAPES)")
    if shape == "conical":
        return _conical_sdf(params, x, y, z)
    phi_2d = core_sdf_2d(shape, params, x, y, x[1, 0] - x[0, 0], y[0, 1] - y[0, 0])
    return extrude_and_cap(phi_2d, params.length, z)
