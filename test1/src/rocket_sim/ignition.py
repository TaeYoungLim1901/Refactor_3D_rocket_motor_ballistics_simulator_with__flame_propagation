"""Dynamic ignition and flame-spread propagation.

At t=0 only the ring/perimeter of the core surface at a single z height
("Ignition Start Height (%)" in the GUI) is ignited. Ignition then spreads
across the *entire* unburned surface -- including the top/bottom end faces,
which are not statically inhibited or statically exposed anymore -- over
time at a flame-spread velocity V_FLAME_SPREAD. See docs/assumptions.md for
the closed-form derivation below and its known approximation for star grains.
"""

import math

import numpy as np

from rocket_sim import grain_shapes
from rocket_sim.constants import V_FLAME_SPREAD


def seed_height_to_z(ignition_height_pct, length):
    """Map the GUI's 0-100 percent input to an absolute z coordinate (m)."""
    return (ignition_height_pct / 100.0) * length


def _core_wall_distance(grid, shape, params):
    """Nonnegative distance from each cell to the initial core wall.

    This is the ONLY shape-specific quantity the flame-arrival field needs.
    - r(theta) shapes (bates/star/finocyl/moon/xcore): radial distance
      r - r0_core(theta), exact for a circular core and a conservative
      upper bound near star valleys (as before -- unchanged).
    - mask-only shapes (cgrain/dgrain/rodtube/dxf): the 2D cross-section
      signed distance field (true nearest-boundary distance, works for any
      port including multi-surface ones like rod-and-tube). Step 3.3 moved
      this off the boolean-mask EDT, whose zero set was quantized to the
      grid, and onto the same exact-seed field the level set is built from.
    - conical: perpendicular distance to the cone wall, which varies with z.

    Returns (nx, ny) for the constant-cross-section shapes or (nx, ny, nz)
    for conical.
    """
    x2d, y2d = grid.meshgrid_2d()
    if shape in grain_shapes.MASK_ONLY_SHAPES:
        phi2d = grain_shapes.core_sdf_2d(shape, params, x2d, y2d, grid.dx, grid.dy)
        return np.maximum(phi2d, 0.0)
    if shape == "conical":
        m = (params.aft_core_radius - params.forward_core_radius) / params.length
        r2d = np.sqrt(x2d**2 + y2d**2)
        rc_z = params.forward_core_radius + m * grid.z
        return np.maximum((r2d[:, :, None] - rc_z[None, None, :]) / math.sqrt(1.0 + m * m), 0.0)
    r2d = np.sqrt(x2d**2 + y2d**2)
    theta2d = np.arctan2(y2d, x2d)
    r0_core = grain_shapes.core_boundary_radius(shape, params, theta2d)
    return np.maximum(r2d - r0_core, 0.0)


def _ignition_time_from_dist_core(grid, dist_core, z_seed, length, v_flame):
    """The two-route flame-arrival field given a core-wall distance field
    (see compute_ignition_time_field for the full derivation). dist_core is
    (nx, ny) [constant cross-section] or (nx, ny, nz) [conical]."""
    z = grid.z
    # Snap the seed to a grid node ON THE GRAIN. The grid's z extent can
    # overshoot z = length by up to one voxel (geometry.isotropic_grid_dims),
    # and snapping to that overshoot node put the seed past the aft face:
    # t_hinge = (length - z_seed)/v_flame went NEGATIVE (-3 ms at a 100%
    # seed), i.e. the aft end face "ignited" before the seed did. Restricting
    # the candidates to z <= length is bit-identical for every seed that
    # already snapped inside (z[0] = 0, so the set is never empty).
    on_grain = z[z <= length]
    z_seed = on_grain[np.argmin(np.abs(on_grain - z_seed))]
    if dist_core.ndim == 2:
        dist_core = np.broadcast_to(dist_core[:, :, None], (grid.nx, grid.ny, grid.nz))

    dist_end_1d = np.minimum(z, length - z)          # (nz,) axial dist to nearer face
    near_bottom_1d = z <= (length - z)               # (nz,)
    t_core_route = np.abs(z - z_seed) / v_flame       # (nz,)
    t_hinge = np.where(near_bottom_1d, z_seed, length - z_seed) / v_flame  # (nz,)
    t_end_route = t_hinge[None, None, :] + dist_core / v_flame

    use_core_wall = dist_core <= dist_end_1d[None, None, :]
    t_core_route_3d = np.broadcast_to(t_core_route[None, None, :], dist_core.shape)
    return np.where(use_core_wall, t_core_route_3d, t_end_route)


def compute_ignition_time_field(grid, shape, params, z_seed, v_flame=V_FLAME_SPREAD):
    """(nx, ny, nz) float64 array: the simulation time (s) at which each
    cell's material becomes eligible to regress. Computed once, from the
    t=0 geometry, at simulation setup -- not recomputed per step.

    Derivation: the ignition seed is the FULL ring/perimeter at z_seed
    simultaneously (not a single point), so every point on that ring is
    already at path-length 0 from the seed set regardless of angle. That
    collapses the flame-arrival Eikonal equation |grad t_ignite| = 1/v_flame
    to a closed-form, per-cell, embarrassingly-parallel formula instead of
    requiring a fast-marching/BFS solve -- but it is a genuine *piecewise*
    formula, not a plain min() of two candidate routes (an earlier, wrong
    version of this function took a naive min() across both routes
    everywhere and let the end-face route silently leak an erroneously
    early ignition time into interior z-slices; see the note below).

    Every solid cell is eventually exposed by ordinary regression from
    exactly one of two directions: radially, from the core wall at that
    same z (once the core has grown out to reach it), or axially, from
    whichever end face is nearer (once that face's own burn-back has eaten
    inward to reach it). Which direction gets there first is decided by
    comparing distances at t=0 -- dist_core = r - r0_core(theta) (radial
    distance from the core wall) vs dist_end = min(z, length-z) (axial
    distance to the nearer end face) -- and *that* route's flame-arrival
    time is what applies to the cell (not a min() blending both, which
    would let a route that doesn't actually reach this cell first
    contribute a spuriously small time):

      * dist_core <= dist_end (core-wall route wins): the cell inherits the
        ignition time of its z-station, t = |z - z_seed| / v_flame -- once
        the core wall at that z is on fire, any material later exposed
        there by radial burnback is already alight the moment it's exposed.
      * dist_end < dist_core (end-face route wins): the flame reaches the
        near end face's hinge (where it meets the core wall) at
        t_hinge = z_seed/v_flame (bottom, z=0) or (length-z_seed)/v_flame
        (top, z=length), then spreads radially outward across that flat
        face: t = t_hinge + dist_core/v_flame.

    This is exact for BATES (the core boundary is a circle, so "radially
    outward at the same angle" is the true nearest-point-on-boundary path
    across the end face). For STAR it is a conservative upper bound near
    the valleys between star points (the true nearest ignited-boundary
    point there is not, in general, at the same angle) -- see
    docs/assumptions.md.

    The only shape-specific input is the core-wall distance field
    (_core_wall_distance): r(theta) shapes use the radial approximation
    above (unchanged), mask-only ports use the exact 2D cross-section SDF,
    and conical uses the z-varying cone-wall distance. Conical's axial
    route uses |z - z_seed| (the flat-cross-section geodesic); the true
    cone slant is longer by sqrt(1 + m^2) (~0.5% at typical tapers), a
    modeling approximation consistent with the coarse v_flame constant.
    """
    if v_flame <= 0.0:
        raise ValueError("v_flame must be > 0")
    dist_core = _core_wall_distance(grid, shape, params)
    return _ignition_time_from_dist_core(grid, dist_core, z_seed, params.length, v_flame)


def compute_full_core_ignition_time_field(grid):
    """All-zero ignition-time field: every cell is eligible to regress from
    t=0. This is the "All Surfaces (Full Core)" GUI option -- the entire
    core surface (and both end faces) ignites simultaneously, matching the
    original project's instant-full-core-ignition behavior, offered
    alongside the default "Partial Ignition" flame-spread model above.
    Unlike compute_ignition_time_field, this needs no shape/params/z_seed/
    v_flame at all: there is no spreading to model."""
    return np.zeros((grid.nx, grid.ny, grid.nz))


def compute_active_mask(t_ignite, t_sim):
    """Boolean mask, True where the flame has reached a cell by t_sim (it
    is eligible to regress). Combine with the OD-only geometry.compute_
    inhibited_mask at the call site -- the two are orthogonal concerns."""
    return t_ignite <= t_sim
