"""Dynamic ignition and flame-spread propagation.

At t=0 only the ring/perimeter of the core surface at a single z height
("Ignition Start Height (%)" in the GUI) is ignited. Ignition then spreads
across the *entire* unburned surface -- including the top/bottom end faces,
which are not statically inhibited or statically exposed anymore -- over
time at a flame-spread velocity V_FLAME_SPREAD. See docs/assumptions.md for
the closed-form derivation below and its known approximation for star grains.
"""

import numpy as np

from rocket_sim import grain_shapes
from rocket_sim.constants import V_FLAME_SPREAD


def seed_height_to_z(ignition_height_pct, length):
    """Map the GUI's 0-100 percent input to an absolute z coordinate (m)."""
    return (ignition_height_pct / 100.0) * length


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
    """
    if v_flame <= 0.0:
        raise ValueError("v_flame must be > 0")

    z = grid.z
    z_seed = z[np.argmin(np.abs(z - z_seed))]  # snap to the nearest grid
    # z-node: without this, no cell would ever land at *exactly* t_ignite==0
    # (the seed ring would sit at a tiny epsilon>0 on an unsnapped grid), so
    # nothing would be active at t_sim==0.0 -- see docs/assumptions.md.
    length = params.length

    x2d, y2d = grid.meshgrid_2d()
    r2d = np.sqrt(x2d**2 + y2d**2)
    theta2d = np.arctan2(y2d, x2d)
    r0_core = grain_shapes.core_boundary_radius(shape, params, theta2d)
    dist_core = np.maximum(r2d - r0_core, 0.0)  # (nx, ny): radial distance from the core wall

    dist_end_1d = np.minimum(z, length - z)  # (nz,): axial distance to the nearer end face
    near_bottom_1d = z <= (length - z)  # (nz,): True where z=0 is the nearer end

    t_core_route = np.abs(z - z_seed) / v_flame  # (nz,)
    t_via_bottom = z_seed / v_flame + dist_core / v_flame  # (nx, ny)
    t_via_top = (length - z_seed) / v_flame + dist_core / v_flame  # (nx, ny)
    t_end_route = np.where(
        near_bottom_1d[None, None, :], t_via_bottom[:, :, None], t_via_top[:, :, None],
    )  # (nx, ny, nz)

    use_core_wall = dist_core[:, :, None] <= dist_end_1d[None, None, :]  # (nx, ny, nz)
    t_core_route_3d = np.broadcast_to(t_core_route[None, None, :], use_core_wall.shape)
    return np.where(use_core_wall, t_core_route_3d, t_end_route)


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
