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
    outer_radius: float
    inner_radius: float   # radius of the star's root circle (valley between points)
    point_depth: float    # radial distance from root circle to the tip of each point
    star_points: int
    length: float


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
        folded = ((params.star_points * theta + np.pi) % (2 * np.pi)) - np.pi
        triangle = 1.0 - np.abs(folded) / np.pi  # 1 at point tips, 0 at valleys
        return params.inner_radius + params.point_depth * triangle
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
