"""Simulation grid, OD masking, and geometric quantities (Vc, Ab, and their
per-z-slice profiles used by the quasi-1D ballistics model)."""

import math
from dataclasses import dataclass, field

import numpy as np
from skimage.measure import marching_cubes


@dataclass
class SimulationGrid:
    nx: int
    ny: int
    nz: int
    dx: float
    dy: float
    dz: float
    x: np.ndarray = field(init=False, repr=False)
    y: np.ndarray = field(init=False, repr=False)
    z: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        self.x = (np.arange(self.nx) - (self.nx - 1) / 2.0) * self.dx
        self.y = (np.arange(self.ny) - (self.ny - 1) / 2.0) * self.dy
        self.z = np.arange(self.nz) * self.dz

    def meshgrid_2d(self):
        return np.meshgrid(self.x, self.y, indexing="ij")

    @property
    def voxel_volume(self):
        return self.dx * self.dy * self.dz


def make_grid(outer_radius, length, nx, ny, nz, radial_margin=1.15):
    """Build a SimulationGrid sized to bound a grain of the given outer_radius/length.

    Explicit per-axis cell counts. For a motor with a high L/D ratio and a
    single shared N (nx == ny == nz) this yields *anisotropic* voxels
    (dz = length/(nz-1) far larger than dx = 2*R*margin/(nx-1)), which
    degrades the level-set |grad phi| Godunov stencil -- see
    make_grid_isotropic for the cubic-voxel constructor the GUI now uses
    instead, and docs/assumptions.md.
    """
    extent = 2.0 * outer_radius * radial_margin
    dx = extent / (nx - 1)
    dy = extent / (ny - 1)
    dz = length / (nz - 1)
    return SimulationGrid(nx, ny, nz, dx, dy, dz)


# Guardrails so an aggressively small target voxel size on a large motor
# raises a clear, actionable error instead of silently trying to allocate a
# multi-GB grid (and OOM-ing mid-run). Chosen generously: 400/axis and 20M
# total still comfortably admit a 1 mm voxelization of a representative
# small-to-mid KNSB motor. See docs/assumptions.md.
MAX_VOXELS_PER_AXIS = 400
MAX_TOTAL_VOXELS = 20_000_000


def isotropic_grid_dims(outer_radius, length, voxel_size, radial_margin=1.15):
    """(nx, ny, nz) cell counts for a cubic-voxel grid of edge voxel_size that
    encloses the grain's bounding box, WITHOUT allocating anything -- used by
    the GUI to show a live "resulting grid" readout as the user types a target
    voxel size, and by make_grid_isotropic itself.

    Each axis count is ceil(extent / voxel_size) + 1: the extra node lands on
    or just past the far edge of the box (the grid spans (n-1)*voxel_size >=
    extent), so the round grain clears the Cartesian box radially and both
    axial end faces (z = 0 and z = length) fall on or inside the grid so
    their burning-surface crossings are captured. Uses ceil (not round) on
    z for exactly that end-face reason; the thin gas sliver this can leave
    just aft of the grain is a legitimate aft-chamber volume and cancels out
    of every difference-based invariant (consumed mass, unburned fraction,
    burnout) -- see docs/assumptions.md.
    """
    if voxel_size <= 0.0:
        raise ValueError("voxel_size must be > 0")
    extent_xy = 2.0 * outer_radius * radial_margin
    nx = int(math.ceil(extent_xy / voxel_size)) + 1
    ny = nx
    nz = int(math.ceil(length / voxel_size)) + 1
    return nx, ny, nz


def make_grid_isotropic(outer_radius, length, voxel_size, radial_margin=1.15):
    """Build a SimulationGrid with perfectly cubic voxels: dx == dy == dz ==
    voxel_size exactly. The number of cells on each axis is derived from the
    absolute bounding-box dimensions (isotropic_grid_dims), NOT from a single
    shared grid count.

    This is the fix for the anisotropic-voxel error make_grid exhibits on a
    high-L/D motor: there, one 'Grid resolution (N)' applied to all three
    axes made dz (= length/(N-1)) several times larger than dx/dy (= radial
    extent/(N-1)), and the level-set upwind |grad phi| stencil assumes
    comparable spacing on every axis -- elongated cells bias the computed
    gradient magnitude and therefore the front speed. Fixing the *voxel
    edge* instead and letting the per-axis count float guarantees a genuinely
    isotropic stencil regardless of L/D. See docs/assumptions.md.
    """
    nx, ny, nz = isotropic_grid_dims(outer_radius, length, voxel_size, radial_margin)
    if max(nx, ny, nz) > MAX_VOXELS_PER_AXIS or (nx * ny * nz) > MAX_TOTAL_VOXELS:
        raise ValueError(
            f"target voxel size {voxel_size * 1e3:.3g} mm yields a "
            f"{nx}x{ny}x{nz} = {nx * ny * nz:,} cell grid, exceeding the "
            f"{MAX_VOXELS_PER_AXIS}/axis or {MAX_TOTAL_VOXELS:,} total cap; "
            "increase the target voxel size."
        )
    return SimulationGrid(nx, ny, nz, voxel_size, voxel_size, voxel_size)


def compute_inhibited_mask(grid, shape, params):
    """Boolean mask, True where a cell is *permanently* inhibited (frozen,
    never burns): the case-bonded outer-diameter shell, and nothing else.

    The core void and both end faces (z=0, z=length) are never statically
    inhibited or statically exposed here -- whether they are *currently*
    burning is governed dynamically, per macro step, by
    ignition.compute_active_mask (based on flame-spread arrival time), which
    is an orthogonal, time-varying concern from this permanent OD freeze.
    shape/params are unused now that OD radius alone determines this mask,
    kept in the signature so call sites don't need shape-specific branching.
    """
    x2d, y2d = grid.meshgrid_2d()
    r2d = np.sqrt(x2d**2 + y2d**2)
    shell = 2.0 * max(grid.dx, grid.dy, grid.dz)

    od_inhibited_2d = r2d >= (params.outer_radius - shell)
    return np.broadcast_to(od_inhibited_2d[:, :, None], (grid.nx, grid.ny, grid.nz)).copy()


def compute_free_volume(phi, voxel_volume):
    """Volume (m^3) of the burned-away/gas region (phi < 0)."""
    return float(np.count_nonzero(phi < 0.0)) * voxel_volume


def compute_port_area_profile(phi, dx, dy):
    """(nz,) ndarray: local port (burned-away/gas) cross-sectional area at
    each z-slice, A(z_k) = count(phi[:, :, k] < 0) * dx*dy.

    sum(profile) * dz == compute_free_volume(phi, dx*dy*dz) by construction
    -- this is the invariant that keeps the quasi-1D per-slice bookkeeping
    (quasi1d.py) mass-consistent with the whole-domain Vc used elsewhere.
    """
    return np.count_nonzero(phi < 0.0, axis=(0, 1)).astype(float) * dx * dy


def _triangle_areas(verts, faces):
    tri = verts[faces]
    edge1 = tri[:, 1] - tri[:, 0]
    edge2 = tri[:, 2] - tri[:, 0]
    return 0.5 * np.linalg.norm(np.cross(edge1, edge2), axis=1)


def compute_burning_surface_profile(phi, dx, dy, dz, inhibited_mask=None):
    """Returns (ab_total, pb_profile).

    ab_total: total active (non-inhibited) burning surface area (m^2).
    pb_profile: (nz,) ndarray, burning-perimeter-equivalent density (m) per
    z-slice, defined so that sum(pb_profile) * dz == ab_total exactly (by
    construction: both come from the same per-triangle area sum, just
    binned by triangle centroid z-index for pb_profile vs. summed outright
    for ab_total). This is what keeps the quasi-1D mass-generation
    integral (quasi1d.py) consistent with the whole-domain Ab.

    Note: at the two end slices (k=0 and k=nz-1), once an end face is
    burning, its triangles lie in a z=const plane rather than being swept
    along z, so "perimeter density" there is really a cap-area density --
    a hybrid quantity. This doesn't affect the sum-matches-total invariant
    above, only the hydraulic-diameter (4A/Pb) interpretation right at
    those two slices; see docs/assumptions.md.

    Returns (0.0, zeros(nz)) if there is no phi=0 crossing (fully solid or
    fully burned out) rather than raising.

    Runs marching_cubes on the whole grid, not a narrow-band-cropped
    region: a bounding-box crop around |phi| < margin was tried and
    measured slower, not faster, for this application's geometry -- a
    BATES/star core's burning surface is a ring (cross-section) swept the
    full grain length, so its axis-aligned bounding box still spans nearly
    the entire domain in every dimension (the box necessarily includes the
    hollow core interior too), and the added argwhere() bounding-box scan
    cost more than the smaller marching_cubes call saved. See
    docs/assumptions.md.
    """
    nz = phi.shape[2]
    pb_profile = np.zeros(nz)
    if phi.min() >= 0.0 or phi.max() <= 0.0:
        return 0.0, pb_profile

    verts, faces, _, _ = marching_cubes(phi, level=0.0, spacing=(dx, dy, dz))
    centroids = verts[faces].mean(axis=1)

    if inhibited_mask is not None:
        idx = np.round(centroids / np.array([dx, dy, dz])).astype(int)
        idx = np.clip(idx, 0, np.array(inhibited_mask.shape) - 1)
        is_inhibited_face = inhibited_mask[idx[:, 0], idx[:, 1], idx[:, 2]]
        faces = faces[~is_inhibited_face]
        centroids = centroids[~is_inhibited_face]

    if len(faces) == 0:
        return 0.0, pb_profile

    tri_areas = _triangle_areas(verts, faces)
    k_idx = np.clip(np.round(centroids[:, 2] / dz).astype(int), 0, nz - 1)
    np.add.at(pb_profile, k_idx, tri_areas)
    pb_profile /= dz

    return float(tri_areas.sum()), pb_profile


def compute_burning_surface_area(phi, dx, dy, dz, inhibited_mask=None):
    """Surface area (m^2) of the *active* (non-inhibited) phi=0 isosurface.

    Thin wrapper around compute_burning_surface_profile for call sites that
    only need the scalar total (see that function for the filtering
    approach: triangles whose centroid falls on an inhibited cell are
    classified out geometrically after marching-cubes extraction, since
    forcing inhibited cells to a sentinel value beforehand does not work --
    marching cubes detects a crossing from a sign change alone regardless of
    magnitude, so a positive sentinel next to a genuinely negative neighbor
    still registers a crossing).
    """
    ab_total, _ = compute_burning_surface_profile(phi, dx, dy, dz, inhibited_mask)
    return ab_total
