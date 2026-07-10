"""Simulation grid, OD masking, and geometric quantities (Vc, Ab, and their
per-z-slice profiles used by the quasi-1D ballistics model)."""

import math
import warnings
from dataclasses import dataclass, field
from typing import NamedTuple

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


# Soft guardrails, NOT hard caps: a large grid is a legitimate choice on a
# machine with the RAM for it, so an oversized request warns (headless) or
# asks for confirmation (GUI) instead of raising. 400/axis and 20M total is
# roughly where a 1 mm voxelization of a small-to-mid KNSB motor stops being
# comfortable on an ordinary laptop.
WARN_VOXELS_PER_AXIS = 400
WARN_TOTAL_VOXELS = 20_000_000

# Measured peak working set of a full BATES burn, minus the ~150 MB
# interpreter/numba/scipy baseline, divided by cell count: 84.9 / 88.7 / 89.6
# B/cell at 1.2 / 0.9 / 0.75 mm voxels (slope between the outer two: 91 B).
# Covers phi, the speed field, the masks and the transient marching-cubes and
# EDT-reinitialization allocations. Rounded up for headroom.
BYTES_PER_CELL_SOLVER = 96
# The GUI additionally caches one float32 copy of phi per macro step for 3D
# playback (animation.FrameCache).
BYTES_PER_CELL_FRAME = 4
BASE_PROCESS_BYTES = 150_000_000


class GridCost(NamedTuple):
    """What a candidate grid would cost, without allocating it."""
    dims: tuple
    cells: int
    solver_bytes: int
    frame_bytes: int

    @property
    def total_bytes(self):
        return BASE_PROCESS_BYTES + self.solver_bytes + self.frame_bytes

    @property
    def total_gb(self):
        return self.total_bytes / 2**30

    @property
    def over_soft_limit(self):
        return (max(self.dims) > WARN_VOXELS_PER_AXIS
                or self.cells > WARN_TOTAL_VOXELS)


def estimate_grid_cost(outer_radius, length, voxel_size, radial_margin=1.15,
                       frame_count=0):
    """Cell count and peak-memory estimate for the grid make_grid_isotropic
    would build. `frame_count` is the number of cached playback frames (0 for
    a headless run; for the GUI, an upper bound is max_time/dt_macro + 1,
    since a run that burns out early caches fewer).

    The byte figures are empirical (see BYTES_PER_CELL_SOLVER) and good to
    about +/-10%; they exist to let a user judge whether a grid fits in RAM,
    not to be exact.
    """
    dims = isotropic_grid_dims(outer_radius, length, voxel_size, radial_margin)
    cells = dims[0] * dims[1] * dims[2]
    return GridCost(dims=dims, cells=cells,
                    solver_bytes=cells * BYTES_PER_CELL_SOLVER,
                    frame_bytes=cells * BYTES_PER_CELL_FRAME * frame_count)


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


def make_grid_isotropic(outer_radius, length, voxel_size, radial_margin=1.15,
                        warn_over_soft_limit=True):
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

    A grid past the soft limits (WARN_TOTAL_VOXELS et al.) is allowed -- it
    only warns, so a machine with the RAM can run it. Pass
    warn_over_soft_limit=False to silence that (the GUI does, because it has
    already put the same estimate in front of the user).
    """
    cost = estimate_grid_cost(outer_radius, length, voxel_size, radial_margin)
    if warn_over_soft_limit and cost.over_soft_limit:
        nx, ny, nz = cost.dims
        warnings.warn(
            f"target voxel size {voxel_size * 1e3:.3g} mm yields a "
            f"{nx}x{ny}x{nz} = {cost.cells:,} cell grid, past the soft limit "
            f"of {WARN_VOXELS_PER_AXIS}/axis or {WARN_TOTAL_VOXELS:,} total; "
            f"expect roughly {cost.total_gb:.1f} GB of memory and a long run.",
            RuntimeWarning, stacklevel=2,
        )
    return SimulationGrid(*cost.dims, voxel_size, voxel_size, voxel_size)


def compute_inhibited_mask(grid, shape, params):
    """Boolean mask, True where a cell is *permanently* inhibited (frozen,
    never burns): everything at or beyond the propellant outer diameter -- the
    case-bonded wall -- and nothing else.

    This used to freeze a two-cell-thick annulus *inside* the OD
    (r >= outer_radius - 2*max(dx)). That propellant then never burned: 14.5%
    of the web at the 1 mm default and 20% at 1.4 mm, so total impulse did not
    converge under grid refinement (481 -> 577 N*s from 1.4 to 0.5 mm) and the
    delivered ISP the GUI reports, which divides by the LOADED mass, read far
    too low. phi is solid everywhere outside the core (build_2d_cross_section_
    mask treats beyond-OD as inert case material), so freezing from the OD
    outward stops the front exactly at the propellant surface. The frozen
    region is still many cells thick -- the grid carries a 15% radial margin.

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
    od_inhibited_2d = r2d >= params.outer_radius
    return np.broadcast_to(od_inhibited_2d[:, :, None], (grid.nx, grid.ny, grid.nz)).copy()


def compute_free_volume(phi, voxel_volume):
    """Volume (m^3) of the burned-away/gas region (phi < 0)."""
    return float(np.count_nonzero(phi < 0.0)) * voxel_volume


# Half-width of the smoothed Heaviside, in cells. 1.0 measures the volume of an
# analytic cylinder to 0.01% and, unlike a raw voxel count, resolves a front
# that has moved a fraction of a cell -- which is the common case at dt_macro.
HEAVISIDE_EPS_CELLS = 1.0


def smooth_solid_volume(phi, voxel_volume, eps):
    """Sub-voxel volume (m^3) of the solid region (phi > 0), integrating the
    standard C^1 smoothed Heaviside

        H_eps(phi) = 1/2 (1 + phi/eps + sin(pi phi/eps)/pi),  |phi| < eps

    A raw count of phi > 0 cells quantizes the interface to whole cells, so its
    step-to-step DIFFERENCE is meaningless when the front advances less than a
    cell per macro step. This does not quantize, which is what lets the mass
    source be derived from the volume the level set actually swept.
    """
    x = np.clip(phi / eps, -1.0, 1.0)
    solid_fraction = 0.5 * (1.0 + x + np.sin(math.pi * x) / math.pi)
    return float(np.sum(solid_fraction)) * voxel_volume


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
