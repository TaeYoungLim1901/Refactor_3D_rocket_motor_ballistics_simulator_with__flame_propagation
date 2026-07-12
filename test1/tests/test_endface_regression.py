"""The end faces must actually regress (Step 7.5).

`extrude_and_cap` puts the grain's end faces exactly on the z = 0 and
z = length planes, so phi = 0 there -- and those planes are the level-set
domain boundary. `levelset_step_band` used to set the out-of-bounds one-sided
difference to zero, which made the F >= 0 Godunov branch read

    gz = max(max(dzm, 0)^2, min(dzp, 0)^2) = max(0, 0) = 0

at k = 0 (dzp is POSITIVE -- solid lies ahead -- so min(dzp, 0) discards it).
Every neighbour in that plane is also phi = 0, so gx = gy = 0 too and
|grad phi| = 0: the boundary node never moved and the end face was PINNED.

Consequences, all measured before the fix: the faces regressed at roughly half
rate, the grain never shortened, the core's lateral area 2 pi (rc + w) L stayed
too large, and A_b ran up to +28% over the exact analytic BATES by burnout --
which is where the 3D engine's +17% peak-Pc disagreement with 0d_ode came from.
Worse, the error was NOT monotone in the voxel size: whether
ceil(L/voxel)*voxel == L decided whether the AFT face landed on the boundary
plane too, so the answer depended on a rounding accident.

The fix is a linear extrapolation of the ghost node (dzm := dzp at k = 0),
which is exactly right for a distance field continuing into the gas.

The analytic BATES is the reference here, and it is not an approximation: the
exact eikonal erosion of the solid rectangle [rc, R] x [0, L] by a ball of
radius w is [rc + w, R] x [w, L - w] (distance-to-gas is min(r - rc, z, L - z),
a min of three linear functions, so the erosion keeps its corners sharp). That
is precisely `BatesRegression`'s closed form -- core grows by w, length shrinks
by w per exposed face.
"""

import numpy as np
import pytest

from rocket_sim import geometry, levelset
from rocket_sim.ballistics import GrainState3D
from rocket_sim.grain_shapes import BatesGrainParams
from rocket_sim.regression2d import regression_for

MM = 1.0e-3
RHO_P = 1750.0
R_CONST = 5.0e-3          # m/s, uniform: the geometry is what is under test
DT = 0.02

REF = BatesGrainParams(outer_radius=30 * MM, core_radius=10 * MM, length=100 * MM)


def _burn(params, voxel, web_target):
    """Burn the level set at a constant rate up to `web_target`. Returns the
    grain state, its grid, and the web actually reached."""
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, voxel,
                                        warn_over_soft_limit=False)
    grain = GrainState3D(params and "bates", params, grid, 0.0, "full_core",
                         1.0, RHO_P)
    F = np.where(~grain.od_inhibited_mask, R_CONST, 0.0)
    n = int(round(web_target / (R_CONST * DT)))
    for _ in range(n):
        grain.advance(F, DT)
    return grain, grid, n * R_CONST * DT


def _axial_zero_crossing(phi_line, z):
    """First negative->positive crossing, linearly interpolated: the forward
    end face's z position."""
    for i in range(len(phi_line) - 1):
        if phi_line[i] <= 0.0 < phi_line[i + 1]:
            f = -phi_line[i] / (phi_line[i + 1] - phi_line[i])
            return z[i] + f * (z[i + 1] - z[i])
    return float("nan")


@pytest.mark.parametrize("voxel", [1.0 * MM, 0.7 * MM])
def test_end_faces_regress_at_the_burn_rate(voxel):
    """The end faces are on the domain boundary; the core wall is in the grid
    interior. Both must track the commanded web. The core wall is the control:
    it always did, which is what localized the defect to the boundary."""
    web = 8.0 * MM
    grain, grid, web = _burn(REF, voxel, web)

    i = int(np.argmin(np.abs(grid.x - 20 * MM)))     # mid-web radius
    j = int(np.argmin(np.abs(grid.y)))
    line = grain.phi[i, j, :]

    forward = _axial_zero_crossing(line, grid.z)
    aft = _axial_zero_crossing(line[::-1], grid.z[::-1])

    # Within a fifth of a cell of the exact face position. Before the fix the
    # forward face sat ~4 mm (4-6 cells) behind, and for the first 3 mm of web
    # it had not moved AT ALL.
    assert forward == pytest.approx(web, abs=0.2 * voxel)
    assert aft == pytest.approx(REF.length - web, abs=0.2 * voxel)

    # The control.
    k = int(np.argmin(np.abs(grid.z - REF.length / 2)))
    i0 = int(np.argmin(np.abs(grid.x)))
    core = _axial_zero_crossing(grain.phi[i0:, j, k], grid.x[i0:])
    assert core == pytest.approx(REF.core_radius + web, abs=0.2 * voxel)


@pytest.mark.parametrize("voxel,tol", [(1.0 * MM, 0.05), (0.7 * MM, 0.04)])
def test_burning_area_tracks_the_analytic_bates(voxel, tol):
    """A_b(w) against the closed form, across the burn. The end-face pinning
    showed up here as a monotonically growing overestimate (up to +28%),
    because a grain that never shortens keeps too much core wall."""
    analytic = regression_for("bates", REF, "Neither")
    for web in (2 * MM, 6 * MM, 10 * MM, 14 * MM, 18 * MM):
        grain, grid, w = _burn(REF, voxel, web)
        ab = geometry.compute_burning_surface_area(
            grain.phi, grid.dx, grid.dy, grid.dz, grain.od_inhibited_mask)
        assert ab == pytest.approx(analytic.burning_area(w), rel=tol), (
            f"voxel {voxel * 1e3} mm, web {w * 1e3} mm: "
            f"3D {ab * 1e4:.2f} vs analytic {analytic.burning_area(w) * 1e4:.2f} cm^2")


def test_boundary_gradient_is_not_zeroed():
    """The kernel-level invariant, directly: a front sitting ON the k=0 plane
    with solid ahead of it must advance. Zeroing the out-of-bounds difference
    made |grad phi| = 0 there and froze it."""
    dx = 1.0 * MM
    # phi = z (a valid distance field), zero exactly on the k=0 plane.
    phi = np.tile(np.arange(5, dtype=float) * dx, (3, 3, 1))
    mask = np.zeros_like(phi, dtype=bool)
    F = np.full(phi.shape, 1.0)

    out = levelset.levelset_step(phi, dx, dx, dx, dt=1.0e-4, F=F,
                                 inhibited_mask=mask)
    # After dt at unit speed every node, boundary included, drops by exactly dt.
    assert out[1, 1, 0] == pytest.approx(-1.0e-4, rel=1e-12)
    assert out[1, 1, 2] == pytest.approx(2 * dx - 1.0e-4, rel=1e-12)
