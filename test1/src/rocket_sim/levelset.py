"""Narrow-band upwind (Godunov) level-set solver for 3D burnback tracking.

Solves phi_t + F|grad(phi)| = 0 via the first-order Osher-Sethian Godunov
scheme (Sethian, "Level Set Methods and Fast Marching Methods", ch. 6), with
explicit i,j,k stencils (numba nopython, parallel) rather than vectorized
numpy -- explicit loops are faster for this stencil since numpy vectorization
allocates many temporary arrays per call and numba's @stencil decorator
carries its own overhead for 3D stencils (see docs/assumptions.md).

F is a full (nx,ny,nz) field (per-cell burn rate, possibly spatially varying
from erosive burning and/or zero at not-yet-ignited cells -- see ignition.py
and quasi1d.py), not a single scalar. Update work is restricted to a narrow
band of cells with |phi| < gamma around the front (Adalsteinsson & Sethian,
1995): far-field cells are assumed not to change sign between band rebuilds,
which requires gamma to be sized so the front cannot cross the band within
reinit_every_n_steps substeps -- see docs/assumptions.md for the sizing
rationale (erosive burning makes F temporally variable, not just spatially,
which is why the default band width includes a safety margin beyond the
bare CFL-implied minimum).
"""

import math

import numpy as np
import skfmm
from numba import njit, prange

DEFAULT_BAND_GAMMA_CELLS = 6

# reinitialize() resolves distances a little past the band the solver updates,
# so every band cell's upwind stencil reads true distances rather than the
# constant far-field fill.
REINIT_MARGIN_CELLS = 2


@njit(parallel=True, nogil=True, cache=True)
def levelset_step_band(phi, dx, dy, dz, dt, F, inhibited_mask, band_i, band_j, band_k):
    """One Godunov substep, restricted to the cells listed in
    (band_i, band_j, band_k) (a flat list of (i,j,k) index triples, each
    appearing at most once -- see build_narrow_band). Cells outside the band
    are copied through unchanged. Safe under prange: every iteration writes
    a distinct out[i,j,k] and only reads the separate, not-mutated-in-loop
    phi input array."""
    nx, ny, nz = phi.shape
    out = phi.copy()
    n_band = band_i.shape[0]
    for t in prange(n_band):
        i = band_i[t]
        j = band_j[t]
        k = band_k[t]
        if inhibited_mask[i, j, k]:
            continue
        f_local = F[i, j, k]

        # Out-of-bounds one-sided differences are LINEARLY EXTRAPOLATED (the
        # ghost node continues the field's slope), not set to zero. Zeroing
        # them pinned any front lying on a domain boundary: a grain's end
        # faces sit exactly on the z=0 / z=length planes (extrude_and_cap
        # makes phi = 0 there), and with dzm = 0 the F >= 0 Godunov branch
        # takes gz = max(max(dzm,0)^2, min(dzp,0)^2) = 0 -- dzp is positive
        # (solid ahead) so it is discarded -- giving |grad phi| = 0. The end
        # face could not regress. See the module docstring.
        if i > 0:
            dxm = (phi[i, j, k] - phi[i - 1, j, k]) / dx
        else:
            dxm = (phi[i + 1, j, k] - phi[i, j, k]) / dx
        if i < nx - 1:
            dxp = (phi[i + 1, j, k] - phi[i, j, k]) / dx
        else:
            dxp = (phi[i, j, k] - phi[i - 1, j, k]) / dx

        if j > 0:
            dym = (phi[i, j, k] - phi[i, j - 1, k]) / dy
        else:
            dym = (phi[i, j + 1, k] - phi[i, j, k]) / dy
        if j < ny - 1:
            dyp = (phi[i, j + 1, k] - phi[i, j, k]) / dy
        else:
            dyp = (phi[i, j, k] - phi[i, j - 1, k]) / dy

        if k > 0:
            dzm = (phi[i, j, k] - phi[i, j, k - 1]) / dz
        else:
            dzm = (phi[i, j, k + 1] - phi[i, j, k]) / dz
        if k < nz - 1:
            dzp = (phi[i, j, k + 1] - phi[i, j, k]) / dz
        else:
            dzp = (phi[i, j, k] - phi[i, j, k - 1]) / dz

        if f_local >= 0.0:
            gx = max(max(dxm, 0.0) ** 2, min(dxp, 0.0) ** 2)
            gy = max(max(dym, 0.0) ** 2, min(dyp, 0.0) ** 2)
            gz = max(max(dzm, 0.0) ** 2, min(dzp, 0.0) ** 2)
        else:
            gx = max(max(dxp, 0.0) ** 2, min(dxm, 0.0) ** 2)
            gy = max(max(dyp, 0.0) ** 2, min(dym, 0.0) ** 2)
            gz = max(max(dzp, 0.0) ** 2, min(dzm, 0.0) ** 2)

        grad_mag = math.sqrt(gx + gy + gz)
        out[i, j, k] = phi[i, j, k] - dt * f_local * grad_mag
    return out


@njit(parallel=True, nogil=True, cache=True)
def _max_abs_over_band(F, band_i, band_j, band_k):
    """CFL reduction helper. Uses the `m = max(m, v)` re-assignment pattern,
    NOT an `if v > m: m = v` guard -- the if-guarded form is silently wrong
    (returns 0.0 instead of the true max) once numba actually parallelizes
    the loop; `m = max(m, v)` is the supported reduction form. See
    tests/test_levelset.py::test_max_abs_reduction_uses_supported_pattern."""
    n_band = band_i.shape[0]
    m = 0.0
    for t in prange(n_band):
        v = abs(F[band_i[t], band_j[t], band_k[t]])
        m = max(m, v)
    return m


def _band_indices(cell_mask):
    """Flat int64 (i, j, k) index arrays of the True cells of a boolean mask
    -- the single form the njit band kernels consume. Shared by the
    narrow-band builder and the all-cells (full-grid/warmup) call sites."""
    band_i, band_j, band_k = np.nonzero(cell_mask)
    return band_i.astype(np.int64), band_j.astype(np.int64), band_k.astype(np.int64)


def build_narrow_band(phi, gamma):
    """Flat (band_i, band_j, band_k) int64 arrays: cells with |phi| < gamma.
    A single np.nonzero pass (not a hand-rolled njit(parallel=True) kernel):
    this runs once per reinit cycle, not per substep, and a hand-rolled
    parallel version would need a two-pass parallel stream-compaction
    (count-then-scatter) to avoid dynamic lists inside njit(parallel=True)
    for a step that is not the per-substep hot path."""
    return _band_indices(np.abs(phi) < gamma)


def compute_cfl_dt_field(F, dx, dy, dz, band_i, band_j, band_k, cfl=0.4):
    """CFL-stable dt given the current narrow band. Returns math.inf if the
    band is empty or nothing in it has a nonzero rate (e.g. before any
    material is ignited) -- callers MUST treat an infinite/non-finite
    result as "nothing moves this step", never feed it into a further
    reduction (an empty-band np.max would raise ValueError otherwise)."""
    if band_i.shape[0] == 0:
        return math.inf
    f_max = _max_abs_over_band(F, band_i, band_j, band_k)
    if f_max <= 0.0:
        return math.inf
    return cfl * min(dx, dy, dz) / f_max


def _as_field(F, shape):
    if isinstance(F, np.ndarray) and F.ndim > 0:
        return F
    return np.full(shape, float(F))


def levelset_step(phi, dx, dy, dz, dt, F, inhibited_mask):
    """Single full-grid Godunov step (no narrow-band restriction) -- a thin
    convenience wrapper over levelset_step_band for direct testing/small-
    scale use. F may be a scalar or a full (nx,ny,nz) field. The narrow-band
    path (advance_levelset) is what the main simulation loop uses at
    production grid sizes."""
    F = _as_field(F, phi.shape)
    band_i, band_j, band_k = _band_indices(np.ones(phi.shape, dtype=np.bool_))
    return levelset_step_band(phi, dx, dy, dz, dt, F, inhibited_mask, band_i, band_j, band_k)


def advance_levelset(phi, dx, dy, dz, F, inhibited_mask, dt_total, cfl=0.4,
                      reinit_every_n_steps=10, band_gamma_cells=DEFAULT_BAND_GAMMA_CELLS):
    """Advance phi by dt_total, substepping at the CFL-stable dt, updating
    only the narrow band |phi| < gamma each substep and rebuilding the band
    (plus reinitializing phi to a signed-distance field) every
    reinit_every_n_steps substeps.

    F may be a scalar (broadcast to a uniform field) or a full (nx,ny,nz)
    array (the real per-cell erosive/ignition-gated rate from ballistics.py).

    Reinit cadence is substep-counted *within this call only*. Historically
    that was load-bearing: the old sign-mask reinitialize() discarded sub-cell
    progress, so calling it on every macro step (front movement is typically
    sub-cell: r=0.01 m/s * dt=0.05 s = 0.5 mm against a 0.7-1.8 mm cell) froze
    the front bit-for-bit. reinitialize() is now sub-cell accurate and safe to
    call at any cadence -- reinitializing every macro step and every cell of
    travel give the same answer to 0.1% -- so this counter is merely a cost
    control. Note a macro step usually runs only 2-3 substeps, so the default
    of 10 means this in-call reinit rarely fires at all; the reinit that
    actually happens is the caller's, at macro-step granularity (see
    ballistics.py's SimulationState._reinit_progress_accum).

    The narrow band still requires gamma to be sized so the front cannot cross
    it between band rebuilds. See docs/assumptions.md.
    """
    if dt_total <= 0.0:
        return phi
    F = _as_field(F, phi.shape)

    gamma = band_gamma_cells * min(dx, dy, dz)
    band_i, band_j, band_k = build_narrow_band(phi, gamma)

    elapsed = 0.0
    n_substeps = 0
    while elapsed < dt_total:
        dt_cfl = compute_cfl_dt_field(F, dx, dy, dz, band_i, band_j, band_k, cfl=cfl)
        if not math.isfinite(dt_cfl):
            break  # nothing ignited/burning in the current band this step
        dt = min(dt_cfl, dt_total - elapsed)
        phi = levelset_step_band(phi, dx, dy, dz, dt, F, inhibited_mask, band_i, band_j, band_k)
        elapsed += dt
        n_substeps += 1
        if reinit_every_n_steps and n_substeps % reinit_every_n_steps == 0:
            phi = reinitialize(phi, dx, dy, dz)
            band_i, band_j, band_k = build_narrow_band(phi, gamma)
    return phi


def reinitialize(phi, dx, dy, dz, band_gamma_cells=DEFAULT_BAND_GAMMA_CELLS):
    """Re-establish phi as a signed-distance field WITHOUT moving the zero
    level set. Fast marching (scikit-fmm) seeded from the sub-cell interface
    position that linear interpolation of phi implies.

    The previous implementation took a Euclidean distance transform of the
    SIGN MASK, which knows nothing about where inside a cell the interface
    lies. A solid cell one cell away from gas is assigned +dx however thin its
    remaining propellant, so every call snapped the interface out to the cell
    boundary and regrew the grain. Measured on a full constant-rate burn of a
    cylindrical core, that inflated the generated mass by +37% over the
    volume actually consumed; this version leaves +2.5% (and converges with
    resolution, which the old one did not -- it got worse). It is also why
    reinitializing on every macro step used to freeze the front outright.

    Distances are resolved only out to (band_gamma_cells + REINIT_MARGIN_CELLS)
    cells -- all the solver's narrow band or marching cubes ever reads -- and
    the far field is filled with that width, carrying the correct sign. Two
    opposite-sign cells can never both be far-field (they would straddle the
    interface), so the fill introduces no spurious phi=0 crossing.
    """
    if phi.min() >= 0.0 or phi.max() <= 0.0:
        return phi  # no interface to rebuild (fully solid or fully burned out)
    width = (band_gamma_cells + REINIT_MARGIN_CELLS) * min(dx, dy, dz)
    near = skfmm.distance(phi, dx=[dx, dy, dz], narrow=width)
    far = np.ma.getmaskarray(near)
    return np.where(far, np.where(phi > 0.0, width, -width), np.ma.getdata(near))


def numba_warmup():
    """Force JIT compilation of the narrow-band kernels on a tiny dummy
    array. parallel=True kernels have materially higher one-time compile
    cost than plain njit, so pre-warming both matters more here than before."""
    phi = np.random.default_rng(0).normal(size=(6, 6, 6)).astype(np.float64)
    mask = np.zeros((6, 6, 6), dtype=np.bool_)
    F = np.full((6, 6, 6), 1.0)
    band_i, band_j, band_k = _band_indices(np.ones((6, 6, 6), dtype=np.bool_))
    levelset_step_band(phi, 1.0, 1.0, 1.0, 1e-6, F, mask, band_i, band_j, band_k)
    _max_abs_over_band(F, band_i, band_j, band_k)
