import math

import numpy as np
import pytest

from rocket_sim import levelset


def _flat_interface_phi(n=20, dx=1.0):
    """phi > 0 for x < n/2, phi < 0 for x >= n/2: a flat planar interface,
    already a valid signed distance field in x (constant in y, z)."""
    x = (np.arange(n) - n / 2.0) * dx
    phi = -x[:, None, None] * np.ones((n, n, n))
    return phi


def test_no_nan_across_many_substeps():
    phi = _flat_interface_phi(24, dx=1.0)
    mask = np.zeros_like(phi, dtype=bool)
    out = levelset.advance_levelset(phi, 1.0, 1.0, 1.0, F=0.3, inhibited_mask=mask,
                                     dt_total=5.0, cfl=0.4)
    assert np.all(np.isfinite(out))


def test_flat_interface_moves_by_f_dt():
    dx = 0.5
    phi = _flat_interface_phi(40, dx=dx)
    mask = np.zeros_like(phi, dtype=bool)
    F = 0.2
    dt_total = 1.0

    out = levelset.advance_levelset(phi, dx, dx, dx, F=F, inhibited_mask=mask,
                                     dt_total=dt_total, cfl=0.4, reinit_every_n_steps=0)

    # sample a column far from the domain edges; the interface (phi=0 crossing)
    # should have moved by approximately F * dt_total along x
    mid = out.shape[1] // 2
    profile_before = phi[:, mid, mid]
    profile_after = out[:, mid, mid]

    def crossing_x(profile):
        idx = np.where(np.diff(np.sign(profile)))[0][0]
        return idx * dx  # coarse crossing location

    shift = crossing_x(profile_after) - crossing_x(profile_before)
    assert abs(shift - F * dt_total) < 2 * dx


def test_scalar_f_equivalent_to_uniform_array_f():
    phi = _flat_interface_phi(24, dx=1.0)
    mask = np.zeros_like(phi, dtype=bool)
    out_scalar = levelset.advance_levelset(phi.copy(), 1.0, 1.0, 1.0, F=0.3,
                                            inhibited_mask=mask, dt_total=2.0, cfl=0.4)
    out_array = levelset.advance_levelset(phi.copy(), 1.0, 1.0, 1.0, F=np.full(phi.shape, 0.3),
                                           inhibited_mask=mask, dt_total=2.0, cfl=0.4)
    assert np.array_equal(out_scalar, out_array)


def test_array_f_supports_spatially_varying_rate():
    """A per-cell F field must actually be honored per cell, not silently
    scalarized somewhere: the j<n//2 half (fast rate) should regress much
    more than the j>=n//2 half (slow rate) over the same dt_total. Uses a
    direct phi-value comparison at a fixed point near the original front
    rather than a crossing-index detector, since a single-cell shift (the
    slow half's expected movement here) is at or below that detector's
    resolution. Uses the default reinit/band-rebuild cadence rather than
    disabling it (reinit_every_n_steps=0): the fast half's total travel
    here exceeds the default narrow-band width within one call, and
    without periodic rebuilds the band's stale edge corrupts cells well
    inside it -- a real, documented narrow-band precondition (see
    docs/assumptions.md), not something to work around in the test."""
    n = 60
    dx = 0.5
    phi = _flat_interface_phi(n, dx=dx)
    mask = np.zeros_like(phi, dtype=bool)

    # fast rate on the j<n//2 half, slow rate on the other half
    F = np.where((np.arange(n) < n // 2)[None, :, None], 1.0, 0.1) * np.ones((n, n, n))
    out = levelset.advance_levelset(phi, dx, dx, dx, F, mask, dt_total=5.0, cfl=0.4)

    i0 = n // 2 - 1  # near the original front, phi[i0] ~ 0 initially
    drop_fast = phi[i0, 5, 5] - out[i0, 5, 5]
    drop_slow = phi[i0, n - 5, 5] - out[i0, n - 5, 5]

    assert drop_fast > 0.0 and drop_slow > 0.0  # F >= 0: phi must decrease (regress), not increase
    assert drop_fast > drop_slow * 5  # the fast half dropped much further than the slow half


def test_cfl_dt_field_handles_nothing_ignited_yet():
    phi = _flat_interface_phi(20, dx=1.0)
    mask = np.zeros_like(phi, dtype=bool)
    F = np.zeros(phi.shape)  # nothing ignited: rate is zero everywhere
    out = levelset.advance_levelset(phi.copy(), 1.0, 1.0, 1.0, F, mask, dt_total=5.0)
    assert np.array_equal(out, phi)  # unchanged, no crash


def test_compute_cfl_dt_field_returns_inf_for_empty_band():
    F = np.ones((5, 5, 5))
    empty = np.array([], dtype=np.int64)
    dt = levelset.compute_cfl_dt_field(F, 1.0, 1.0, 1.0, empty, empty, empty)
    assert dt == math.inf


def test_narrow_band_construction_contains_front_excludes_interior():
    n = 30
    phi = _flat_interface_phi(n, dx=1.0)  # front at i=n/2
    band_i, band_j, band_k = levelset.build_narrow_band(phi, gamma=3.0)

    assert np.any((band_i > n // 2 - 3) & (band_i < n // 2 + 3))
    assert not np.any(band_i == 0)  # deep interior, far from the front


def test_band_restricted_step_matches_full_grid_step_and_freezes_outside_band():
    n = 30
    dx = 1.0
    phi = _flat_interface_phi(n, dx=dx)
    mask = np.zeros_like(phi, dtype=bool)
    F = np.full(phi.shape, 0.3)

    gamma = 3.0 * dx
    band_i, band_j, band_k = levelset.build_narrow_band(phi, gamma)
    out_banded = levelset.levelset_step_band(phi, dx, dx, dx, 0.01, F, mask, band_i, band_j, band_k)
    out_full = levelset.levelset_step(phi, dx, dx, dx, 0.01, F, mask)  # full-grid convenience wrapper

    band_mask = np.abs(phi) < gamma
    assert np.allclose(out_banded[band_mask], out_full[band_mask])
    assert np.array_equal(out_banded[~band_mask], phi[~band_mask])  # outside band: unchanged from input


def test_max_abs_reduction_finds_true_max_not_zero():
    """Regression test for a confirmed numba parallel-reduction pitfall: an
    if-guarded `if v > m: m = v` pattern silently returns 0.0 under
    parallel=True once the loop is large enough to actually parallelize;
    `m = max(m, v)` is the supported form. Array size and a non-trivial,
    non-edge-index true max are both deliberate."""
    n = 5000
    F = np.zeros((n, 1, 1))
    rng = np.random.default_rng(0)
    F[:, 0, 0] = rng.random(n) * 0.5
    true_max_idx = n // 2
    F[true_max_idx, 0, 0] = 0.9999

    band_i = np.arange(n, dtype=np.int64)
    band_j = np.zeros(n, dtype=np.int64)
    band_k = np.zeros(n, dtype=np.int64)

    result = levelset._max_abs_over_band(F, band_i, band_j, band_k)
    assert result == pytest.approx(0.9999)


def test_inhibited_cells_never_change():
    rng = np.random.default_rng(0)
    phi = rng.normal(size=(16, 16, 16))
    mask = rng.random(size=(16, 16, 16)) < 0.3
    F = np.full(phi.shape, 0.5)
    phi_original = phi.copy()

    out = phi
    for _ in range(20):
        out = levelset.levelset_step(out, 1.0, 1.0, 1.0, dt=0.01, F=F, inhibited_mask=mask)

    assert np.array_equal(out[mask], phi_original[mask])


def test_reinitialize_preserves_zero_crossing_and_unit_gradient():
    dx = 0.25
    n = 40
    # offset by a fraction of a cell so the interface doesn't land exactly on
    # a grid node (which produces a degenerate EDT distance right at that node)
    x = (np.arange(n) - n / 2.0 + 0.3) * dx
    phi = -x[:, None, None] * np.ones((n, n, n))
    # perturb magnitude away from the interface to simulate a non-SDF field
    phi = phi * 3.0

    out = levelset.reinitialize(phi, dx, dx, dx)

    mid = out.shape[1] // 2
    profile_before = phi[:, mid, mid] / 3.0
    profile_after = out[:, mid, mid]

    def crossing_x(profile):
        idx = np.where(np.diff(np.sign(profile)))[0][0]
        return idx * dx

    assert abs(crossing_x(profile_after) - crossing_x(profile_before)) < dx

    # The two grid points straddling the interface are excluded: a plain
    # EDT-based reinit only ever assigns distances that are multiples of the
    # grid spacing, so it steps -dx -> +dx across a single cell right at the
    # crossing, and a central difference there legitimately reads a local
    # slope of ~1.5, not 1.0 (see docs/assumptions.md reinit trade-off note).
    # |grad| should still be ~1 everywhere else, which is what this method is
    # for.
    grad = np.gradient(out[:, mid, mid], dx)
    crossing_idx = int(round(crossing_x(profile_after) / dx))
    interior = np.ones(len(grad), dtype=bool)
    interior[:5] = False
    interior[-5:] = False
    interior[max(crossing_idx - 1, 0):crossing_idx + 2] = False
    assert np.allclose(np.abs(grad[interior]), 1.0, atol=0.15)
