"""The chamber may not be fed propellant the grain does not contain.

Guards the sub-cell reinitialization (levelset.reinitialize). Its predecessor
took a Euclidean distance transform of the SIGN MASK, which cannot know where
inside a cell the interface lies: it snapped the interface out to the cell
boundary on every call, regrowing the grain. That inflated the generated mass
by +37% on the cylinder case below and, being a quantization effect rather
than a truncation error, it got WORSE as the grid was refined.
"""

import math

import numpy as np
import pytest

from rocket_sim import ballistics, geometry, levelset
from rocket_sim.ballistics import SimulationState
from rocket_sim.grain_shapes import BatesGrainParams

R, RC, L = 0.030, 0.010, 0.100
F0 = 0.010  # m/s, constant regression rate
_PARAMS = BatesGrainParams(outer_radius=R, core_radius=RC, length=L)


def _cylinder_phi(grid):
    """phi = r - RC, extruded with no end caps: a corner-free core whose exact
    regression is analytic."""
    x2d, y2d = grid.meshgrid_2d()
    return np.repeat((np.hypot(x2d, y2d) - RC)[:, :, None], grid.nz, axis=2)


def _front_radius(phi, grid):
    """Sub-voxel core radius: interpolate the phi=0 crossing along +x."""
    i0, j, k = grid.nx // 2, grid.ny // 2, grid.nz // 2
    seg = phi[i0:, j, k]
    b = np.nonzero(seg > 0.0)[0][0]
    a = b - 1
    return abs(grid.x[i0 + a] + grid.dx * (-seg[a] / (seg[b] - seg[a])))


def test_reinitialize_does_not_move_the_interface():
    """A perfect signed-distance cylinder must survive reinitialization."""
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    before = _front_radius(phi, grid)
    after = _front_radius(levelset.reinitialize(phi, grid.dx, grid.dy, grid.dz), grid)
    assert after == pytest.approx(before, abs=1.0e-5)   # 10 um on a 1 mm cell


def test_repeated_reinitialization_does_not_drift():
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    r0 = _front_radius(phi, grid)
    for _ in range(20):
        phi = levelset.reinitialize(phi, grid.dx, grid.dy, grid.dz)
    assert _front_radius(phi, grid) == pytest.approx(r0, abs=1.0e-5)


def test_reinitialize_preserves_sign_and_leaves_no_spurious_interface():
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    out = levelset.reinitialize(phi, grid.dx, grid.dy, grid.dz)
    assert np.array_equal(out > 0.0, phi > 0.0)
    # The far field is filled with a constant magnitude; two opposite-sign
    # cells must never both be far field, or marching cubes would find a
    # second, fictitious surface.
    width = (levelset.DEFAULT_BAND_GAMMA_CELLS + levelset.REINIT_MARGIN_CELLS) * grid.dx
    assert np.all(np.abs(out) <= width + 1e-12)
    ab, _ = geometry.compute_burning_surface_profile(out, grid.dx, grid.dy, grid.dz)
    assert ab == pytest.approx(2.0 * math.pi * RC * (grid.nz - 1) * grid.dz, rel=0.05)


def test_reinitialize_is_a_noop_without_an_interface():
    grid = geometry.make_grid_isotropic(R, L, 2.0e-3)
    solid = np.ones((grid.nx, grid.ny, grid.nz))
    assert levelset.reinitialize(solid, grid.dx, grid.dy, grid.dz) is solid


def test_front_reaches_the_commanded_radius():
    """Constant F for 1 s must advance the core by exactly F*t. The old reinit
    reached 15.9 mm of the required 20.0 mm at this resolution."""
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    mask = geometry.compute_inhibited_mask(grid, "bates", _PARAMS)
    F = np.where(~mask, F0, 0.0)
    travel = 0.0
    for _ in range(20):
        phi = levelset.advance_levelset(phi, grid.dx, grid.dy, grid.dz, F, mask,
                                        dt_total=0.05, reinit_every_n_steps=0)
        travel += F0 * 0.05
        if travel >= grid.dx:      # the cadence ballistics uses
            phi = levelset.reinitialize(phi, grid.dx, grid.dy, grid.dz)
            travel = 0.0
    assert _front_radius(phi, grid) == pytest.approx(RC + F0 * 1.0, rel=0.01)


def test_generated_mass_matches_swept_volume_on_a_corner_free_core():
    """The level-set machinery in isolation: no chamber, no end caps, constant
    rate, burned to extinction. This is the tightest the model gets -- 2.5%."""
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    mask = geometry.compute_inhibited_mask(grid, "bates", _PARAMS)
    F = np.where(~mask, F0, 0.0)
    r_burn = R      # compute_inhibited_mask freezes the case, from the OD out
    x2d, y2d = grid.meshgrid_2d()
    burnable = (x2d**2 + y2d**2) < r_burn**2

    def burnable_volume():
        return grid.voxel_volume * np.count_nonzero((phi > 0.0) & burnable[:, :, None])

    v0 = burnable_volume()
    generated = 0.0
    travel = 0.0
    _, pb_prev = geometry.compute_burning_surface_profile(phi, grid.dx, grid.dy, grid.dz, mask)
    for _ in range(400):
        phi = levelset.advance_levelset(phi, grid.dx, grid.dy, grid.dz, F, mask,
                                        dt_total=0.05, reinit_every_n_steps=0)
        travel += F0 * 0.05
        if travel >= grid.dx:
            phi = levelset.reinitialize(phi, grid.dx, grid.dy, grid.dz)
            travel = 0.0
        _, pb = geometry.compute_burning_surface_profile(phi, grid.dx, grid.dy, grid.dz, mask)
        generated += float(np.sum(0.5 * (pb_prev + pb) * F0)) * grid.dz * 0.05
        pb_prev = pb
        if burnable_volume() <= 0.005 * v0:
            break

    exact = math.pi * (r_burn**2 - RC**2) * (grid.nz - 1) * grid.dz
    assert generated / exact == pytest.approx(1.0, abs=0.05)


def test_reference_bates_mass_balance_closes():
    """End-to-end, with end caps, flame-spread ignition and the chamber ODE.
    The source is the swept volume; the denominator is an independent voxel
    count of the gas region. Deriving the source from the Ab integral instead
    left this at 1.11 -- the motor burned mass its grain did not have.
    """
    params = BatesGrainParams(outer_radius=R, core_radius=RC, length=L)
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    sim = SimulationState("bates", params, grid, 0.0,
                          math.pi / 4.0 * 0.00618**2, 6.0, igniter_mass=3.0e-3)
    while sim.t < 5.0 and sim.step(0.05):
        pass
    assert sim.mass_consumed > 0.3          # the grain really burned
    assert abs(sim.mass_balance_ratio - 1.0) < 0.02


def test_smooth_solid_volume_beats_a_voxel_count_on_a_known_cylinder():
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    box = ((grid.x[-1] - grid.x[0] + grid.dx) * (grid.y[-1] - grid.y[0] + grid.dy))
    exact = (box - math.pi * RC**2) * grid.nz * grid.dz
    smooth = geometry.smooth_solid_volume(
        phi, grid.voxel_volume, geometry.HEAVISIDE_EPS_CELLS * grid.dx)
    assert smooth == pytest.approx(exact, rel=5e-4)


def test_smooth_solid_volume_resolves_a_sub_cell_front_shift():
    """The property the mass source depends on: a front that moves a tenth of
    a cell must change the measured volume, which a voxel count cannot see."""
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    phi = _cylinder_phi(grid)
    eps = geometry.HEAVISIDE_EPS_CELLS * grid.dx
    shift = 0.1 * grid.dx
    v0 = geometry.smooth_solid_volume(phi, grid.voxel_volume, eps)
    v1 = geometry.smooth_solid_volume(phi - shift, grid.voxel_volume, eps)
    # solid shrinks by (core surface) * shift
    expected = 2.0 * math.pi * RC * grid.nz * grid.dz * shift
    assert v0 - v1 == pytest.approx(expected, rel=0.05)


def test_inhibited_mask_freezes_the_case_not_the_propellant():
    """It used to freeze two cells of propellant INSIDE the OD, inerting 14.5%
    of the web at 1 mm and 20% at 1.4 mm -- so total impulse rose 20% as the
    grid was refined instead of converging."""
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    mask = geometry.compute_inhibited_mask(grid, "bates", _PARAMS)
    x2d, y2d = grid.meshgrid_2d()
    r = np.hypot(x2d, y2d)
    assert np.array_equal(mask[:, :, 0], r >= R)
    # the outermost ring of propellant must still be free to burn
    ring = (r < R) & (r > R - grid.dx)
    assert ring.any()
    assert not mask[:, :, 0][ring].any()


def test_nearly_all_loaded_propellant_burns():
    params = BatesGrainParams(outer_radius=R, core_radius=RC, length=L)
    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    sim = SimulationState("bates", params, grid, 0.0,
                          math.pi / 4.0 * 0.00618**2, 6.0, igniter_mass=3.0e-3)
    while sim.t < 5.0 and sim.step(0.05):
        pass
    # loaded mass matches the analytic grain, and almost all of it burns
    exact = math.pi * (R**2 - RC**2) * L * sim.rho_p
    assert sim.m_prop == pytest.approx(exact, rel=0.02)
    assert sim.mass_consumed / sim.m_prop > 0.95     # was 0.853


# --------------------------------------------------------------------------
# The nozzle side of the ledger (Step 4.5).
#
# `mass_balance_ratio` compares the chamber's SOURCE against the grain's loss.
# It says nothing about the chamber's OUTLET, and that is where the mass used to
# go missing: `step` re-measured Vc between macro steps but carried rho_c across
# unchanged, so the gas already in the chamber never expanded into the volume
# the front had vacated. Every step invented rho_c * dVc of gas -- the right
# term with the wrong sign -- and the nozzle ejected 0.773% more mass than the
# grain generated. Two errors were cancelling again: that surplus was masking
# the ~1% by which the smoothed-Heaviside source reads under the voxel-counted
# consumption (which is what mass_balance_ratio measures, and it did not move).
# --------------------------------------------------------------------------

@pytest.fixture(scope="module")
def reference_burn():
    """One reference BATES burn, with every chamber-ODE call recorded."""
    calls = []
    real = ballistics.integrate_ballistics_step

    def spy(rho_c0, m_gen_total, ab, At, vc, dt, **kwargs):
        calls.append((vc, kwargs.get("v_dot", 0.0), dt))
        return real(rho_c0, m_gen_total, ab, At, vc, dt, **kwargs)

    grid = geometry.make_grid_isotropic(R, L, 1.0e-3)
    sim = SimulationState("bates", _PARAMS, grid, 0.0, math.pi / 4.0 * 0.00618**2,
                          6.0, cstar_eff=0.976, div_angle_deg=12.0, igniter_mass=0.0)
    volumes, burning_area, generated, ejected, times = [sim.vc], [sim.ab], [0.0], [0.0], [0.0]

    ballistics.integrate_ballistics_step = spy
    try:
        while sim.t < 5.0:
            # Record the final step too, so there is exactly one ODE call per
            # recorded volume -- run_simulation drops it, this must not.
            alive = sim.step(0.05)
            volumes.append(sim.vc)
            burning_area.append(sim.ab)
            generated.append(sim.m_gen)
            ejected.append(sim.m_out)
            times.append(sim.t)
            if not alive:
                break
    finally:
        ballistics.integrate_ballistics_step = real

    return dict(sim=sim, calls=calls, vc=volumes, ab=burning_area,
                t=np.array(times), m_gen=np.array(generated), m_out=np.array(ejected))


def test_the_gas_volume_is_continuous_across_macro_steps(reference_burn):
    """Vc(t) = vc + v_dot*t must land exactly where the next step starts. If it
    does not, the leftover volume appears at fixed rho_c between steps, and that
    is precisely the leak: gas mass rho_c*Vc rises without a source.
    """
    calls, volumes = reference_burn["calls"], reference_burn["vc"]
    assert len(calls) == len(volumes) - 1
    for (vc_start, v_dot, dt), vc_end in zip(calls, volumes[1:]):
        assert vc_start + v_dot * dt == pytest.approx(vc_end, rel=1e-12)


def test_blowdown_freezes_the_gas_volume(reference_burn):
    """With the grain consumed Vc really is constant, so v_dot is exactly zero
    -- which is also the bit-identical reduction of the rhs."""
    calls, areas = reference_burn["calls"], reference_burn["ab"]
    tail = [call for call, ab in zip(calls, areas[1:]) if ab == 0.0]
    assert len(tail) >= 2
    assert all(v_dot == 0.0 for _, v_dot, _ in tail)


def test_the_nozzle_ejects_no_more_mass_than_the_grain_generates(reference_burn):
    """The ledger this whole module is named for, read at the outlet. It stood
    at 1.00773 before Step 4.5. What is left is trapezoidal quadrature on 60-odd
    samples (the sub-dt blowdown steps are sampled coarsest of all), not a
    source: the scheme conserves rho_c*Vc by construction, as the continuity
    test above shows.
    """
    burn = reference_burn
    ratio = np.trapezoid(burn["m_out"], burn["t"]) / np.trapezoid(burn["m_gen"], burn["t"])
    assert ratio == pytest.approx(1.0, abs=5.0e-3)


def test_mass_balance_ratio_is_nan_before_anything_burns():
    params = BatesGrainParams(outer_radius=R, core_radius=RC, length=L)
    grid = geometry.make_grid_isotropic(R, L, 2.0e-3)
    sim = SimulationState("bates", params, grid, 0.0,
                          math.pi / 4.0 * 0.00618**2, 6.0)
    assert math.isnan(sim.mass_balance_ratio)
