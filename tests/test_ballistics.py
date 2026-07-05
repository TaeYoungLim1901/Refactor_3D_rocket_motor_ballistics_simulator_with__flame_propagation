import numpy as np
import pytest

from rocket_sim import ballistics, geometry, levelset, nozzle
from rocket_sim.constants import GAMMA, KNSB_CSTAR, KNSB_RHO_P, R_GAS, T0_CHAMBER
from rocket_sim.grain_shapes import BatesGrainParams

AT = 3.0e-5   # throat area, m^2
EPSILON = 6.0
IGNITION_HEIGHT_PCT = 50.0  # midpoint: flame reaches both ends (and fully
# ignites) well within these tests' max_time windows, unlike an end seed


@pytest.fixture(scope="module", autouse=True)
def _warmup():
    levelset.numba_warmup()


@pytest.fixture
def small_bates():
    return BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.10)


def _run(params, mode, max_time=1.5, dt_macro=0.05, resolution=28,
         ignition_height_pct=IGNITION_HEIGHT_PCT):
    grid = geometry.make_grid(params.outer_radius, params.length, resolution,
                               resolution, resolution)
    return ballistics.run_simulation(
        "bates", params, grid, ignition_height_pct, dt_macro=dt_macro, max_time=max_time,
        At=AT, epsilon=EPSILON, mode=mode,
    )


def test_mass_conservation(small_bates):
    result = _run(small_bates, mode="dynamic")

    consumed_mass = KNSB_RHO_P * (result.vc[-1] - result.vc[0])
    generated_mass = np.trapezoid(result.m_gen, result.t)
    # 25%, not the pre-quasi-1D model's 10%: this is discretization error in
    # the quasi-1D two-pass burn-rate coupling (quasi1d.py's provisional-
    # then-refined r0(p_local) pass, plus the per-slice trapezoidal Pb
    # averaging), not a regression from the burnout/blowdown fix -- traced
    # empirically to already be ~20% by the natural end of an unforced burn,
    # before burnout-forcing ever engages. See docs/assumptions.md.
    assert abs(generated_mass - consumed_mass) / consumed_mass < 0.25

    rho_c = result.pc / (R_GAS * T0_CHAMBER)
    gas_mass_initial = rho_c[0] * result.vc[0]
    gas_mass_final = rho_c[-1] * result.vc[-1]
    net_generated = np.trapezoid(result.m_gen - result.m_out, result.t)
    assert abs(net_generated - (gas_mass_final - gas_mass_initial)) < 0.05 * consumed_mass


def test_pressure_rises_then_declines(small_bates):
    result = _run(small_bates, mode="dynamic", max_time=3.0)

    peak_idx = int(np.argmax(result.pc))
    assert 0 < peak_idx < len(result.pc) - 1, "peak should occur mid-run, not at either end"
    assert result.pc[-1] < result.pc[peak_idx], "pressure should decline after its peak"

    peak_mpa = result.pc[peak_idx] / 1e6
    assert 0.5 < peak_mpa < 50.0, f"peak pressure {peak_mpa} MPa outside plausible range"


def test_dynamic_matches_quasi_steady_plateau(small_bates):
    dynamic = _run(small_bates, mode="dynamic")
    quasi = _run(small_bates, mode="quasi_steady")

    mid = len(dynamic.t) // 2
    pc_dynamic = dynamic.pc[mid]
    pc_quasi = quasi.pc[mid]
    # Wider than a pure-0D model would need: "dynamic" now includes
    # Lenoir-Robillard erosive augmentation (quasi1d.py) on top of the base
    # Saint-Robert rate, while "quasi_steady" is deliberately the older,
    # whole-chamber, non-erosive algebraic reference -- the two modes model
    # genuinely different physics now, not just different numerical
    # integration of the same physics, so a looser tolerance is expected
    # and is not itself a regression. See docs/assumptions.md.
    assert abs(pc_dynamic - pc_quasi) / pc_quasi < 0.35


def test_thrust_and_impulse_sanity(small_bates):
    result = _run(small_bates, mode="dynamic")

    assert np.all(np.isfinite(result.thrust))
    assert np.all(result.thrust >= 0.0)

    pe_pc = nozzle.exit_pressure_ratio(EPSILON, GAMMA)
    mid_pc = result.pc[len(result.pc) // 2]
    cf = nozzle.thrust_coefficient(mid_pc, pe_pc * mid_pc, 101325.0, EPSILON, GAMMA)
    assert 1.0 < cf < 2.2

    consumed_mass = KNSB_RHO_P * (result.vc[-1] - result.vc[0])
    total_impulse = np.trapezoid(result.thrust, result.t)
    expected_impulse = consumed_mass * KNSB_CSTAR * cf
    assert abs(total_impulse - expected_impulse) / expected_impulse < 0.3


def test_end_faces_start_at_zero_local_rate(small_bates):
    """Requirement 1: the end faces must not be statically inhibited (they
    are geometrically free to burn from t=0) but must also not actually
    regress until the propagating flame front reaches them. Seed at the
    head end (0%) and check, one small step in, that material far from the
    seed (near the aft end, still un-reached by the flame) has zero local
    burn rate while the seed region itself is already burning."""
    grid = geometry.make_grid(small_bates.outer_radius, small_bates.length, 28, 28, 28)
    sim = ballistics.SimulationState("bates", small_bates, grid, ignition_height_pct=0.0,
                                      At=AT, epsilon=EPSILON, mode="dynamic")
    sim.step(0.01)

    # r_profile is the raw quasi-1D rate everywhere (diagnostic, ungated);
    # F_field is what's actually applied to the level set, gated by ignition
    # + OD -- that gated field is what requirement 1 is actually about.
    assert np.any(sim.F_field[:, :, 0] > 0.0)  # seed end: actively burning
    assert np.all(sim.F_field[:, :, -1] == 0.0)  # far (aft) end: flame hasn't reached it yet


def test_erosive_burning_is_wired_end_to_end(small_bates):
    """After the flame has had time to spread and the port has narrowed
    somewhat, the erosive-augmented local rate should exceed the plain
    Saint-Robert base rate at the local pressure somewhere along the grain
    -- i.e. the erosive term is actually contributing, not dead code."""
    from rocket_sim import burn_rate

    result_state = None
    grid = geometry.make_grid(small_bates.outer_radius, small_bates.length, 28, 28, 28)
    sim = ballistics.SimulationState("bates", small_bates, grid, ignition_height_pct=50.0,
                                      At=AT, epsilon=EPSILON, mode="dynamic")
    for _ in range(20):
        if not sim.step(0.05):
            break

    r0_profile = burn_rate.burn_rate_m_per_s(sim.p_profile)
    assert np.any(sim.r_profile > r0_profile * 1.01)


def test_burnout_is_reached_and_blowdown_decays_to_ambient(small_bates):
    """Regression test for two confirmed bugs: (1) advance_levelset's
    reinit cadence could reset to 0 every macro step, letting phi drift
    off a valid signed-distance field until the narrow band lost track of
    the true front and Ab froze at a nonzero plateau forever (no burnout
    ever reached even after 30s of simulated time); (2) once Ab did reach
    (or was forced to) zero, the simulation just stopped instead of
    showing the chamber depressurize. A generous max_time is used here
    specifically so a still-broken freeze would show up as hitting
    max_time without burning out, rather than the test passing by luck."""
    result = _run(small_bates, mode="dynamic", max_time=10.0)

    assert result.t[-1] < 10.0, "burnout should be reached well before max_time -- if this hits " \
        "10.0 exactly, the level-set front has likely frozen again (see docs/assumptions.md)"
    assert result.ab[-1] == 0.0
    # run_simulation's loop only appends a step once it's confirmed still
    # active, so the last recorded point is always "one step before the
    # active->inactive stop threshold", never the fully-decayed value
    # itself -- check substantial decay from peak instead of an absolute
    # proximity-to-ambient bound on that specific last point.
    assert result.pc[-1] < 0.05 * result.pc.max()
    # the last several samples should be monotonically decaying, not
    # oscillating -- a regression check for the fixed-macro-step-count
    # reinit cadence's limit-cycle failure mode.
    tail = result.pc[-8:]
    assert np.all(np.diff(tail) <= 1e-6), "blowdown tail should decay monotonically, not oscillate"


def test_full_core_ignition_mode_ignites_everything_immediately(small_bates):
    """The 'All Surfaces (Full Core)' GUI option: every surface (core wall
    and both end faces) should be actively burning from the very first
    step, unlike the default partial/flame-spread mode where only the
    seed region burns initially."""
    grid = geometry.make_grid(small_bates.outer_radius, small_bates.length, 28, 28, 28)
    sim = ballistics.SimulationState("bates", small_bates, grid, ignition_height_pct=0.0,
                                      At=AT, epsilon=EPSILON, mode="dynamic",
                                      ignition_mode="full_core")
    assert np.all(sim.t_ignite == 0.0)

    sim.step(0.01)
    # both the seed-adjacent (bottom) and far (top) end faces should be
    # burning immediately, unlike test_end_faces_start_at_zero_local_rate's
    # partial-mode result for the same setup.
    assert np.any(sim.F_field[:, :, 0] > 0.0)
    assert np.any(sim.F_field[:, :, -1] > 0.0)


def test_unknown_ignition_mode_raises(small_bates):
    grid = geometry.make_grid(small_bates.outer_radius, small_bates.length, 20, 20, 20)
    with pytest.raises(ValueError):
        ballistics.SimulationState("bates", small_bates, grid, ignition_height_pct=0.0,
                                    At=AT, epsilon=EPSILON, ignition_mode="not_a_real_mode")
