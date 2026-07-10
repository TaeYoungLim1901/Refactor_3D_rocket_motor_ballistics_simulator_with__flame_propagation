"""The transient 0D engine (`rsim.engine = "0d_ode"`), Step 4.4.

`0d_qs` reproduces openMotor to round-off. `0d_ode` deliberately does not, and
the whole point of this module is to pin *why*.

openMotor's closure -- and every Kn chart -- equates the propellant's mass
generation to the nozzle's outflow, `rho_p * Ab * r(Pc) = Cd * Pc * At / c*`.
The chamber's gas volume, however, GROWS as the surface recedes, and the gas
already inside expands into what the grain gave up. Conserving `rho_c * Vc`
rather than `rho_c` turns the source into Sutton's `(rho_p - rho_c) * Ab * r`.
That is worth `rho_c / rho_p ~ 1%` of the source, which `Pc ~ Kn^(1/(1-n))`
amplifies to `-(rho_c/rho_p)/(1-n)` on the plateau: -1.7% for KNSB (legacy),
n = 0.32, and -2.7% for Nakka KNSB, n = 0.52.

So there are two numbers a reader could mistake for a bug, and both are checked
below against a closed form rather than a tolerance:

  * the plateau is ~2% under the quasi-steady engine's, and
  * the total impulse is nevertheless the SAME to 0.04%, because both engines
    now eject exactly the propellant they contain -- the pressure moved, the
    mass did not.

`ballistics.chamber_pressure_ode_rhs` is shared with the 3D engine, which passes
`v_dot = 0` and is therefore bit-identical to before this step. See
`docs/parity_report.md` section 5.
"""

import math

import pytest

from rocket_sim import ballistics, grain_shapes
from rocket_sim.motor import GrainSpec, default_motor
from rocket_sim.propellant import get_propellant, pressure_from_kn
from rocket_sim.sim0d import PER_GRAIN_CHANNELS, SCALAR_CHANNELS, run_0d

THROAT_AREA = math.pi / 4.0 * 6.18e-3**2      # default_motor's nozzle, unereoded


def motor(engine="0d_ode", propellant="Nakka - KNSB", igniter_mass=0.0,
          timestep=None, vc_extra=0.0):
    config = default_motor()
    config.rsim.engine = engine
    config.rsim.igniter_mass = igniter_mass
    config.rsim.vc_extra = vc_extra
    config.propellant = get_propellant(propellant)
    if timestep is not None:
        config.settings.timestep = timestep
    return config


def plateau(result):
    """The sample where Ab peaks: dAb/dt = 0, so the chamber is at its fixed
    point and the closure can be read off directly."""
    kn = result.channels["kn"]
    return max(range(len(kn)), key=kn.__getitem__)


def closure_residuals(config, result, index):
    """(conservative, quasi-steady) mass-balance residuals at `index`, each
    normalized by the nozzle's outflow. Whichever closure the engine actually
    solved will read ~0."""
    channels = result.channels
    pressure = channels["pressure"][index]
    throat_area = math.pi / 4.0 * (6.18e-3 + channels["dThroat"][index]) ** 2
    burning_area = channels["kn"][index] * throat_area

    propellant = config.propellant
    tab = propellant.get_tab(pressure)
    c_star = config.rsim.cstar_eff * tab.c_star_ideal
    rho_c = pressure / (tab.r_gas * tab.t)
    m_out = config.rsim.cd * pressure * throat_area / c_star
    generated = burning_area * tab.burn_rate(pressure)
    return (((propellant.density - rho_c) * generated - m_out) / m_out,
            (propellant.density * generated - m_out) / m_out)


def gas_density_ratio(config, result, index):
    pressure = result.channels["pressure"][index]
    tab = config.propellant.get_tab(pressure)
    return pressure / (tab.r_gas * tab.t) / config.propellant.density


# --------------------------------------------------------------------------
# The shared rhs: the 3D engine must not have moved.
# --------------------------------------------------------------------------

def _rhs_before_step_4_4(t, y, m_gen_total, At, vc, c_star, r_gas, t0, cd):
    rho_c = max(y[0], 0.0)
    pc = rho_c * r_gas * t0
    m_out = ballistics.mass_flow_out(pc, At, c_star, cd)
    return [(m_gen_total - m_out) / vc]


@pytest.mark.parametrize("rho_c", [0.0, 1.0e-6, 3.2, 25.0, 400.0])
@pytest.mark.parametrize("m_gen", [0.0, 1.0e-9, 0.049, 12.5])
def test_v_dot_zero_is_bit_identical_to_the_form_it_replaced(rho_c, m_gen):
    """`v_dot` defaults to zero for the 3D engine, and `- rho_c*0.0` /
    `vc + 0.0*t` must not perturb a single bit. tests/test_3d_regression.py
    guards the same claim end to end; this one localizes it."""
    args = (m_gen, 3.0e-5, 1.4e-4, 869.65, 200.0, 1600.0, 1.0)
    for t in (0.0, 0.007, 0.05):
        old = _rhs_before_step_4_4(t, [rho_c], *args)
        new = ballistics.chamber_pressure_ode_rhs(t, [rho_c], *args)
        assert new[0] == old[0]


def test_the_expansion_term_moves_the_fixed_point_below_quasi_steady():
    """A pure-function statement of the whole step: at the quasi-steady pressure
    the chamber is in balance only if the gas it must supply to the vacated
    volume is ignored. Supply it, and the chamber is losing density there -- so
    its true fixed point is lower."""
    propellant = get_propellant("Nakka - KNSB")
    burning_area, vc = 0.0113, 1.0e-4
    quasi_steady = pressure_from_kn(propellant, burning_area / THROAT_AREA, 1.0, 1.0)
    tab = propellant.get_tab(quasi_steady)
    rate = tab.burn_rate(quasi_steady)
    m_gen = propellant.density * burning_area * rate
    rho_c = quasi_steady / (tab.r_gas * tab.t)
    args = (m_gen, THROAT_AREA, vc, tab.c_star_ideal, tab.r_gas, tab.t, 1.0)

    without = ballistics.chamber_pressure_ode_rhs(0.0, [rho_c], *args)[0]
    assert abs(without) / (m_gen / vc) < 1.0e-12          # pressure_from_kn's root

    with_term = ballistics.chamber_pressure_ode_rhs(
        0.0, [rho_c], *args, v_dot=burning_area * rate)[0]
    assert with_term < 0.0
    # ... and it is exactly the gas that filled the vacated volume.
    assert with_term == pytest.approx(-rho_c * burning_area * rate / vc, rel=1e-12)


# --------------------------------------------------------------------------
# The engine.
# --------------------------------------------------------------------------

def test_the_transient_engine_writes_the_same_channels_as_the_quasi_steady_one():
    result = run_0d(motor())
    assert result.success
    samples = len(result.channels["time"])
    for name in SCALAR_CHANNELS:
        assert len(result.channels[name]) == samples
    for name in PER_GRAIN_CHANNELS:
        assert all(len(row) == 1 for row in result.channels[name])
    assert result.channels["force"][0] == 0.0
    # The seed: openMotor's retired `igniterPressure`, restored to its meaning.
    assert result.channels["pressure"][0] == motor().settings.igniter_pressure


@pytest.mark.parametrize("timestep", [0.03, 0.0075])
@pytest.mark.parametrize("propellant", ["Nakka - KNSB", "KNSB (legacy)"])
def test_the_plateau_sits_on_the_conservative_fixed_point(propellant, timestep):
    """The decisive test. At the Ab peak, `(rho_p - rho_c) Ab r = Cd Pc At / c*`
    balances, and openMotor's `rho_p Ab r = Cd Pc At / c*` misses by exactly the
    density ratio it dropped.
    """
    config = motor(propellant=propellant, timestep=timestep)
    result = run_0d(config)
    index = plateau(result)
    conservative, quasi_steady = closure_residuals(config, result, index)

    assert quasi_steady == pytest.approx(gas_density_ratio(config, result, index), rel=0.1)
    assert abs(conservative) < 1.5e-3
    assert abs(quasi_steady) > 10.0 * abs(conservative)


@pytest.mark.parametrize("propellant", ["Nakka - KNSB", "KNSB (legacy)"])
def test_what_survives_of_that_residual_is_the_chambers_own_lag(propellant):
    """The conservative residual does NOT go to zero under refinement -- it
    bottoms out around 2.5e-4 -- and a reader who chases that to zero will break
    something. It is not a discretization error. Rearranging the ODE at any
    sample gives the residual identically, with tau the chamber's fill time:

        Vc * drho_c/dt = (rho_p - rho_c) Ab r - m_out
        residual = Vc*drho_c/dt / m_out = tau * (drho_c/dt) / rho_c
        tau = Vc c* / (Cd R T0 At)     ~ 14.3 ms here

    The chamber is a first-order lag chasing its own fixed point. At the Ab peak
    the fixed point is stationary but decelerating, so rho_c is still catching
    up: drho_c/dt != 0. Verified to 2% here, 0.5% at dt = 0.4 ms.
    """
    timestep = 0.001875
    config = motor(propellant=propellant, timestep=timestep)
    result = run_0d(config)
    channels = result.channels
    index = plateau(result)

    def density(sample):
        pressure = channels["pressure"][sample]
        tab = config.propellant.get_tab(pressure)
        return pressure / (tab.r_gas * tab.t)

    pressure = channels["pressure"][index]
    tab = config.propellant.get_tab(pressure)
    free_volume = (math.pi * 0.030**2 * 0.100
                   - sum(channels["mass"][index]) / config.propellant.density)
    tau = (free_volume * config.rsim.cstar_eff * tab.c_star_ideal
           / (config.rsim.cd * tab.r_gas * tab.t * THROAT_AREA))
    rho_dot = (density(index + 1) - density(index - 1)) / (2.0 * timestep)

    conservative, _ = closure_residuals(config, result, index)
    assert conservative == pytest.approx(tau * rho_dot / density(index), rel=0.05)


@pytest.mark.parametrize("propellant", ["Nakka - KNSB", "KNSB (legacy)"])
def test_the_plateau_falls_below_quasi_steady_by_minus_rho_ratio_over_one_minus_n(propellant):
    """Pc ~ Kn^(1/(1-n)) carries the 1% source deficit into the plateau."""
    config = motor(propellant=propellant)
    transient, steady = run_0d(config), run_0d(motor("0d_qs", propellant))
    index = plateau(transient)
    pressure = transient.channels["pressure"][index]
    reference = steady.channels["pressure"][plateau(steady)]

    n = config.propellant.get_tab(pressure).n
    predicted = (1.0 - gas_density_ratio(config, transient, index)) ** (1.0 / (1.0 - n))
    assert pressure / reference == pytest.approx(predicted, rel=5.0e-3)
    assert 0.01 < 1.0 - pressure / reference < 0.04


def test_same_impulse_as_quasi_steady_because_both_eject_the_grain_exactly_once():
    """The plateau moved 2.7%; the impulse did not move at all. Total impulse is
    (c* Cf / g0) times the mass ejected, both engines eject exactly the loaded
    propellant, and Cf barely notices 2.7% of pressure. A reader who sees the
    lower plateau and expects a lower impulse is reasoning about the wrong
    conserved quantity."""
    transient, steady = run_0d(motor()), run_0d(motor("0d_qs"))
    assert transient.impulse() == pytest.approx(steady.impulse(), rel=2.0e-3)
    assert transient.propellant_mass() == pytest.approx(steady.propellant_mass(), rel=1e-12)


def test_the_grain_burns_longer_at_the_lower_plateau():
    """r = a Pc^n with n > 0: a 2.7% softer chamber regresses the web slower."""
    def last_burning_time(result):
        channels = result.channels
        return channels["time"][max(i for i, kn in enumerate(channels["kn"]) if kn > 0.0)]

    transient, steady = run_0d(motor()), run_0d(motor("0d_qs"))
    assert last_burning_time(transient) > last_burning_time(steady)
    # ... and the run outlives the grain, which the quasi-steady engine cannot:
    # it has no chamber to empty.
    assert transient.burn_time() - last_burning_time(transient) > 2 * 0.03


def test_the_mass_ledger_closes_as_the_timestep_shrinks():
    """`d(rho_c Vc)/dt = m_gen - m_out` is exact for the continuum. The scheme
    freezes m_gen and v_dot across a step, so the ledger closes to O(dt^2) --
    and, decisively, TO ZERO. The 3D engine's does not: it ejects 0.773% more
    mass than its grain ever generated (tests/golden/baseline_3d_bates.csv),
    and no refinement removes that."""
    errors = [abs(_ledger_error(motor(timestep=dt))) for dt in (0.03, 0.0075, 0.001875)]
    assert errors[0] < 5.0e-3
    assert errors[1] < errors[0] / 4.0
    assert errors[2] < errors[1] / 4.0


def _ledger_error(config):
    """(gas ejected - gas supplied) / gas supplied, from the channels alone.

    Every `mass` sample is exactly rho_p * V(w), so the grain masses measure the
    free volume; m_out follows from the pressure and the eroded throat.
    """
    result = run_0d(config)
    channels = result.channels
    propellant = config.propellant
    chamber_volume = math.pi * 0.030**2 * 0.100 + config.rsim.vc_extra

    def gas_mass(index):
        pressure = channels["pressure"][index]
        if pressure <= 0.0:
            return 0.0
        tab = propellant.get_tab(pressure)
        volume = chamber_volume - sum(channels["mass"][index]) / propellant.density
        return pressure * volume / (tab.r_gas * tab.t)

    def out_rate(index):
        pressure = channels["pressure"][index]
        if pressure <= 0.0:
            return 0.0
        throat_area = math.pi / 4.0 * (6.18e-3 + channels["dThroat"][index]) ** 2
        c_star = config.rsim.cstar_eff * propellant.get_tab(pressure).c_star_ideal
        return config.rsim.cd * pressure * throat_area / c_star

    time = channels["time"]
    ejected = sum(0.5 * (out_rate(i) + out_rate(i - 1)) * (time[i] - time[i - 1])
                  for i in range(1, len(time)))
    burned = (sum(channels["mass"][0]) - sum(channels["mass"][-1])) / 1.0
    supplied = burned + config.rsim.igniter_mass + gas_mass(0) - gas_mass(len(time) - 1)
    return (ejected - supplied) / supplied


def test_peak_pressure_converges_under_timestep_refinement():
    peaks = [run_0d(motor(timestep=dt)).max_pressure() for dt in (0.03, 0.0075, 0.001875)]
    assert abs(peaks[1] - peaks[0]) < 1.0e-3 * peaks[0]
    assert abs(peaks[2] - peaks[1]) < abs(peaks[1] - peaks[0])


# --------------------------------------------------------------------------
# Startup, blowdown, and the two shapes that need care.
# --------------------------------------------------------------------------

def test_blowdown_takes_over_once_the_last_grain_is_past_its_web():
    """No separate blowdown branch: the loop keeps stepping with a zero source.

    Note the one-sample offset between the two channels. The step that consumes
    the last of the web still generates mass, but `kn` is measured from the webs
    AFTER regressing, so it already reads zero there -- exactly as openMotor's
    `int(isWebLeft)` gate does. Blowdown proper is everything after that sample.
    """
    result = run_0d(motor())
    channels = result.channels
    last_generating = max(i for i, flow in enumerate(channels["massFlow"]) if flow[0] > 0.0)
    assert channels["kn"][last_generating] == 0.0

    tail = range(last_generating + 1, len(channels["time"]))
    assert len(tail) >= 2
    for i in tail:
        assert channels["kn"][i] == 0.0
        assert channels["massFlow"][i] == [0.0]
    for i in range(last_generating, len(channels["time"])):
        assert channels["pressure"][i] < channels["pressure"][i - 1]

    # It ends by the same rule the quasi-steady engine ends by.
    assert channels["force"][-1] <= (motor().settings.burnout_thrust_thres
                                     * max(channels["force"]))


def test_the_igniter_pressurizes_the_startup_and_adds_its_own_mass():
    lit, unlit = run_0d(motor(igniter_mass=3.0e-3)), run_0d(motor(igniter_mass=0.0))
    assert lit.channels["pressure"][1] > unlit.channels["pressure"][1]
    # 3 g into a 440 g motor, and it all leaves through the nozzle.
    assert lit.impulse() / unlit.impulse() - 1.0 == pytest.approx(
        3.0e-3 / unlit.propellant_mass(), rel=0.25)


def test_zero_igniter_mass_is_arithmetically_identical_to_no_igniter():
    """The rate is m_ig/t_ig, so a zero charge must not depend on its burn time."""
    quick = motor(igniter_mass=0.0)
    quick.rsim.igniter_burn_time = 0.9
    assert run_0d(quick).channels["pressure"] == run_0d(motor(igniter_mass=0.0)).channels["pressure"]


def test_an_end_burner_with_no_ullage_is_reported_not_raised():
    """It fills its casing: Vc(0) = 0, and a chamber with no gas cannot be
    pressurized. The quasi-steady engine never notices -- it has no volume."""
    config = motor()
    config.grains = [GrainSpec.from_params(
        "endburner", grain_shapes.EndBurnerGrainParams(outer_radius=0.030, length=0.100))]
    result = run_0d(config)
    assert not result.success
    assert any("free volume" in str(alert) for alert in result.alerts)

    config.rsim.vc_extra = 1.0e-4
    revived = run_0d(config)
    assert revived.success
    assert revived.max_pressure() > config.settings.igniter_pressure
