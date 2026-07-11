"""The 0D (lumped-chamber) engines.

Two of them, sharing every line except the chamber closure, selected by
`rsim.engine`:

  * `"0d_qs"` -- openMotor's simulation, reimplemented. Quasi-steady.
  * `"0d_ode"` -- the transient chamber mass balance (`_TransientChamber`),
    which adds a startup transient, the igniter's mass source and a blowdown
    tail, and which deliberately does NOT reproduce openMotor at the plateau.

Everything below describes the quasi-steady engine unless it says otherwise.

There is no chamber ODE here and no free volume. Every step, the burning area
of each grain fixes Kn = A_b / A_t, Kn fixes the chamber pressure algebraically
(`propellant.pressure_from_kn`), and the pressure fixes the thrust. The grains
then regress at r(P) using the pressure from the PREVIOUS step -- an explicit
Euler march at a fixed timestep.

That last detail is the point. Parity with another simulator is not achieved by
sharing a formula; it is achieved by sharing the discretization. The semantics
below were transcribed from a pinned openMotor clone into
`docs/openmotor_notes.md` section 3, and this module implements that transcript:

  * regression uses the previous step's pressure, and the same scalar r for
    every grain (there is no per-grain pressure);
  * a grain stops regressing once its web falls to `burnout_web_thres`, and
    from then on contributes zero burning area -- but the run does not end;
  * the run ends when thrust falls below `burnout_thrust_thres` of its own peak;
  * the first sample has force = 0 by construction, whatever the pressure;
  * throat erosion and slag use the throat diameter from the previous step, and
    the new one is recorded after the force that did not use it.

Two DELIBERATE departures from the transcript, both reporting-only:

  1. openMotor's `mass` channel lags its `regression` channel by one step -- it
     records `rho * V(reg[k-1])` at sample k (verified against the goldens to
     eight digits). We record `rho * V(reg[k])`. Consequently our `massFlow` is
     the mass burned during step k rather than during step k-1, and `massFlux`
     inherits that. NONE of this touches Kn, pressure, force, regression or web,
     because the chamber closure never reads a mass. To compare mass channels
     against `tests/golden/openmotor/*.csv`, shift by one sample.
  2. No `machNumber` channel. openMotor solves a Newton iteration per grain per
     step for it and warns above `max_mach_number`; nothing else consumes it.

`c*` efficiency and the discharge coefficient are ours, not openMotor's: they
default to the motor document's values and a `.ric` import pins them to 1.0, so
"openMotor faithful reproduction" mode is exactly `cstar_eff = cd = 1`.
"""

import math
from dataclasses import dataclass, field

from rocket_sim import ballistics, nozzle
from rocket_sim.alerts import AlertKind, AlertLevel, SimAlert, has_errors
from rocket_sim.ext.twophase import effective_propellant
from rocket_sim.propellant import pressure_from_kn
from rocket_sim.regression2d import regression_for

SCALAR_CHANNELS = ("time", "kn", "pressure", "force", "exitPressure", "dThroat")
PER_GRAIN_CHANNELS = ("mass", "massFlow", "massFlux", "regression", "web")

# A motor that never drops below its thrust cutoff would otherwise spin forever.
# At openMotor's 0.03 s timestep this is a 30-minute burn.
MAX_STEPS = 60_000


@dataclass
class Sim0DResult:
    channels: dict = field(default_factory=dict)
    alerts: list = field(default_factory=list)
    success: bool = False

    @property
    def grain_count(self):
        return len(self.channels["mass"][0])

    def burn_time(self):
        return self.channels["time"][-1]

    def max_pressure(self):
        return max(self.channels["pressure"])

    def peak_mass_flux(self):
        return max(max(sample) for sample in self.channels["massFlux"])

    def propellant_mass(self):
        return sum(self.channels["mass"][0])

    def impulse(self):
        """Trapezoidal. openMotor sums right-hand rectangles; on a curve that
        starts and ends at zero thrust the two differ by less than a timestep's
        worth, and a parity comparison should apply one rule to both series."""
        total = 0.0
        time, force = self.channels["time"], self.channels["force"]
        for i in range(1, len(time)):
            total += 0.5 * (force[i] + force[i - 1]) * (time[i] - time[i - 1])
        return total


def to_csv(result):
    """The whole result as CSV text, full float64 repr. Per-grain channels get
    one column per grain, suffixed `_1`, `_2`, ... Phase 5.5 adds a unit-aware
    exporter for the GUI; this is the headless one, and it rounds nothing."""
    grains = result.grain_count
    header = list(SCALAR_CHANNELS)
    for channel in PER_GRAIN_CHANNELS:
        header += [f"{channel}_{i + 1}" for i in range(grains)]

    lines = [",".join(header)]
    for index in range(len(result.channels["time"])):
        row = [result.channels[c][index] for c in SCALAR_CHANNELS]
        for channel in PER_GRAIN_CHANNELS:
            row += list(result.channels[channel][index])
        lines.append(",".join(repr(float(value)) for value in row))
    return "\n".join(lines) + "\n"


def _exit_pressure(gamma, chamber_pressure, expansion_ratio, cache):
    """Pe for the nozzle's geometric expansion ratio. openMotor solves this from
    the UNERODED throat (`Nozzle.calcExpansion` ignores dThroat), even though the
    pressure-thrust term below uses the eroded throat area. Reproduced."""
    if chamber_pressure <= 0.0:
        return 0.0
    if gamma not in cache:
        cache[gamma] = nozzle.exit_pressure_ratio(expansion_ratio, gamma)
    return cache[gamma] * chamber_pressure


class _TransientChamber:
    """The lumped chamber of `engine="0d_ode"`: mass conservation over a gas
    volume that GROWS as the burning surface recedes.

        d(rho_c * Vc)/dt = m_gen + m_ig - m_out
        Pc = rho_c * R * T0            m_out = Cd * Pc * At / c*
        dVc/dt = m_gen / rho_p         (the solid the front vacated)

    Expanding the product gives the generation term Sutton writes:

        Vc * drho_c/dt = (rho_p - rho_c) * Ab * r  +  m_ig - m_out

    `propellant.pressure_from_kn` -- openMotor's closure, and therefore the
    quasi-steady engine's -- solves rho_p * Ab * r = m_out instead, dropping the
    `- rho_c`. That is the standard rho_p >> rho_c simplification. It is worth
    rho_c / rho_p ~ 1% of the mass source, and Pc ~ Kn^(1/(1-n)) amplifies it:

        dP/P = -(rho_c / rho_p) / (1 - n)

    On the reference BATES that is a peak Pc of -1.64% with KNSB (legacy),
    n = 0.32, and -2.66% with Nakka KNSB, n = 0.52. So the two 0D engines
    DISAGREE at the plateau, and must: `0d_qs` reproduces openMotor to round-off,
    `0d_ode` conserves mass. Neither number is a tolerance to be tuned away.
    Total impulse, meanwhile, moves by +0.05% -- both engines eject the loaded
    propellant exactly once, and Cf hardly notices 2.7% of pressure.
    docs/parity_report.md section 5 has the measurements.

    Integration is `ballistics.integrate_ballistics_step`, shared with the 3D
    engine. The 3D engine passes v_dot = 0 and is bit-identical to before.
    """

    def __init__(self, propellant, cstar_eff, cd, seed_pressure):
        self.propellant = propellant
        self.cstar_eff = cstar_eff
        self.cd = cd
        self.tab = None
        self.rho_c = 0.0
        self._adopt_tab(seed_pressure)
        self.rho_c = seed_pressure / (self.r_gas * self.t0)

    def _adopt_tab(self, pressure):
        """Adopt the tab covering `pressure` -- the PREVIOUS step's, as
        everywhere else in this module. Only (k, t, m) reach the chamber; when
        they change, c* changes with them and rho_c is re-anchored so Pc stays
        continuous across the switch (holding the density instead would step
        it). Mirrors ballistics.SimulationState._select_tab.
        """
        tab = self.propellant.get_tab(pressure)
        if tab is self.tab:
            return
        self.tab = tab
        thermo = (tab.k, tab.r_gas, tab.t)
        if thermo == getattr(self, "_thermo", None):
            return
        self._thermo = thermo
        self.r_gas, self.t0 = tab.r_gas, tab.t
        self.c_star = self.cstar_eff * tab.c_star_ideal
        if self.rho_c > 0.0:
            self.rho_c = pressure / (self.r_gas * self.t0)

    def advance(self, last_pressure, m_gen, m_ig, throat_area, free_volume, dt):
        """Integrate one fixed timestep and return the new Pc.

        `free_volume` is Vc at the START of the step; the grain source carries
        it to the end at v_dot = m_gen / rho_p. The igniter contributes mass
        without volume -- its charge sits outside the grain envelope -- so it is
        not part of v_dot.
        """
        self._adopt_tab(last_pressure)
        state = ballistics.integrate_ballistics_step(
            self.rho_c, m_gen + m_ig, 0.0, throat_area, free_volume, dt,
            mode="dynamic", c_star=self.c_star, r_gas=self.r_gas, t0=self.t0,
            cd=self.cd, v_dot=m_gen / self.propellant.density)
        self.rho_c = state.rho_c
        return state.pc


def _design_alerts_before(config, regressions):
    alerts = []
    aft_port = regressions[-1].port_area(0.0)
    if aft_port is not None:
        throat_area = config.nozzle.throat_area
        ratio = aft_port / throat_area
        if ratio < config.settings.min_port_throat:
            alerts.append(SimAlert(
                AlertLevel.WARNING, AlertKind.CONSTRAINT,
                f"initial port/throat ratio {ratio:.3f} is below the configured "
                f"minimum {config.settings.min_port_throat:.3f}", "nozzle"))
    return alerts


def _design_alerts_after(config, result):
    settings = config.settings
    alerts = []
    if result.peak_mass_flux() > settings.max_mass_flux:
        alerts.append(SimAlert(
            AlertLevel.WARNING, AlertKind.CONSTRAINT,
            f"peak mass flux {result.peak_mass_flux():.1f} kg/(m^2*s) exceeds the "
            f"configured limit {settings.max_mass_flux:.1f}", "motor"))
    if result.max_pressure() > settings.max_pressure:
        alerts.append(SimAlert(
            AlertLevel.WARNING, AlertKind.CONSTRAINT,
            f"peak chamber pressure {result.max_pressure() / 1e6:.2f} MPa exceeds "
            f"the configured limit {settings.max_pressure / 1e6:.2f} MPa", "motor"))

    below = sum(1 for pressure in result.channels["exitPressure"]
                if pressure < settings.amb_pressure * settings.sep_pressure_ratio)
    if below / len(result.channels["exitPressure"]) > settings.flow_separation_warn_percent:
        alerts.append(SimAlert(
            AlertLevel.WARNING, AlertKind.VALUE,
            "low exit pressure; nozzle flow may separate", "nozzle"))

    for pressure in result.channels["pressure"]:
        if pressure > 0.0 and not config.propellant.in_range(pressure):
            alerts.append(SimAlert(
                AlertLevel.WARNING, AlertKind.VALUE,
                "chamber pressure left the propellant's fitted pressure range; "
                "the burn rate there extrapolates the nearest tab", "propellant"))
            break
    return alerts


def run_0d(config):
    """Simulate `config` (a motor.MotorConfig) with one of the two 0D engines,
    chosen by `config.rsim.engine`: "0d_ode" integrates the transient chamber
    mass balance, anything else takes the quasi-steady closure.

    Returns a Sim0DResult. Geometry errors are reported through its `alerts`
    with `success = False`, never raised: a user typing a core wider than the
    grain deserves a message, not a traceback.
    """
    alerts = list(config.validate())
    if has_errors(alerts):
        return Sim0DResult(alerts=alerts, success=False)

    settings, nozzle_spec = config.settings, config.nozzle
    # Two-phase / grain-temperature corrections enter HERE, as a propellant
    # transformation -- identity (the same object) at the psi=0/sigma_p=0
    # defaults, so parity with the openMotor goldens is untouched by design.
    propellant = effective_propellant(config.propellant,
                                      config.rsim.grain_temp)
    density = propellant.density
    timestep = settings.timestep
    cstar_eff, discharge = config.rsim.cstar_eff, config.rsim.cd
    transient = config.rsim.engine == "0d_ode"

    regressions = [regression_for(grain.type, grain.to_params(),
                                  grain.inhibited_ends, settings.map_dim)
                   for grain in config.grains]
    alerts += _design_alerts_before(config, regressions)

    exit_area = math.pi / 4.0 * nozzle_spec.exit_diameter**2
    expansion_ratio = nozzle_spec.expansion_ratio
    ratio_cache = {}

    def throat_area(d_throat):
        return math.pi / 4.0 * (nozzle_spec.throat_diameter + d_throat) ** 2

    def burning_area(webs):
        """Grains past their web burnout contribute nothing (openMotor multiplies
        by int(isWebLeft)), but they do not end the run."""
        return sum(regression.burning_area(web)
                   for regression, web in zip(regressions, webs)
                   if regression.web_left(web) > settings.burnout_web_thres)

    # The casing bore each grain fills, plus whatever chamber lies beyond them.
    # Free volume is what the propellant has not claimed -- and since every
    # `mass` here is exactly rho_p * V(w), the mass channel measures it.
    chamber_volume = sum(math.pi * r.outer_radius**2 * r.length
                         for r in regressions) + config.rsim.vc_extra

    def free_volume(grain_masses):
        return chamber_volume - sum(grain_masses) / density

    channels = {name: [] for name in SCALAR_CHANNELS + PER_GRAIN_CHANNELS}
    webs = [0.0] * len(regressions)
    initial_masses = [r.volume(0.0) * density for r in regressions]

    kn = burning_area(webs) / throat_area(0.0)
    if transient:
        if free_volume(initial_masses) <= 0.0:
            alerts.append(SimAlert(
                AlertLevel.ERROR, AlertKind.GEOMETRY,
                "the transient chamber has no free volume to pressurize (an end "
                "burner filling its casing); give it ullage with rsim.vc_extra",
                "motor"))
            return Sim0DResult(alerts=alerts, success=False)
        # openMotor deleted `igniterPressure` from its motor config in 0.5.0,
        # where it had meant exactly this: the chamber pressure the igniter
        # establishes before the grain takes over. Without a seed, r(0) = 0 and
        # nothing would ever light. config.validate() already warns when it
        # falls outside the propellant's fitted range.
        chamber = _TransientChamber(propellant, cstar_eff, discharge,
                                    settings.igniter_pressure)
        igniter_burn_time = config.rsim.igniter_burn_time
        igniter_rate = (config.rsim.igniter_mass / igniter_burn_time
                        if config.rsim.igniter_mass > 0.0 and igniter_burn_time > 0.0
                        else 0.0)
        pressure = settings.igniter_pressure
    else:
        pressure = pressure_from_kn(propellant, kn, cstar_eff, discharge)

    channels["time"].append(0.0)
    channels["kn"].append(kn)
    channels["pressure"].append(pressure)
    channels["force"].append(0.0)              # openMotor seeds thrust at zero
    channels["exitPressure"].append(0.0)
    channels["dThroat"].append(0.0)
    channels["mass"].append(initial_masses)
    channels["massFlow"].append([0.0] * len(regressions))
    channels["massFlux"].append([0.0] * len(regressions))
    channels["regression"].append(list(webs))
    channels["web"].append([r.web_left(0.0) for r in regressions])

    burned_out = False
    for _ in range(MAX_STEPS):
        # openMotor's shouldContinueSim: with one sample there is nothing to
        # compare, so the first step always runs. Under "0d_ode" this is also
        # what ends the blowdown -- once every grain is past its web burnout the
        # loop keeps running with a zero source and the chamber decays.
        if len(channels["time"]) > 1 and (
                channels["force"][-1] <= settings.burnout_thrust_thres
                * max(channels["force"])):
            burned_out = True
            break

        last_time = channels["time"][-1]
        last_pressure = channels["pressure"][-1]
        previous_masses = channels["mass"][-1]
        step_regression = timestep * propellant.burn_rate(last_pressure)

        mass_flow = 0.0
        masses, flows, fluxes = [], [], []
        for index, regression in enumerate(regressions):
            web = webs[index]
            if regression.web_left(web) > settings.burnout_web_thres:
                fluxes.append(regression.peak_mass_flux(
                    mass_flow, timestep, web, step_regression, density))
                webs[index] = web + step_regression
                # Unlike openMotor we take the mass AFTER regressing, so
                # massFlow is the mass burned during THIS step (module docstring).
                mass = regression.volume(webs[index]) * density
                mass_flow += (previous_masses[index] - mass) / timestep
            else:
                fluxes.append(0.0)
                mass = regression.volume(web) * density
            masses.append(mass)
            flows.append(mass_flow)

        channels["regression"].append(list(webs))
        channels["web"].append([r.web_left(w) for r, w in zip(regressions, webs)])
        channels["mass"].append(masses)
        channels["massFlow"].append(flows)
        channels["massFlux"].append(fluxes)

        # The throat the previous step ended with -- erosion is recorded after
        # the force it did not act on.
        d_throat = channels["dThroat"][-1]
        eroded_throat_area = throat_area(d_throat)
        kn = burning_area(webs) / eroded_throat_area
        if transient:
            # `mass_flow` has closed over every grain, so it is rho_p * (swept
            # volume) / dt -- the mass the grains actually lost, not Ab * r. The
            # transient chamber never reads Ab; kn stays as a diagnostic.
            pressure = chamber.advance(
                last_pressure, mass_flow,
                igniter_rate if last_time < igniter_burn_time else 0.0,
                eroded_throat_area, free_volume(previous_masses), timestep)
        else:
            pressure = pressure_from_kn(propellant, kn, cstar_eff, discharge)
        channels["kn"].append(kn)
        channels["pressure"].append(pressure)

        gamma = propellant.get_tab(pressure).k
        exit_pressure = _exit_pressure(gamma, pressure, expansion_ratio, ratio_cache)
        channels["exitPressure"].append(exit_pressure)

        if pressure > 0.0:
            cf_ideal = nozzle.thrust_coefficient(
                pressure, exit_pressure, settings.amb_pressure,
                exit_area / eroded_throat_area, gamma)
            cf = nozzle.adjusted_cf(
                cf_ideal, nozzle_spec.throat_diameter + d_throat,
                nozzle_spec.throat_length, nozzle_spec.div_angle_deg,
                nozzle_spec.efficiency)
            force = max(cf * pressure * eroded_throat_area, 0.0)
        else:
            force = 0.0
        channels["force"].append(force)
        channels["time"].append(last_time + timestep)

        slag_rate = 0.0 if pressure == 0.0 else nozzle_spec.slag_coeff / pressure
        erosion_rate = pressure * nozzle_spec.erosion_coeff
        channels["dThroat"].append(
            d_throat + timestep * (2.0 * erosion_rate - 2.0 * slag_rate))

    result = Sim0DResult(channels=channels, alerts=alerts, success=True)
    if not burned_out:
        result.alerts.append(SimAlert(
            AlertLevel.ERROR, AlertKind.CONSTRAINT,
            f"thrust never fell below {settings.burnout_thrust_thres:.1%} of its "
            f"peak within {MAX_STEPS} steps", "motor"))
        result.success = False
        return result

    result.alerts += _design_alerts_after(config, result)
    return result
