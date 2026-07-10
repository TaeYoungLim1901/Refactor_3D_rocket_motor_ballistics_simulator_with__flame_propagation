"""The 0D engine against openMotor's own output.

`tests/golden/openmotor/*.csv` were produced by driving a pinned openMotor clone
(tools/openmotor_compare/gen_golden.py). Nothing here imports openMotor: the
goldens are committed, so this runs anywhere.

MASTER_PLAN 4.2 asks for 0.5% on peak pressure, 0.5% on impulse and one timestep
on burn time for the analytic-geometry grains. What we get is round-off --
because parity was pursued through the discretization, not just the formulas:
the same explicit Euler, the same previous-step pressure driving regression, the
same self-consistent tab selection in the chamber closure, the same
`force[0] = 0`, the same eroded-throat bookkeeping.

Map-geometry grains (star, finocyl, moon, C) are Phase 4.3 and are NOT compared
here. They cannot reach round-off and should not: our regression map seeds skfmm
from the exact port boundary where openMotor seeds a boolean pixel mask, so we
are deliberately more accurate near web = 0.
"""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from rocket_sim.motor import GrainSpec, MotorConfig, NozzleSpec
from rocket_sim.propellant import get_propellant
from rocket_sim.sim0d import run_0d, to_csv

GOLDEN_DIR = Path(__file__).parent / "golden" / "openmotor"

# openMotor grain type -> (our shape, property converter). Diameters to radii.
# Only the closed-form grains: the map grains are Phase 4.3.
_CONVERTERS = {
    "BATES": lambda p: ("bates", {
        "outer_radius": p["diameter"] / 2, "core_radius": p["coreDiameter"] / 2,
        "length": p["length"]}),
    "Rod and Tube": lambda p: ("rodtube", {
        "outer_radius": p["diameter"] / 2, "rod_radius": p["rodDiameter"] / 2,
        "core_radius": p["coreDiameter"] / 2, "length": p["length"]}),
    "End Burner": lambda p: ("endburner", {
        "outer_radius": p["diameter"] / 2, "length": p["length"]}),
}

ANALYTIC_CASES = ["bates_single", "bates_stack3", "bates_inhibited_both",
                  "bates_kndx_tab_crossing", "rodtube", "endburner"]


def _manifest():
    with open(GOLDEN_DIR / "manifest.json", encoding="utf-8") as handle:
        return json.load(handle)


def _golden(case):
    with open(GOLDEN_DIR / f"{case}.csv", encoding="utf-8", newline="") as handle:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(handle)]
    return {key: np.array([row[key] for row in rows]) for key in rows[0]}


def _motor(case):
    """Rebuild the manifest's motor as a MotorConfig, in openMotor-faithful mode:
    no c* efficiency and no discharge coefficient, because openMotor has neither.
    """
    entry = _manifest()["cases"][case]
    nozzle = entry["nozzle"]

    grains = []
    for grain in entry["grains"]:
        properties = grain["properties"]
        shape, converted = _CONVERTERS[grain["type"]](properties)
        grains.append(GrainSpec(shape, converted,
                                properties.get("inhibitedEnds", "Neither")))

    config = MotorConfig(
        grains=grains,
        propellant=get_propellant(entry["propellant"]),
        nozzle=NozzleSpec(
            throat_diameter=nozzle["throat"], exit_diameter=nozzle["exit"],
            throat_length=nozzle["throatLength"], div_angle_deg=nozzle["divAngle"],
            conv_angle_deg=nozzle["convAngle"], efficiency=nozzle["efficiency"],
            erosion_coeff=nozzle["erosionCoeff"], slag_coeff=nozzle["slagCoeff"]))
    config.rsim.engine = "0d_qs"
    config.rsim.cstar_eff = 1.0
    config.rsim.cd = 1.0
    return config


def _trapezoid(force, time):
    return float(np.trapezoid(force, time))


@pytest.mark.parametrize("case", ANALYTIC_CASES)
def test_the_burn_ends_on_the_same_sample(case):
    """Not 'within a timestep' -- the same count. A run that ends one step early
    has taken a different path through the thrust cutoff."""
    reference = _golden(case)
    result = run_0d(_motor(case))
    assert result.success
    assert len(result.channels["time"]) == len(reference["time"])
    assert result.burn_time() == pytest.approx(reference["time"][-1], rel=1e-12)


@pytest.mark.parametrize("case", ANALYTIC_CASES)
def test_pressure_and_thrust_match_openmotor_to_round_off(case):
    reference = _golden(case)
    result = run_0d(_motor(case))

    pressure = np.array(result.channels["pressure"])
    force = np.array(result.channels["force"])
    kn = np.array(result.channels["kn"])

    # Relative to peak, not to each sample: thrust legitimately passes through
    # zero at the first sample, where a pointwise relative error is undefined.
    assert np.max(np.abs(kn - reference["kn"])) / reference["kn"].max() < 1e-12
    assert np.max(np.abs(pressure - reference["pressure"])) / reference["pressure"].max() < 1e-12
    assert np.max(np.abs(force - reference["force"])) / reference["force"].max() < 1e-12


@pytest.mark.parametrize("case", ANALYTIC_CASES)
def test_impulse_matches(case):
    """Both sides integrated with the same rule, so this measures the curves,
    not the quadrature. (openMotor's own getImpulse sums right-hand rectangles.)
    """
    reference = _golden(case)
    result = run_0d(_motor(case))
    expected = _trapezoid(reference["force"], reference["time"])
    assert result.impulse() == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("case", ANALYTIC_CASES)
def test_regression_and_web_match(case):
    """These are what the chamber closure actually reads. `mass`, `massFlow` and
    `massFlux` are NOT compared: openMotor's mass channel lags its regression by
    one step and we record it un-lagged on purpose (sim0d module docstring)."""
    reference = _golden(case)
    result = run_0d(_motor(case))
    grains = result.grain_count
    for grain in range(grains):
        # `web` legitimately passes through zero at burnout, so it needs an
        # absolute floor alongside the relative tolerance.
        ours = np.array([sample[grain] for sample in result.channels["regression"]])
        assert ours == pytest.approx(reference[f"regression_{grain + 1}"],
                                     rel=1e-12, abs=1e-15)
        ours = np.array([sample[grain] for sample in result.channels["web"]])
        assert ours == pytest.approx(reference[f"web_{grain + 1}"],
                                     rel=1e-12, abs=1e-15)


def test_openmotors_mass_channel_lags_ours_by_exactly_one_sample():
    """Pins the documented departure. openMotor records rho*V(reg[k-1]) at
    sample k; we record rho*V(reg[k]). If openMotor ever fixes this, or if we
    ever drift, one of these two assertions breaks."""
    reference = _golden("bates_single")
    result = run_0d(_motor("bates_single"))
    ours = np.array([sample[0] for sample in result.channels["mass"]])
    theirs = reference["mass_1"]

    assert ours[0] == pytest.approx(theirs[0], rel=1e-12)          # both unburned
    assert ours[:-1] == pytest.approx(theirs[1:], rel=1e-12)       # shifted by one
    assert abs(ours[1] - theirs[1]) > 1e-4                         # genuinely different


def test_the_thrust_curve_starts_at_zero_whatever_the_pressure():
    result = run_0d(_motor("bates_single"))
    assert result.channels["force"][0] == 0.0
    assert result.channels["pressure"][0] > 1e6      # ...while Pc is already high
    assert result.channels["massFlow"][0] == [0.0]


def test_throat_erosion_opens_the_throat_and_drops_the_pressure():
    """dD/dt = 2*(erosion*Pc - slag/Pc). The goldens all run erosionCoeff = 0,
    so this is the one place the term is exercised."""
    baseline = run_0d(_motor("bates_single"))

    config = _motor("bates_single")
    config.nozzle.erosion_coeff = 1.0e-11        # m/(s*Pa)
    result = run_0d(config)
    assert result.success

    d_throat = result.channels["dThroat"]
    assert d_throat[0] == 0.0
    assert d_throat[-1] > 0.0
    # Never shrinks: with no slag coefficient the erosion term cannot be
    # negative, and the last sample can add exactly zero once Pc reaches zero.
    assert all(b >= a for a, b in zip(d_throat, d_throat[1:]))
    # A wider throat is a lower Kn is a lower chamber pressure.
    assert result.max_pressure() < baseline.max_pressure()


def test_a_grain_that_cannot_exist_is_reported_not_raised():
    config = _motor("bates_single")
    config.grains[0].properties["core_radius"] = 0.05      # wider than the grain
    result = run_0d(config)
    assert not result.success
    assert any(alert.level.value == "error" for alert in result.alerts)
    assert result.channels == {}


def test_csv_round_trips_every_channel_at_full_precision():
    result = run_0d(_motor("bates_stack3"))
    rows = list(csv.DictReader(to_csv(result).splitlines()))
    assert len(rows) == len(result.channels["time"])
    assert "massFlux_3" in rows[0] and "massFlux_4" not in rows[0]
    assert float(rows[5]["pressure"]) == result.channels["pressure"][5]
    assert float(rows[5]["mass_2"]) == result.channels["mass"][5][1]
