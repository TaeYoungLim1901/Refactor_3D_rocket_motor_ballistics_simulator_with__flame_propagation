"""The openMotor reference goldens, and what they already prove.

`tools/openmotor_compare/gen_golden.py` drives a pinned openMotor clone to
produce `tests/golden/openmotor/*.csv`. Those CSVs are committed, so these
tests run on a machine that has never cloned openMotor -- which is the point of
a golden.

Phase 4 will compare `sim0d` against them. Until then they already pin one
thing worth pinning: openMotor's `regression` channel encodes its burn-rate
law and its tab-selection rule together, because

    reg[k] - reg[k-1] = dt * r(P[k-1]),   r(P) = a_tab(P) * P^n_tab(P)

with the tab chosen from the PREVIOUS step's pressure (MASTER_PLAN D2). If our
`propellant.py` transcription of the Nakka tables were off in any digit, or if
`Propellant.get_tab` picked a different tab on a boundary, this would show up
here immediately. It agrees to round-off.
"""

import csv
import json
from pathlib import Path

import pytest

from rocket_sim.propellant import c_star_ideal, get_propellant

GOLDEN_DIR = Path(__file__).parent / "golden" / "openmotor"
PINNED_COMMIT = (Path(__file__).parent.parent / "tools" / "openmotor_compare"
                 / "PINNED_COMMIT.txt")


def _manifest():
    with open(GOLDEN_DIR / "manifest.json", encoding="utf-8") as handle:
        return json.load(handle)


def _rows(case):
    with open(GOLDEN_DIR / f"{case}.csv", encoding="utf-8", newline="") as handle:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(handle)]


CASES = sorted(_manifest()["cases"])


def test_the_manifest_pins_the_commit_the_harness_cloned():
    assert _manifest()["openMotorCommit"] == PINNED_COMMIT.read_text().strip()


def test_all_ten_reference_motors_are_present():
    assert len(CASES) == 10
    assert set(CASES) == {path.stem for path in GOLDEN_DIR.glob("*.csv")}


@pytest.mark.parametrize("case", CASES)
def test_golden_is_a_uniform_timestep_history(case):
    manifest = _manifest()
    rows = _rows(case)
    timestep = manifest["config"]["timestep"]
    assert len(rows) == manifest["cases"][case]["samples"]
    assert rows[0]["time"] == 0.0
    for previous, current in zip(rows, rows[1:]):
        assert current["time"] - previous["time"] == pytest.approx(timestep, rel=1e-12)


@pytest.mark.parametrize("case", CASES)
def test_peak_pressure_stayed_inside_the_propellants_fitted_tabs(case):
    """A motor whose pressure never enters a tab is testing openMotor's
    nearest-tab extrapolation, not its burn-rate law. gen_golden.py sizes each
    throat to avoid that; this keeps it true."""
    assert _manifest()["cases"][case]["tabsVisited"]


def _pressure_from_kn(propellant, kn):
    """openMotor's Propellant.getPressureFromKn: solve

        Pc = (Kn rho_p a c*_ideal)^(1/(1-n))

    once per tab and keep the tab whose own pressure interval contains its own
    answer. No c* efficiency appears -- openMotor has no such concept.
    """
    nearest = None
    for tab in propellant.tabs:
        pressure = (kn * propellant.density * tab.a
                    * c_star_ideal(tab.k, tab.r_gas, tab.t)) ** (1.0 / (1.0 - tab.n))
        if tab.min_pressure < pressure < tab.max_pressure:
            return pressure
        error = min(abs(tab.min_pressure - pressure), abs(pressure - tab.max_pressure))
        if nearest is None or error < nearest[0]:
            nearest = (error, pressure)
    return nearest[1]


@pytest.mark.parametrize("case", CASES)
def test_our_c_star_reproduces_openmotors_pressure_closure(case):
    """The chamber closure is the one place R_UNIVERSAL shows up, and openMotor
    uses CODATA's 8314.462618. Carrying the truncated 8314.0 -- as this project
    did through Step 3.1, believing it matched openMotor -- left a systematic
    5.9e-5 error here (c* scales as sqrt(R), and the n=0.5245 tab amplifies
    that by 1/(1-n) = 2.10). With the right constant it is round-off."""
    manifest = _manifest()["cases"][case]
    propellant = get_propellant(manifest["propellant"])
    # Skip the first and last samples: Kn there is taken before ignition and
    # after the thrust cutoff, where openMotor's own channels disagree.
    for row in _rows(case)[1:-1]:
        assert _pressure_from_kn(propellant, row["kn"]) == pytest.approx(
            row["pressure"], rel=1e-12)


@pytest.mark.parametrize("case", CASES)
def test_our_burn_rate_law_reproduces_openmotors_regression(case):
    manifest = _manifest()["cases"][case]
    propellant = get_propellant(manifest["propellant"])
    timestep = _manifest()["config"]["timestep"]
    rows = _rows(case)

    compared = 0
    for grain in range(1, len(manifest["grains"]) + 1):
        column = f"regression_{grain}"
        for previous, current in zip(rows, rows[1:]):
            step = current[column] - previous[column]
            if step == 0.0:        # burned out; openMotor stops regressing the grain
                continue
            expected = timestep * propellant.burn_rate(previous["pressure"])
            assert step == pytest.approx(expected, rel=1e-12)
            compared += 1
    assert compared > 10
