"""Drive the pinned openMotor headlessly and write reference CSVs.

Phase 4's 0D engine is built against these goldens (MASTER_PLAN: "the harness
comes before the engine, because the goldens drive the TDD"). Nothing in
rocket_sim imports openMotor -- this script is the only bridge, and it runs
only when a human runs it.

    python tools/openmotor_compare/gen_golden.py

Writes tests/golden/openmotor/<case>.csv (one row per timestep, full float64
repr -- openMotor's own getCSV rounds to 5 places and is useless as a golden)
plus manifest.json, which records the pinned commit, the library versions, the
exact motor dict of every case, and summary statistics.

Run tools/openmotor_compare/clone.ps1 first; it pins the clone and installs the
mathlib shim without which `import motorlib` fails.

openMotor is GPLv3. It is invoked here as a separate reference implementation
and none of its code is copied into rocket_sim (MASTER_PLAN D8).
"""

import json
import platform
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLONE = HERE / "openMotor"
GOLDEN_DIR = HERE.parent.parent / "tests" / "golden" / "openmotor"

if not (CLONE / "motorlib").is_dir():
    raise SystemExit(f"no openMotor clone at {CLONE}; run clone.ps1 first")
sys.path.insert(0, str(CLONE))

import numpy  # noqa: E402
import scipy  # noqa: E402
import skfmm  # noqa: E402
from motorlib.motor import Motor  # noqa: E402
from uilib.defaults import DEFAULT_PREFERENCES, KNDX_PROPS, KNSB_PROPS  # noqa: E402

# openMotor's MotorConfig takes exactly these; anything omitted silently falls
# back to the property's MINIMUM, not to a sane default.
CONFIG = {key: DEFAULT_PREFERENCES["general"][key] for key in (
    "maxPressure", "maxMassFlux", "maxMachNumber", "minPortThroat",
    "flowSeparationWarnPercent", "burnoutWebThres", "burnoutThrustThres",
    "timestep", "ambPressure", "mapDim", "sepPressureRatio")}

SINGLE_VALUE = ["time", "kn", "pressure", "force", "volumeLoading",
                "exitPressure", "dThroat"]
PER_GRAIN = ["mass", "massFlow", "massFlux", "regression", "web", "machNumber"]

EXPANSION_RATIO = 2.45      # exit/throat diameter, i.e. area ratio 6.0


def _nozzle(throat):
    return {"throat": throat, "exit": round(throat * EXPANSION_RATIO, 8),
            "efficiency": 0.95, "divAngle": 12.0, "convAngle": 45.0,
            "throatLength": 0.0025, "slagCoeff": 0.0, "erosionCoeff": 0.0}


def _bates(core=0.02, length=0.1, inhibited="Neither", diameter=0.06):
    return {"type": "BATES",
            "properties": {"diameter": diameter, "length": length,
                           "coreDiameter": core, "inhibitedEnds": inhibited}}


# The ten reference motors of MASTER_PLAN Phase 3.1. Names are the CSV stems.
#
# Every throat is sized so the burn's peak chamber pressure lands inside the
# propellant's fitted tabs. That is not cosmetic: outside them openMotor falls
# back to the NEAREST tab and extrapolates, so an oversized-Kn motor would test
# the fallback rather than the burn-rate law, and `tabsVisited` in the manifest
# would come back empty. The throats below follow from At proportional to Ab at
# fixed Pc, anchored on bates_single (peak Kn 440 -> 7.23 MPa at 6.18 mm).
CASES = {
    # Analytic-geometry grains: Phase 4 targets 0.5% on these.
    "bates_single": (_nozzle(0.00618), KNSB_PROPS, [_bates()]),
    "bates_stack3": (_nozzle(0.01070), KNSB_PROPS, [_bates(), _bates(), _bates()]),
    "bates_inhibited_both": (_nozzle(0.00735), KNSB_PROPS, [_bates(inhibited="Both")]),
    "rodtube": (_nozzle(0.00809), KNSB_PROPS, [{
        "type": "Rod and Tube",
        "properties": {"diameter": 0.06, "length": 0.1, "coreDiameter": 0.04,
                       "rodDiameter": 0.02, "supportDiameter": 0.0,
                       "inhibitedEnds": "Neither"}}]),
    "endburner": (_nozzle(0.00286), KNSB_PROPS, [{
        "type": "End Burner",
        "properties": {"diameter": 0.06, "length": 0.1}}]),
    # A progressive BATES on KNDX, sized so the chamber pressure sweeps across
    # more than one of the five Nakka tabs during the burn.
    "bates_kndx_tab_crossing": (_nozzle(0.00776), KNDX_PROPS,
                                [_bates(core=0.03, length=0.14)]),

    # FMM (map) grains: Phase 4 targets 2% on these.
    "star_6pt": (_nozzle(0.00786), KNSB_PROPS, [{
        "type": "Star Grain",
        "properties": {"diameter": 0.06, "length": 0.1, "numPoints": 6,
                       "pointLength": 0.0175, "pointWidth": 0.008,
                       "inhibitedEnds": "Neither"}}]),
    "finocyl": (_nozzle(0.00748), KNSB_PROPS, [{
        "type": "Finocyl",
        "properties": {"diameter": 0.06, "length": 0.1, "coreDiameter": 0.018,
                       "numFins": 5, "finWidth": 0.003, "finLength": 0.008,
                       "invertedFins": False, "inhibitedEnds": "Neither"}}]),
    "moon": (_nozzle(0.00618), KNSB_PROPS, [{
        "type": "Moon Burner",
        "properties": {"diameter": 0.06, "length": 0.1, "coreDiameter": 0.02,
                       "coreOffset": 0.008, "inhibitedEnds": "Neither"}}]),
    "cslot": (_nozzle(0.00618), KNSB_PROPS, [{
        "type": "C Grain",
        "properties": {"diameter": 0.06, "length": 0.1, "slotWidth": 0.008,
                       "slotOffset": 0.0, "inhibitedEnds": "Neither"}}]),
}


def build(nozzle, propellant, grains):
    return Motor({"nozzle": dict(nozzle), "propellant": dict(propellant),
                  "grains": [dict(g) for g in grains], "config": dict(CONFIG)})


def write_csv(path, result, grain_count):
    header = list(SINGLE_VALUE)
    for channel in PER_GRAIN:
        header += [f"{channel}_{i + 1}" for i in range(grain_count)]

    rows = []
    for i in range(len(result.channels["time"].getData())):
        row = [result.channels[c].getPoint(i) for c in SINGLE_VALUE]
        for channel in PER_GRAIN:
            row += list(result.channels[channel].getPoint(i))
        rows.append(",".join(repr(float(v)) for v in row))

    path.write_text(",".join(header) + "\n" + "\n".join(rows) + "\n", encoding="utf-8")


def tabs_visited(propellant, pressures):
    """Which of the propellant's tabs the burn actually used -- the point of
    the KNDX case is that this is longer than one entry."""
    seen = []
    for pressure in pressures:
        for index, tab in enumerate(propellant["tabs"]):
            if tab["minPressure"] < pressure < tab["maxPressure"] and index not in seen:
                seen.append(index)
    return sorted(seen)


def main():
    GOLDEN_DIR.mkdir(parents=True, exist_ok=True)
    commit = subprocess.run(
        ["git", "-C", str(CLONE), "rev-parse", "HEAD"],
        capture_output=True, text=True, check=False).stdout.strip()
    pinned = (HERE / "PINNED_COMMIT.txt").read_text().strip()
    if commit and commit != pinned:
        raise SystemExit(f"clone is at {commit}, expected {pinned}")

    manifest = {
        "openMotorCommit": pinned,
        "openMotorBranch": "staging",
        "generatedBy": "tools/openmotor_compare/gen_golden.py",
        "mathlibShim": "shim/_find_perimeter_cy.py (transliterated .pyx; "
                       "no Cython/MSVC toolchain on this machine)",
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "scikit-fmm": skfmm.__version__,
        "config": CONFIG,
        "cases": {},
    }

    for name, (nozzle, propellant, grains) in CASES.items():
        motor = build(nozzle, propellant, grains)
        result = motor.runSimulation()
        errors = [a.description for a in result.alerts if a.level.name == "ERROR"]
        if not result.success:
            raise SystemExit(f"{name}: openMotor refused to simulate: {errors}")

        write_csv(GOLDEN_DIR / f"{name}.csv", result, len(grains))
        pressures = result.channels["pressure"].getData()
        manifest["cases"][name] = {
            "nozzle": nozzle,
            "propellant": propellant["name"],
            "grains": grains,
            "samples": len(pressures),
            "burnTime": result.getBurnTime(),
            "peakPressure": result.getMaxPressure(),
            "peakKn": result.getPeakKN(),
            "impulse": result.getImpulse(),
            "designation": result.getFullDesignation(),
            "propellantMass": result.getPropellantMass(),
            "tabsVisited": tabs_visited(propellant, pressures),
            "alerts": [f"{a.level.name}: {a.description}" for a in result.alerts],
        }
        print(f"{name:24s} {len(pressures):5d} samples  "
              f"t_b={result.getBurnTime():6.3f} s  "
              f"peak={result.getMaxPressure() / 1e6:6.3f} MPa  "
              f"I={result.getImpulse():8.2f} Ns  {result.getFullDesignation()}")

    (GOLDEN_DIR / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"\nwrote {len(CASES)} goldens + manifest.json to {GOLDEN_DIR}")


if __name__ == "__main__":
    main()
