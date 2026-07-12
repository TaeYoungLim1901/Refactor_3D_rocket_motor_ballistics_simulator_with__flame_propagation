"""Thermochemistry tables for the propellant editor (Step 6.4b).

Where the numbers come from: NASA CEA via rocketcea (feasible on this
machine since the 6.4a spike -- cp314 wheel, KNSB validated against Nakka's
~1600 K). For each chamber pressure the recipe is equilibrated and one
"thermo point" recorded; the editor turns points into PropellantTab rows,
keeping the EMPIRICAL (a, n) of whatever tab previously covered that
pressure -- thermochemistry replaces k/T0/M, never the ballistic law
(MASTER_PLAN 6.4b).

THE EFFECTIVE-M CONVENTION (the trap 6.4a flagged): CEA's chamber MW and
gamma cannot be dropped into our tab schema raw -- our closure computes
c*_ideal from (gamma, R, T0) with a frozen-flow formula, while CEA's c* is
shifting-equilibrium chamber-to-throat. Feeding CEA's raw MW (35.4 for
KNSB) into our formula overstates c* by several percent. Instead we keep
CEA's (gamma, T0) and solve M so that OUR formula reproduces CEA'S c*:

    c*_ideal ~ sqrt(R) at fixed (gamma, T0)  =>
    M_eff = (c_star_ideal(gamma, R_u, T0) / c*_CEA)^2        [R_u: M = 1]

This is the same effective-M convention the built-in (openMotor) tabs
already use -- their KNSB M = 39.9 g/mol is an effective mixture value, not
gas chemistry. A generated tab therefore means: "our closure will deliver
CEA's equilibrium c* at this pressure", with psi = 0 (do NOT layer the
Step 6.2 two-phase correction on top; it is already inside M_eff).

Offline fallback: `tools/gen_thermochem.py` bakes each recipe's points into
src/rocket_sim/data/thermochem/*.json; `points_for` uses live CEA when
rocketcea imports and the reference file otherwise (PyInstaller onedir must
not bet on CEA's Fortran runtime -- decided at 8.1).

Recipe heats of formation (CRC standard values): KNO3(s) -494.6 kJ/mol;
D-sorbitol(s) -1353.7; D-glucose/dextrose(s) -1273.3; sucrose(s) -2226.1.
"""

import json
from dataclasses import dataclass
from pathlib import Path

from rocket_sim.propellant import R_UNIVERSAL, PropellantTab, c_star_ideal

_PSI_PA = 6894.757          # CEA speaks psia
_RANKINE = 5.0 / 9.0        # rocketcea get_Tcomb returns degrees Rankine

_KNO3_CARD = """
oxid KNO3(S)  K 1 N 1 O 3  wt%=100.
h,cal=-118220.  t(k)=298.15  rho=2.109
"""


@dataclass(frozen=True)
class Recipe:
    fuel_name: str
    fuel_card: str
    mr: float                   # oxidizer/fuel mass ratio
    reference: str              # data/thermochem/<reference>.json


RECIPES = {
    "KNSB (KNO3/sorbitol 65/35)": Recipe(
        "SORBITOL_S",
        "fuel C6H14O6(S)  C 6 H 14 O 6  wt%=100.\n"
        "h,cal=-323540.  t(k)=298.15  rho=1.489\n",
        65.0 / 35.0, "knsb"),
    "KNDX (KNO3/dextrose 65/35)": Recipe(
        "DEXTROSE_S",
        "fuel C6H12O6(S)  C 6 H 12 O 6  wt%=100.\n"
        "h,cal=-304325.  t(k)=298.15  rho=1.562\n",
        65.0 / 35.0, "kndx"),
    "KNSU (KNO3/sucrose 65/35)": Recipe(
        "SUCROSE_S",
        "fuel C12H22O11(S)  C 12 H 22 O 11  wt%=100.\n"
        "h,cal=-532050.  t(k)=298.15  rho=1.587\n",
        65.0 / 35.0, "knsu"),
}


@dataclass(frozen=True)
class ThermoPoint:
    pc: float                   # Pa
    t0: float                   # K, chamber (CEA equilibrium)
    gamma: float                # chamber gamma
    m_eff: float                # g/mol, effective (see module docstring)
    cstar: float                # m/s, CEA shifting-equilibrium c*


def effective_molar_mass(gamma, t0, cstar):
    """M such that our c_star_ideal(gamma, R_u/M, t0) equals the given c*.
    c* scales as sqrt(R) = sqrt(R_u/M), so the inversion is closed-form; the
    result is in g/mol because tab.r_gas divides R_UNIVERSAL by a g/mol M
    (R_u in J/(kmol K), M in kg/kmol). Cross-check: KNSB comes out at
    39.8 g/mol -- independently right on openMotor's effective 39.9."""
    return (c_star_ideal(gamma, R_UNIVERSAL, t0) / cstar) ** 2


def cea_points(recipe, pressures):
    """One ThermoPoint per chamber pressure [Pa], via live rocketcea."""
    from rocketcea.cea_obj import (       # noqa: PLC0415 -- optional runtime
        CEA_Obj, add_new_fuel, add_new_oxidizer)
    add_new_oxidizer("KNO3_S", _KNO3_CARD)
    add_new_fuel(recipe.fuel_name, recipe.fuel_card)
    cea = CEA_Obj(oxName="KNO3_S", fuelName=recipe.fuel_name)
    points = []
    for pc in pressures:
        psia = pc / _PSI_PA
        t0 = cea.get_Tcomb(Pc=psia, MR=recipe.mr) * _RANKINE
        _, gamma = cea.get_Chamber_MolWt_gamma(Pc=psia, MR=recipe.mr, eps=8.0)
        cstar = cea.get_Cstar(Pc=psia, MR=recipe.mr) * 0.3048
        points.append(ThermoPoint(
            pc=pc, t0=t0, gamma=gamma,
            m_eff=effective_molar_mass(gamma, t0, cstar), cstar=cstar))
    return points


def _data_dir():
    return Path(__file__).resolve().parents[1] / "data" / "thermochem"


def save_reference(recipe_name, points, path=None):
    recipe = RECIPES[recipe_name]
    path = path or _data_dir() / f"{recipe.reference}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    doc = {"type": "thermochem", "recipe": recipe_name,
           "points": [vars(p).copy() for p in points]}
    path.write_text(json.dumps(doc, indent=1), encoding="utf-8")
    return path


def load_reference(recipe_name, path=None):
    recipe = RECIPES[recipe_name]
    path = path or _data_dir() / f"{recipe.reference}.json"
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    if doc.get("type") != "thermochem":
        raise ValueError(f"{path} is not a thermochem table")
    return [ThermoPoint(**p) for p in doc["points"]]


def points_for(recipe_name, pressures):
    """Live CEA when available, else the shipped reference table
    interpolated at `pressures` (linear in Pc -- the curves are gentle;
    the reference spans 1..12 MPa)."""
    recipe = RECIPES[recipe_name]
    try:
        return cea_points(recipe, pressures)
    except ImportError:
        reference = load_reference(recipe_name)
        return [_interpolate(reference, pc) for pc in pressures]


def _interpolate(points, pc):
    pts = sorted(points, key=lambda p: p.pc)
    if pc <= pts[0].pc:
        return ThermoPoint(pc, pts[0].t0, pts[0].gamma, pts[0].m_eff,
                           pts[0].cstar)
    if pc >= pts[-1].pc:
        return ThermoPoint(pc, pts[-1].t0, pts[-1].gamma, pts[-1].m_eff,
                           pts[-1].cstar)
    for a, b in zip(pts, pts[1:]):
        if a.pc <= pc <= b.pc:
            f = (pc - a.pc) / (b.pc - a.pc)
            lerp = lambda x, y: x + f * (y - x)   # noqa: E731
            return ThermoPoint(pc, lerp(a.t0, b.t0), lerp(a.gamma, b.gamma),
                               lerp(a.m_eff, b.m_eff), lerp(a.cstar, b.cstar))
    raise AssertionError("unreachable")


def tabs_from_points(points, band_edges, source_tabs):
    """PropellantTab rows: thermochem (k, t, m) from `points` (one per
    band), the EMPIRICAL (a, n) from whichever source tab covers the band's
    midpoint. `band_edges` has len(points) + 1 ascending pressures."""
    if len(band_edges) != len(points) + 1:
        raise ValueError("need one pressure band per thermo point")
    source = sorted(source_tabs, key=lambda t: t.min_pressure)
    if not source:
        raise ValueError("the propellant needs at least one existing tab "
                         "to carry (a, n) from")
    tabs = []
    for point, lo, hi in zip(points, band_edges, band_edges[1:]):
        mid = 0.5 * (lo + hi)
        donor = min(source, key=lambda t: max(t.min_pressure - mid,
                                              mid - t.max_pressure, 0.0))
        tabs.append(PropellantTab(
            min_pressure=lo, max_pressure=hi, a=donor.a, n=donor.n,
            k=point.gamma, t=point.t0, m=point.m_eff))
    return tuple(tabs)
