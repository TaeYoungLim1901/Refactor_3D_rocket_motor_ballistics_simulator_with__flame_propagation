"""Propellant model: density plus pressure-ranged Saint-Robert coefficients.

Replaces the single hardcoded KNSB (a, n) pair in constants.py with
openMotor's tabbed model, so a propellant can carry a different (a, n, gamma,
T0, molar mass) on each pressure interval -- which is how Nakka's measured
sugar-propellant burn-rate curves are actually published.

Units are SI throughout, matching openMotor's .ric files:

    a   [m/(s*Pa^n)]   burn rate coefficient (NOT mm/s per MPa^n)
    n   [-]            pressure exponent
    k   [-]            ratio of specific heats, gamma
    t   [K]            adiabatic flame temperature, T0
    m   [g/mol]        exhaust molar mass

The specific gas constant follows from the molar mass, R = R_universal / M.
openMotor uses the truncated 8314 J/(kmol*K); we match it exactly so the two
codes agree on c* to the last bit (see docs/MASTER_PLAN.md, parity target).

Combustion/two-phase efficiencies are NOT part of a propellant here: c*
efficiency is a motor-level loss (rsim.losses.cstarEff), and the condensed-
phase properties arrive with Phase 6.2's propellantExtra block.
"""

import math
from dataclasses import dataclass, field

import numpy as np

from rocket_sim.burn_rate import burn_rate_coefficient_si
from rocket_sim.constants import (
    GAMMA, KNSB_A_MM_S_MPA, KNSB_N, KNSB_RHO_P, R_GAS, T0_CHAMBER)

# openMotor's `8314 / molarMass`. The CODATA value is 8314.462, but matching
# openMotor bit-for-bit matters more than the 6th significant figure of a
# quantity whose T0 is uncertain by tens of kelvin.
R_UNIVERSAL = 8314.0


def c_star_ideal(gamma, r_gas, t0):
    """Ideal characteristic velocity (openMotor propellant.py::getCStar):

        c*_ideal = sqrt(gamma R T0) / (gamma sqrt((2/(gamma+1))^((gamma+1)/(gamma-1))))

    Algebraically identical to openMotor's reciprocal form
    ((gamma/(R T0)) * (2/(gamma+1))^((gamma+1)/(gamma-1)))^-0.5.

    At gamma=1.13, R=200, T0=1600 (the legacy KNSB constants) this is
    891.440 m/s; the delivered value is eta_c* times this, and
    KNSB_CSTAR_EFF = 0.976 reproduces the historical KNSB_CSTAR = 870 m/s.
    """
    return math.sqrt(gamma * r_gas * t0) / (
        gamma * math.sqrt((2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (gamma - 1.0))))


@dataclass(frozen=True)
class PropellantTab:
    """Combustion properties valid over [min_pressure, max_pressure] Pa."""
    min_pressure: float
    max_pressure: float
    a: float
    n: float
    k: float
    t: float
    m: float

    def __post_init__(self):
        if self.max_pressure <= self.min_pressure:
            raise ValueError(
                f"tab pressure range must increase: "
                f"[{self.min_pressure}, {self.max_pressure}]")
        if self.m <= 0.0 or self.t <= 0.0 or self.k <= 1.0:
            raise ValueError("molar mass and T0 must be > 0, gamma > 1")

    @property
    def r_gas(self):
        """Specific gas constant of the exhaust, J/(kg*K)."""
        return R_UNIVERSAL / self.m

    @property
    def c_star_ideal(self):
        return c_star_ideal(self.k, self.r_gas, self.t)

    def burn_rate(self, pressure):
        """r = a * Pc^n, m/s. Elementwise for an ndarray pressure (the
        quasi-1D z-profile passes one); negative pressure clamps to zero."""
        return self.a * np.maximum(pressure, 0.0) ** self.n

    def contains(self, pressure):
        """openMotor's strict comparison: the tab boundaries themselves belong
        to no tab, which is why get_tab falls back to the nearest one."""
        return self.min_pressure < pressure < self.max_pressure


@dataclass(frozen=True)
class Propellant:
    name: str
    density: float                      # kg/m^3
    tabs: tuple = field(default=())     # ordered by pressure

    def __post_init__(self):
        if not self.tabs:
            raise ValueError(f"propellant {self.name!r} has no tabs")
        if self.density <= 0.0:
            raise ValueError(f"propellant {self.name!r} has non-positive density")
        object.__setattr__(self, "tabs", tuple(self.tabs))

    def get_tab(self, pressure):
        """The tab covering `pressure`, or -- outside every tab -- the nearest
        one by pressure distance, mirroring openMotor's behavior of clamping to
        the closest fit rather than refusing to simulate. Use
        `in_range(pressure)` to raise the accompanying warning.

        With adjacent tabs sharing a boundary, a pressure exactly on that
        boundary is in neither and both are zero distance away; the earlier
        (lower-pressure) tab wins.
        """
        for tab in self.tabs:
            if tab.contains(pressure):
                return tab
        return min(self.tabs, key=lambda tab: max(
            tab.min_pressure - pressure, pressure - tab.max_pressure, 0.0))

    def in_range(self, pressure):
        """False when `pressure` sits outside every tab's interval, i.e. the
        burn rate is an extrapolation of the nearest fit."""
        return any(tab.contains(pressure) for tab in self.tabs)

    def burn_rate(self, pressure):
        """Scalar r(Pc) with the tab chosen from that same pressure. The 3D
        solver instead selects a tab once per macro step and reuses its
        coefficients across the z-profile."""
        return self.get_tab(pressure).burn_rate(pressure)


def _nakka(name, density, ranges, k, t, m):
    """Nakka's piecewise curve fits share (k, t, m) across every tab; only
    (a, n) change with pressure."""
    return Propellant(name, density, tuple(
        PropellantTab(lo, hi, a, n, k, t, m) for lo, hi, a, n in ranges))


# Values transcribed verbatim from openMotor's uilib/defaults.py (branch
# staging), which is data, not code -- see MASTER_PLAN D8. The remaining
# openMotor propellants (MIT, RCS) land in Phase 3, read straight off the
# pinned clone: two independent web reads of the file disagreed on their
# densities and flame temperatures, and guessed propellant data is worse than
# absent propellant data.
#
# Note the middle Nakka tabs carry negative or implausibly large (a, n): they
# are local fits to a measured plateau, meaningful ONLY inside their own
# pressure band. Never extrapolate a tab.
_KNSB = _nakka(
    "Nakka - KNSB", 1750.0,
    [(103425.0, 806715.0, 1.9253259619746373e-06, 0.625),
     (806715.0, 1503110.0, 0.6656608561590813, -0.313),
     (1503110.0, 3792250.0, 0.009528121181782798, -0.0145),
     (3792250.0, 7032900.0, 2.709667768835332e-06, 0.5245),
     (7032900.0, 10673460.0, 0.00417677261069904, 0.059)],
    k=1.1361, t=1520.0, m=39.9)

_KNDX = _nakka(
    "Nakka - KNDX", 1785.0,
    [(103425.0, 779135.0, 1.7096289148678155e-06, 0.619),
     (779135.0, 2571835.0, 0.008553459092346196, -0.009),
     (2571835.0, 5929700.0, 2.90330733578913e-07, 0.688),
     (5929700.0, 8501535.0, 0.1330457207587796, -0.148),
     (8501535.0, 11204375.0, 1.0537671694797537e-05, 0.444)],
    k=1.1308, t=1625.0, m=42.39)

_KNSU = _nakka(
    "Nakka - KNSU", 1800.0,
    [(0.0, 10342500.0, 0.00010073115141607291, 0.319)],
    k=1.133, t=1720.0, m=41.98)

# This project's original hardcoded KNSB, kept so every pre-refactor result
# stays reproducible. a is converted through the same helper the old scalar
# path used, and the molar mass is back-derived from R_GAS = 200 J/(kg*K)
# (which round-trips exactly in IEEE-754), so c*_ideal is unchanged.
LEGACY_KNSB_NAME = "KNSB (legacy)"
_KNSB_LEGACY = Propellant(
    LEGACY_KNSB_NAME, KNSB_RHO_P,
    (PropellantTab(0.0, 20.0e6, burn_rate_coefficient_si(KNSB_A_MM_S_MPA, KNSB_N),
                   KNSB_N, GAMMA, T0_CHAMBER, R_UNIVERSAL / R_GAS),))

BUILTIN_PROPELLANTS = {p.name: p for p in (_KNSB, _KNDX, _KNSU, _KNSB_LEGACY)}

DEFAULT_PROPELLANT_NAME = "Nakka - KNSB"


def get_propellant(name):
    try:
        return BUILTIN_PROPELLANTS[name]
    except KeyError:
        raise KeyError(
            f"unknown propellant {name!r}; available: "
            f"{', '.join(sorted(BUILTIN_PROPELLANTS))}") from None
