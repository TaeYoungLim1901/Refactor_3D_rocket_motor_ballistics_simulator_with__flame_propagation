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

from rocket_sim.burn_rate import burn_rate_coefficient_si, saint_robert_si
from rocket_sim.constants import (
    GAMMA, KNSB_A_MM_S_MPA, KNSB_N, KNSB_RHO_P, R_GAS, T0_CHAMBER)

# openMotor's `motorlib.constants.gasConstant`, in J/(kmol*K), used as
# `gasConstant / molarMass` with the molar mass in g/mol. This is the CODATA
# value; an earlier reading of openMotor claimed it truncated to 8314.0, and
# that was simply wrong. The difference is worth 5.9e-5 of relative error in
# the Kn -> Pc closure, measured against tests/golden/openmotor/bates_single
# (docs/openmotor_notes.md, section 1) -- small, but systematic, and there is
# no reason to carry it.
R_UNIVERSAL = 8314.462618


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
        return saint_robert_si(pressure, self.a, self.n)

    def contains(self, pressure):
        """openMotor's strict comparison: the tab boundaries themselves belong
        to no tab, which is why get_tab falls back to the nearest one."""
        return self.min_pressure < pressure < self.max_pressure


@dataclass(frozen=True)
class Propellant:
    name: str
    density: float                      # kg/m^3
    tabs: tuple = field(default=())     # ordered by pressure
    # Two-phase / temperature-sensitivity data (Step 6.2). All defaults are
    # exact no-ops (ext/twophase.py returns the propellant object unchanged).
    # psi and cs describe the exhaust ONLY when the tabs' (k, t, m) are
    # gas-phase properties; the built-in tabs are already equilibrium MIXTURE
    # properties (that is what openMotor simulates), so they keep psi = 0 --
    # layering psi on mixture properties double-counts the condensed phase.
    psi: float = 0.0                    # condensed-phase mass fraction
    cs: float = 0.0                     # J/(kg K), condensed-phase spec. heat
    sigma_p: float = 0.0                # 1/K, burn-rate temp. sensitivity
    t_ref: float = 293.15               # K, reference grain temperature

    def __post_init__(self):
        if not self.tabs:
            raise ValueError(f"propellant {self.name!r} has no tabs")
        if self.density <= 0.0:
            raise ValueError(f"propellant {self.name!r} has non-positive density")
        if not 0.0 <= self.psi < 1.0:
            raise ValueError(f"propellant {self.name!r}: psi must be in [0, 1)")
        if self.cs < 0.0 or self.t_ref <= 0.0:
            raise ValueError(f"propellant {self.name!r}: cs must be >= 0 "
                             "and t_ref > 0")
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


def pressure_from_kn(propellant, kn, cstar_eff=1.0, cd=1.0):
    """Steady-state chamber pressure at a given Kn = A_b / A_t.

    Equating generation to nozzle outflow, rho_p A_b a P^n = C_d P A_t / (eta c*):

        P_c = (K_n rho_p a eta c*_ideal / C_d)^(1 / (1 - n))

    which is openMotor's `Propellant.getPressureFromKn` at eta = C_d = 1. Every
    tab is solved and the one whose own answer falls inside its own pressure
    interval wins -- a self-consistent choice, not a lookup on some other
    pressure. The lowest and highest tabs are open on their outer sides, so a
    motor running below or above the fitted range still gets an answer from the
    nearest fit rather than none. If floating-point error leaves no tab
    self-consistent, the one whose answer misses its own interval by the least
    is used.
    """
    if kn <= 0.0:
        return 0.0
    lowest = min(tab.min_pressure for tab in propellant.tabs)
    highest = max(tab.max_pressure for tab in propellant.tabs)

    nearest_error, nearest_pressure = math.inf, 0.0
    for tab in propellant.tabs:
        pressure = (kn * propellant.density * tab.a * cstar_eff * tab.c_star_ideal
                    / cd) ** (1.0 / (1.0 - tab.n))
        if tab.min_pressure == lowest and pressure < tab.max_pressure:
            return pressure
        if tab.max_pressure == highest and tab.min_pressure < pressure:
            return pressure
        if tab.min_pressure < pressure < tab.max_pressure:
            return pressure
        error = min(abs(tab.min_pressure - pressure), abs(pressure - tab.max_pressure))
        if error < nearest_error:
            nearest_error, nearest_pressure = error, pressure
    return nearest_pressure


def _nakka(name, density, ranges, k, t, m):
    """Nakka's piecewise curve fits share (k, t, m) across every tab; only
    (a, n) change with pressure."""
    return Propellant(name, density, tuple(
        PropellantTab(lo, hi, a, n, k, t, m) for lo, hi, a, n in ranges))


def _single(name, density, lo, hi, a, n, k, t, m):
    """One tab spanning the whole fitted pressure range (every MIT and RCS
    propellant openMotor ships)."""
    return Propellant(name, density, (PropellantTab(lo, hi, a, n, k, t, m),))


# Values transcribed verbatim from openMotor's uilib/defaults.py at the pinned
# commit (tools/openmotor_compare/PINNED_COMMIT.txt), which is data, not code
# -- see MASTER_PLAN D8. Read off the clone on disk rather than from the web:
# two independent web reads disagreed on the MIT densities and flame
# temperatures (Cherry Limeade 1670 vs 1680 kg/m^3, T0 2800 vs 3500 K), and
# the file itself settles it -- 1670 and 2800, the values its own 0.4.0-to-
# 0.5.0 migration writes.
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

# MIT's two sugar-free formulations. Their single tab stops at 1000 psi, not at
# the 1500 psi the RCS entries use.
_MIT = (
    _single("MIT - Cherry Limeade", 1670.0, 0.0, 6.895e+06,
            3.517054143255937e-05, 0.3273, k=1.21, t=2800.0, m=23.67),
    _single("MIT - Ocean Water", 1650.0, 0.0, 6.895e+06,
            1.467e-05, 0.382, k=1.25, t=2600.0, m=23.67),
)

# The fifteen RCS (Rocketry Club / commercial AP composite) propellants, each a
# single fit over 0 to 1500 psi. Their densities carry openMotor's full
# lb/in^3-to-SI conversion residue; kept digit for digit so a .ric written by
# either program compares equal.
_RCS = (
    _single("RCS - White Lightning", 1820.230130676801, 0.0, 10342500.0,
            5.710516747228669e-06, 0.45, k=1.243, t=2339.0, m=27.125),
    _single("RCS - Blue Thunder", 1625.0868456817973, 0.0, 10342500.0,
            6.994600946367753e-05, 0.321, k=1.235, t=2616.5, m=22.959),
    _single("RCS - Black Jack", 2085.95715705, 0.0, 10342500.0,
            0.00123560472, 0.05600000, k=1.247, t=1428.99, m=30.561),
    _single("RCS - Redline", 1729.99366130, 0.0, 10342500.0,
            0.00002969528, 0.366, k=1.225, t=2238.589, m=26.502),
    _single("RCS - Black Max", 2021.18619437, 0.0, 10342500.0,
            0.00001507051, 0.398, k=1.275, t=1462.331, m=27.627),
    _single("RCS - Warp 9", 1641.41798584, 0.0, 10342500.0,
            0.00024721816, 0.287, k=1.229, t=2780.64, m=23.669),
    _single("RCS - Mojave Green", 1807.77417632, 0.0, 10342500.0,
            0.00000813177, 0.462, k=1.209, t=2913.486, m=29.784),
    _single("RCS - Classic", 1646.95396556, 0.0, 10342500.0,
            0.00004444896, 0.323, k=1.225, t=2887.981, m=24.145),
    _single("RCS - Metalstorm", 1819.39973372, 0.0, 10342500.0,
            0.00000571052, 0.45, k=1.21, t=2558.168, m=29.153),
    _single("RCS - Metalstorm DM", 1697.88497895, 0.0, 10342500.0,
            0.00004643358, 0.334, k=1.257, t=1895.29, m=23.262),
    _single("RCS - Propellant X (K1103X)", 1746.60160045, 0.0, 10342500.0,
            0.00004614321, 0.358, k=1.177, t=3442.461, m=27.704),
    _single("RCS - Super Thunder", 1644.18597570, 0.0, 10342500.0,
            0.00027247858, 0.277, k=1.223, t=2737.657, m=23.767),
    _single("RCS - Slow White Lightning", 1815.80134690, 0.0, 10342500.0,
            0.00002147703, 0.346, k=1.245, t=2364.133, m=27.022),
    _single("RCS - New Blue Thunder", 1702.59056171, 0.0, 10342500.0,
            0.00001470602, 0.410, k=1.203, t=3184.414, m=26.005),
    # Same density, T0 and molar mass as Slow White Lightning -- openMotor
    # models the two as the same chemistry with a different burn-rate fit.
    _single("RCS - Slower White Lightning", 1815.80134690, 0.0, 10342500.0,
            0.00007994681, 0.244, k=1.245, t=2364.133, m=27.022),
)

# This project's original hardcoded KNSB, kept so every pre-refactor result
# stays reproducible. a is converted through the same helper the old scalar
# path used, and the molar mass is back-derived from R_GAS = 200 J/(kg*K).
# With R_UNIVERSAL = 8314.0 that division round-tripped exactly; with the true
# 8314.462618 it lands one ulp high (200.00000000000003), moving legacy
# c*_ideal by 7e-17 relative -- five orders of magnitude under the goldens'
# 1e-12 tolerance, and legacy is not the default propellant.
LEGACY_KNSB_NAME = "KNSB (legacy)"
_KNSB_LEGACY = Propellant(
    LEGACY_KNSB_NAME, KNSB_RHO_P,
    (PropellantTab(0.0, 20.0e6, burn_rate_coefficient_si(KNSB_A_MM_S_MPA, KNSB_N),
                   KNSB_N, GAMMA, T0_CHAMBER, R_UNIVERSAL / R_GAS),))

# openMotor's twenty, plus this project's legacy preset. Keyed by name, so the
# declaration order below is presentation-only (the GUI sorts).
BUILTIN_PROPELLANTS = {p.name: p for p in
                       (_KNSB, _KNDX, _KNSU) + _MIT + _RCS + (_KNSB_LEGACY,)}

DEFAULT_PROPELLANT_NAME = "Nakka - KNSB"


def get_propellant(name):
    try:
        return BUILTIN_PROPELLANTS[name]
    except KeyError:
        raise KeyError(
            f"unknown propellant {name!r}; available: "
            f"{', '.join(sorted(BUILTIN_PROPELLANTS))}") from None
