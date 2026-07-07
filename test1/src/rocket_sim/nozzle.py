"""Isentropic nozzle relations: area ratio, exit pressure, thrust coefficient."""

import math

from scipy.optimize import brentq


def area_ratio_from_mach(M, gamma):
    """Ae/At as a function of exit Mach number M (valid for M > 0)."""
    exponent = (gamma + 1.0) / (2.0 * (gamma - 1.0))
    return (1.0 / M) * ((2.0 / (gamma + 1.0)) * (1.0 + (gamma - 1.0) / 2.0 * M**2)) ** exponent


def exit_mach_from_area_ratio(epsilon, gamma):
    """Supersonic (M > 1) root of area_ratio_from_mach(M, gamma) == epsilon."""
    if epsilon <= 1.0:
        raise ValueError("epsilon (Ae/At) must be > 1 for a supersonic nozzle")

    def f(M):
        return area_ratio_from_mach(M, gamma) - epsilon

    lo = 1.0 + 1e-9
    hi = 25.0
    while f(hi) < 0.0 and hi < 1e5:
        hi *= 2.0
    return brentq(f, lo, hi, xtol=1e-10, rtol=1e-10)


def exit_pressure_ratio(epsilon, gamma):
    """Pe / Pc for the given area ratio (supersonic solution)."""
    M = exit_mach_from_area_ratio(epsilon, gamma)
    return (1.0 + (gamma - 1.0) / 2.0 * M**2) ** (-gamma / (gamma - 1.0))


def thrust_coefficient(pc, pe, p_amb, epsilon, gamma):
    """Standard rocket nozzle thrust coefficient Cf (Sutton, Rocket Propulsion
    Elements). pc must be > 0."""
    ratio = pe / pc
    term1 = (
        (2.0 * gamma**2 / (gamma - 1.0))
        * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (gamma - 1.0))
        * (1.0 - ratio ** ((gamma - 1.0) / gamma))
    )
    return math.sqrt(max(term1, 0.0)) + (pe - p_amb) / pc * epsilon


def thrust(pc, At, cf):
    return cf * pc * At
