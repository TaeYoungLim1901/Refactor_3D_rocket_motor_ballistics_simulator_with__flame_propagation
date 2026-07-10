"""Isentropic nozzle relations: area ratio, exit pressure, thrust coefficient."""

import math

from scipy.optimize import brentq

# Skin-friction loss on the thrust coefficient. openMotor's Nozzle.getSkinLosses
# returns this fixed constant ("people likely don't have a way to measure this
# themselves"), so it is not a tunable.
SKIN_LOSS = 0.99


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


def divergence_loss(div_angle_deg):
    """Cosine loss from a conical divergent section."""
    return (1.0 + math.cos(math.radians(div_angle_deg))) / 2.0


def throat_loss(throat_length, throat_diameter):
    """Loss from the throat's aspect ratio (RASAero, 'Departures from Ideal
    Performance'). openMotor clamps it at 0.95 past an aspect ratio of 0.45."""
    aspect = throat_length / throat_diameter
    return 0.95 if aspect > 0.45 else 0.99 - 0.0333 * aspect


def adjusted_cf(cf_ideal, throat_diameter, throat_length=0.0, div_angle_deg=0.0,
                efficiency=1.0):
    """openMotor's loss chain (Nozzle.getAdjustedThrustCoeff), shared by the 3D
    solver and the 0D engine so the two can never drift apart:

        Cf_adj = eta_div * eta_throat * eta_nozzle * (skin * Cf_ideal + (1 - skin))

    The additive `(1 - skin)` term restores the momentum fraction that wall
    friction does not touch. With the defaults (0 deg, zero throat length,
    eta = 1) this is 0.99 * Cf_ideal + 0.01, about 1.4% below ideal.

    Written to evaluate in exactly the order `ballistics.SimulationState.
    _update_thrust` used before it was factored out here; the 3D goldens are
    bit-identical across the move.
    """
    return (divergence_loss(div_angle_deg)
            * throat_loss(throat_length, throat_diameter)
            * efficiency
            * (SKIN_LOSS * cf_ideal + (1.0 - SKIN_LOSS)))


def thrust(pc, At, cf):
    return cf * pc * At
