"""Propellant burn rate law (Saint-Robert/Vieille), the single unit-conversion point.

a, n are given in mm/s per MPa^n; internal state is SI (Pa, m/s). This module
converts Pc [Pa] -> Pc [MPa] -> r [mm/s] -> r [m/s], and nowhere else.
"""

import numpy as np

from rocket_sim.constants import KNSB_A_MM_S_MPA, KNSB_N, PA_PER_MPA, M_PER_MM


def burn_rate_coefficient_si(a=KNSB_A_MM_S_MPA, n=KNSB_N):
    """Coefficient a' such that r[m/s] = a' * Pc[Pa]^n (the one place the
    mm/s-per-MPa^n spec units are folded into an SI-consistent coefficient)."""
    return a * M_PER_MM / (PA_PER_MPA**n)


def saint_robert_si(pc_pa, a_si, n):
    """The law itself, in SI: r[m/s] = a_si * Pc[Pa]^n. The single definition
    shared by the propellant tabs and the quasi-1D profile. Works elementwise
    for an ndarray pc_pa (the z-profile passes one); np.maximum (not the
    builtin max()) is required for that to not raise on array input."""
    return a_si * np.maximum(pc_pa, 0.0) ** n


def burn_rate_m_per_s(pc_pa, a=KNSB_A_MM_S_MPA, n=KNSB_N):
    """Burn rate in m/s from spec-unit coefficients (mm/s per MPa^n)."""
    return saint_robert_si(pc_pa, burn_rate_coefficient_si(a, n), n)
