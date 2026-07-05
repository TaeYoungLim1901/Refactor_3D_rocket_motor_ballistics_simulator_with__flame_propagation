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


def burn_rate_m_per_s(pc_pa, a=KNSB_A_MM_S_MPA, n=KNSB_N):
    """Burn rate r = a' * Pc[Pa]^n, returned in m/s. Works elementwise for
    either a scalar or an ndarray pc_pa (the quasi-1D z-profile calls this
    with an (nz,) array); np.maximum (not the builtin max()) is required for
    that to not raise on array input."""
    pc_pa = np.maximum(pc_pa, 0.0)
    return burn_rate_coefficient_si(a, n) * pc_pa**n
