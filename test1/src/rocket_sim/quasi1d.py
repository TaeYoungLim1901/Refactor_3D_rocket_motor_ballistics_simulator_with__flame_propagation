"""Quasi-1D axial mass-flux and pressure profile, with Lenoir-Robillard
erosive-burning augmentation of the local burn rate.

Distinct from ballistics.py's mode="quasi_steady" (a whole-chamber, Kn-based
algebraic Pc formula used only as an internal cross-validation check) --
this module computes a *spatial* (along z) profile, not a whole-chamber
scalar. ballistics.py's existing lumped mass-conservation ODE still governs
the slow overall chamber fill/tail-off transient (the physically-correct
"slow" timescale, and what the existing mass-conservation/pressure-curve
tests validate); this module distributes that instantaneous lumped state
along z into p(z)/G(z)/r(z) each macro step, quasi-steadily (the flow field
adjusts to the current burn geometry on an acoustic timescale that is
orders of magnitude faster than the burn-regression timescale, so treating
it as instantaneous/quasi-steady within a macro step is standard practice
for this class of internal-ballistics model, not a shortcut).

Axial convention (new -- the prior 0D model had no directional concept of
an axis): z=0 is the closed forward/head end (mass flux = 0 there); z=length
is the aft end where the nozzle is attached (the lumped chamber pressure is
anchored there, consistent with it driving the existing choked-throat
mass_flow_out formula in ballistics.py).
"""

import numpy as np

from rocket_sim.burn_rate import saint_robert_si
from rocket_sim.constants import LR_ALPHA, LR_BETA

_TINY = 1.0e-12


def _cumulative_mass_flux(pb_profile, area_profile, r_profile, rho_p, dz,
                          mdot_inlet=0.0):
    """G(z_k) = (mass flow strictly upstream of k) / A(z_k), marching from
    the head end to the aft end. Exclusive cumulative sum: station k's own
    local generation joins the flow seen by k+1 onward, not k itself.
    `mdot_inlet` (kg/s) is the flow already entering at z=0 -- zero for a
    single grain (closed head end, the historical boundary condition, and
    0.0 + cumsum is bit-identical to the form it replaced); a downstream
    grain in a stack receives the upstream grains' outflow here (Step 7.3,
    the plan's g_inlet chain)."""
    mdot_local = rho_p * r_profile * pb_profile * dz
    mdot_upstream = np.concatenate(
        ([mdot_inlet], mdot_inlet + np.cumsum(mdot_local)[:-1]))
    return np.where(area_profile > _TINY, mdot_upstream / np.maximum(area_profile, _TINY), 0.0)


def _pressure_profile_from_flux(g_profile, p_anchor, r_gas, t0):
    """Constant-reference-density Bernoulli-type closure: static pressure
    drops as the mass-flux-driven kinetic energy flux (G^2/rho) rises along
    the duct. Not a fully compressible isentropic Mach-number solve (that
    would need iterative root-finding near choking); this is a simpler,
    always-well-posed algebraic relation that still produces a genuine,
    monotonic head-to-aft pressure gradient. See docs/assumptions.md.
    Anchored so the AFT-end node (index -1, nozzle entrance) equals
    p_anchor, matching how the lumped chamber ODE's Pc already drives the
    existing choked-nozzle formula."""
    rho_ref = max(p_anchor / (r_gas * t0), _TINY)
    p_rel = -(g_profile**2) / rho_ref
    return p_anchor + (p_rel - p_rel[-1])


def _lenoir_robillard_erosive_term(g_profile, r0_profile, area_profile,
                                    pb_profile, rho_p, alpha, beta):
    l_char = np.where(pb_profile > _TINY, 4.0 * area_profile / np.maximum(pb_profile, _TINY), np.inf)
    g_safe = np.maximum(g_profile, _TINY)
    term = (
        alpha * g_profile**0.8 / np.maximum(l_char, _TINY) ** 0.2
        * np.exp(-beta * rho_p * r0_profile / g_safe)
    )
    return np.where(g_profile > _TINY, term, 0.0)


def compute_local_burn_rate_profile(pb_profile, area_profile, p_lumped, dz,
                                     rho_p, a_si, n, r_gas, t0,
                                     alpha=LR_ALPHA, beta=LR_BETA,
                                     mdot_inlet=0.0):
    """Given the current per-z-slice burning perimeter density pb_profile
    (m, already zeroed at not-yet-ignited/inhibited slices by the caller)
    and port area area_profile (m^2), plus the current lumped chamber
    pressure p_lumped (Pa, the aft/nozzle-entrance anchor), return
    (r_local, g_local, p_local), each an (nz,) ndarray:

      r_local: local burn rate (m/s) -- Saint-Robert base rate at the local
        pressure, plus Lenoir-Robillard erosive augmentation from the local
        mass flux.
      g_local: local axial mass flux (kg/m^2/s).
      p_local: local static pressure (Pa), head end highest, decreasing to
        p_lumped at the aft/nozzle end.

    Two explicit passes (no iterative/implicit solve): a provisional flux
    profile from the uniform (p_lumped-based) burn rate is used to resolve
    p_local, then the base rate is recomputed from that resolved p_local
    for the returned r_local/g_local -- this lets the base rate track the
    real axial pressure gradient without an implicit fixed-point loop.

    a_si, n, r_gas, t0 come from the caller's currently-selected propellant
    tab (SI: a_si in m/(s*Pa^n)), so a tabbed propellant's coefficients follow
    the chamber pressure from step to step.

    mdot_inlet (kg/s, Step 7.3): mass flow entering the head end from
    upstream grains in a stack. 0.0 -- the closed-head single-grain
    boundary condition -- is bit-identical to the pre-7.3 form.
    """
    r0_uniform = saint_robert_si(p_lumped, a_si, n)
    g_provisional = _cumulative_mass_flux(
        pb_profile, area_profile, np.full_like(pb_profile, r0_uniform), rho_p, dz,
        mdot_inlet)
    p_local = _pressure_profile_from_flux(g_provisional, p_lumped, r_gas, t0)

    r0_profile = saint_robert_si(p_local, a_si, n)
    g_local = _cumulative_mass_flux(pb_profile, area_profile, r0_profile, rho_p, dz,
                                    mdot_inlet)

    erosive_term = _lenoir_robillard_erosive_term(
        g_local, r0_profile, area_profile, pb_profile, rho_p, alpha, beta)
    r_local = r0_profile + erosive_term

    return r_local, g_local, p_local
