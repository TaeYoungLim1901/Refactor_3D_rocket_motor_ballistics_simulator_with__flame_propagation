"""Two-phase flow correction + burn-rate temperature sensitivity (Step 6.2).

Equilibrium two-phase flow, transcribed from Nakka's technical notes
(richard nakka, "Two-Phase Flow Effects" / th_2phf): the exhaust carries a
condensed-phase mass fraction psi (K2CO3 for KN propellants) assumed in
velocity and thermal equilibrium with the gas. Consequences, from first
principles:

* only the gas contributes specific volume, so the MIXTURE gas constant is

      R' = (1 - psi) R_gas          (equivalently  M' = M / (1 - psi))

* the mixture heat capacities carry the solid's Cs at its mass fraction,

      gamma' = ((1-psi) Cp + psi Cs) / ((1-psi) Cv + psi Cs),
      Cp = gamma R / (gamma - 1),  Cv = R / (gamma - 1)

  (gamma' always lands in (1, gamma): Cp > Cv term for term);

* T0 and the ballistic law (a, n) are unchanged.

Grain temperature sensitivity is the standard exponential law

      a' = a * exp(sigma_p * (T_grain - T_ref))

Both are applied as a PROPELLANT TAB transformation, so every consumer of
the tab chain -- c*_ideal, the chamber closures, adjusted_cf, Isp -- follows
without touching any engine. The engines call `effective_propellant` once at
config intake; with the default psi = 0, sigma_p = 0 it returns the SAME
object, which is what makes bit-identity structural rather than numerical.

CAUTION (double counting): psi belongs on a propellant whose (k, t, m) are
GAS-PHASE properties. The built-in tabs are already equilibrium mixture
properties -- openMotor simulates the mixture -- so they keep psi = 0.
"""

import math

from rocket_sim.propellant import Propellant, PropellantTab


def mixture_gamma(k, r_gas, psi, cs):
    """gamma' of the gas + condensed mixture (see module docstring)."""
    cp = k * r_gas / (k - 1.0)
    cv = r_gas / (k - 1.0)
    return ((1.0 - psi) * cp + psi * cs) / ((1.0 - psi) * cv + psi * cs)


def effective_tab(tab, psi, cs, rate_factor=1.0):
    """One tab with the two-phase mixture properties and the temperature-
    scaled burn rate. min/max pressure, n and T0 are untouched."""
    return PropellantTab(
        min_pressure=tab.min_pressure, max_pressure=tab.max_pressure,
        a=tab.a * rate_factor, n=tab.n,
        k=mixture_gamma(tab.k, tab.r_gas, psi, cs),
        t=tab.t,
        m=tab.m / (1.0 - psi))


def effective_propellant(propellant, grain_temp=None):
    """The propellant the engines should actually burn.

    `grain_temp` is the soak temperature in K (None means T_ref). When both
    corrections are no-ops -- psi == 0 and a rate factor of exactly 1.0 --
    the ORIGINAL object is returned, so the default path is bit-identical by
    construction. The returned propellant has psi/cs/sigma_p zeroed: applying
    this function twice is the identity (a test pins it)."""
    temp = propellant.t_ref if grain_temp is None else grain_temp
    rate_factor = math.exp(propellant.sigma_p * (temp - propellant.t_ref))
    if propellant.psi == 0.0 and rate_factor == 1.0:
        return propellant
    return Propellant(
        name=propellant.name,
        density=propellant.density,
        tabs=tuple(effective_tab(tab, propellant.psi, propellant.cs,
                                 rate_factor)
                   for tab in propellant.tabs),
        psi=0.0, cs=0.0, sigma_p=0.0, t_ref=propellant.t_ref)
