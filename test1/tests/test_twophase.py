"""ext/twophase.py (Step 6.2), headless.

The binding requirement: psi = 0, sigma_p = 0 is an EXACT no-op --
effective_propellant returns the very same object, so the golden suites
(which all run built-in propellants) pin bit-identity structurally. The
corrections themselves are checked against hand-evaluated mixture formulas
and for the physical directions: condensed mass lowers c*; a cold grain
burns slower.
"""

import math

import pytest

from rocket_sim.ext import twophase
from rocket_sim.motor import (
    default_motor, propellant_from_dict, propellant_to_dict)
from rocket_sim.propellant import (
    BUILTIN_PROPELLANTS, DEFAULT_PROPELLANT_NAME, Propellant, PropellantTab,
    R_UNIVERSAL)
from rocket_sim import sim0d

_TAB = PropellantTab(0.0, 15.0e6, 1.1e-5, 0.32, 1.20, 1600.0, 0.040)


def _prop(**kwargs):
    return Propellant(name="gasphase", density=1750.0, tabs=(_TAB,), **kwargs)


# -- identity (the golden guarantee) ----------------------------------------------

def test_defaults_return_the_same_object():
    prop = BUILTIN_PROPELLANTS[DEFAULT_PROPELLANT_NAME]
    assert twophase.effective_propellant(prop) is prop
    assert twophase.effective_propellant(prop, grain_temp=250.0) is prop


def test_sigma_at_reference_temperature_is_identity():
    prop = _prop(sigma_p=0.003)
    assert twophase.effective_propellant(prop, prop.t_ref) is prop
    assert twophase.effective_propellant(prop, None) is prop


def test_applying_twice_is_the_identity():
    prop = _prop(psi=0.44, cs=2000.0, sigma_p=0.003)
    once = twophase.effective_propellant(prop, 320.0)
    assert twophase.effective_propellant(once, 320.0) is once


# -- mixture formulas ---------------------------------------------------------------

def test_mixture_properties_match_the_hand_calculation():
    psi, cs = 0.5, 1000.0
    r = R_UNIVERSAL / _TAB.m
    cp = _TAB.k * r / (_TAB.k - 1.0)
    cv = r / (_TAB.k - 1.0)
    expected_gamma = (0.5 * cp + 0.5 * cs) / (0.5 * cv + 0.5 * cs)

    out = twophase.effective_tab(_TAB, psi, cs)
    assert out.k == pytest.approx(expected_gamma, rel=1e-14)
    assert out.m == pytest.approx(_TAB.m / 0.5, rel=1e-14)     # R' = (1-psi) R
    assert out.r_gas == pytest.approx((1.0 - psi) * r, rel=1e-14)
    assert (out.t, out.n, out.a) == (_TAB.t, _TAB.n, _TAB.a)
    assert (out.min_pressure, out.max_pressure) == (
        _TAB.min_pressure, _TAB.max_pressure)


def test_gamma_prime_sits_between_one_and_gamma():
    for psi in (0.1, 0.44, 0.9):
        k2 = twophase.mixture_gamma(_TAB.k, R_UNIVERSAL / _TAB.m, psi, 2000.0)
        assert 1.0 < k2 < _TAB.k


def test_cstar_falls_monotonically_with_condensed_fraction():
    css = [twophase.effective_tab(_TAB, psi, 2000.0).c_star_ideal
           for psi in (0.0, 0.2, 0.44, 0.6)]
    assert css[0] == _TAB.c_star_ideal
    assert all(a > b for a, b in zip(css, css[1:]))


def test_grain_temperature_scales_the_rate_exponentially():
    prop = _prop(sigma_p=0.003)
    hot = twophase.effective_propellant(prop, prop.t_ref + 50.0)
    cold = twophase.effective_propellant(prop, prop.t_ref - 50.0)
    assert hot.tabs[0].a == pytest.approx(_TAB.a * math.exp(0.15), rel=1e-14)
    assert cold.tabs[0].a == pytest.approx(_TAB.a * math.exp(-0.15), rel=1e-14)
    # thermochemistry untouched by sigma_p alone
    assert hot.tabs[0].k == _TAB.k and hot.tabs[0].m == _TAB.m


# -- serialization -------------------------------------------------------------------

def test_propellant_dict_round_trips_the_new_fields():
    prop = _prop(psi=0.44, cs=2000.0, sigma_p=0.003, t_ref=294.0)
    assert propellant_from_dict(propellant_to_dict(prop)) == prop


def test_a_pre_6_2_dict_loads_with_noop_defaults():
    data = propellant_to_dict(_prop())
    for key in ("psi", "cs", "sigmaP", "tRef"):
        del data[key]
    loaded = propellant_from_dict(data)
    assert (loaded.psi, loaded.cs, loaded.sigma_p, loaded.t_ref) == (
        0.0, 0.0, 0.0, 293.15)


def test_invalid_physics_fields_are_refused():
    with pytest.raises(ValueError):
        _prop(psi=1.0)
    with pytest.raises(ValueError):
        _prop(cs=-1.0)


# -- engine integration ----------------------------------------------------------------

def _run_default(engine="0d_qs", **prop_kwargs):
    config = default_motor()
    config.rsim.engine = engine
    if prop_kwargs:
        base = config.propellant
        config.propellant = Propellant(
            name=base.name, density=base.density, tabs=base.tabs,
            **prop_kwargs)
    result = sim0d.run_0d(config)
    assert result.success
    return result


def test_condensed_fraction_lowers_pressure_and_impulse():
    clean = _run_default()
    heavy = _run_default(psi=0.44, cs=2000.0)
    peak = max(clean.channels["pressure"])
    peak_2ph = max(heavy.channels["pressure"])
    assert peak_2ph < peak
    assert heavy.impulse() < clean.impulse()


def test_a_hot_grain_runs_faster_and_hotter():
    clean = _run_default()
    config = default_motor()
    config.rsim.engine = "0d_qs"
    base = config.propellant
    config.propellant = Propellant(name=base.name, density=base.density,
                                   tabs=base.tabs, sigma_p=0.0032)
    config.rsim.grain_temp = 293.15 + 40.0                  # 60 C soak
    hot = sim0d.run_0d(config)
    assert hot.success
    assert max(hot.channels["pressure"]) > max(clean.channels["pressure"])
    assert hot.burn_time() < clean.burn_time()
