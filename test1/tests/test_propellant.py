"""Tabbed propellant model: legacy equivalence, tab selection, c*."""

import math

import numpy as np
import pytest

from rocket_sim import ballistics
from rocket_sim.burn_rate import burn_rate_m_per_s
from rocket_sim.constants import GAMMA, R_GAS, T0_CHAMBER
from rocket_sim.propellant import (
    BUILTIN_PROPELLANTS, DEFAULT_PROPELLANT_NAME, LEGACY_KNSB_NAME, Propellant,
    PropellantTab, R_UNIVERSAL, c_star_ideal, get_propellant)


def test_legacy_propellant_reproduces_the_old_burn_rate_law():
    """The one identity that lets the pre-refactor goldens stay valid."""
    legacy = get_propellant(LEGACY_KNSB_NAME)
    tab = legacy.tabs[0]
    for pc in (1.0e5, 5.0e5, 1.0e6, 2.5e6, 5.0e6, 1.0e7):
        assert tab.burn_rate(pc) == pytest.approx(burn_rate_m_per_s(pc), rel=1e-12)
    assert legacy.density == 1841.0


def test_legacy_gas_constant_round_trips_to_within_one_ulp():
    """r_gas is derived from molar mass, so the legacy R=200 must survive the
    round trip or the legacy c* would shift. R_UNIVERSAL / (R_UNIVERSAL / 200)
    was exactly 200 back when R_UNIVERSAL was the (incorrect) 8314.0; with the
    real 8314.462618 it is one ulp high, which is 5 orders of magnitude below
    the goldens' tolerance."""
    tab = get_propellant(LEGACY_KNSB_NAME).tabs[0]
    assert tab.m == R_UNIVERSAL / R_GAS
    assert tab.r_gas == pytest.approx(R_GAS, rel=1e-15)
    assert tab.k == GAMMA and tab.t == T0_CHAMBER


def test_legacy_c_star_matches_the_ballistics_value():
    tab = get_propellant(LEGACY_KNSB_NAME).tabs[0]
    assert tab.c_star_ideal == c_star_ideal(GAMMA, R_GAS, T0_CHAMBER)
    # ballistics re-exports the same function object after the move.
    assert ballistics.c_star_ideal is c_star_ideal
    assert tab.c_star_ideal == pytest.approx(891.440, abs=1e-3)


def test_c_star_matches_openmotors_reciprocal_form():
    """openMotor writes 1/c* as ((k/(R T)) * (2/(k+1))^((k+1)/(k-1)))^0.5."""
    for k, r, t in ((1.1361, R_UNIVERSAL / 39.9, 1520.0),
                    (1.1308, R_UNIVERSAL / 42.39, 1625.0),
                    (1.13, 200.0, 1600.0)):
        denom = ((k / (r * t)) * (2.0 / (k + 1.0)) ** ((k + 1.0) / (k - 1.0))) ** 0.5
        assert c_star_ideal(k, r, t) == pytest.approx(1.0 / denom, rel=1e-14)


def test_nakka_knsb_is_the_default_and_carries_five_tabs():
    knsb = get_propellant(DEFAULT_PROPELLANT_NAME)
    assert knsb.density == 1750.0
    assert len(knsb.tabs) == 5
    # 885.127 under the old, incorrect R_UNIVERSAL = 8314.0.
    assert knsb.tabs[0].c_star_ideal == pytest.approx(885.152, abs=1e-3)
    # Every tab shares the thermochemistry; only (a, n) vary with pressure.
    assert {(t.k, t.t, t.m) for t in knsb.tabs} == {(1.1361, 1520.0, 39.9)}


def test_tab_selection_walks_the_pressure_bands():
    knsb = get_propellant(DEFAULT_PROPELLANT_NAME)
    for pc, index in ((2.0e5, 0), (1.0e6, 1), (2.0e6, 2), (5.0e6, 3), (9.0e6, 4)):
        assert knsb.get_tab(pc) is knsb.tabs[index]
        assert knsb.in_range(pc)


def test_pressure_on_a_shared_boundary_belongs_to_the_lower_tab():
    """openMotor compares strictly, so a boundary pressure is in no tab and
    falls back to the nearest -- a tie the earlier tab wins."""
    knsb = get_propellant(DEFAULT_PROPELLANT_NAME)
    boundary = knsb.tabs[0].max_pressure
    assert boundary == knsb.tabs[1].min_pressure
    assert not knsb.in_range(boundary)
    assert knsb.get_tab(boundary) is knsb.tabs[0]


def test_out_of_range_pressure_clamps_to_the_nearest_tab():
    knsb = get_propellant(DEFAULT_PROPELLANT_NAME)
    below, above = 1.0e4, 2.0e7
    assert not knsb.in_range(below) and not knsb.in_range(above)
    assert knsb.get_tab(below) is knsb.tabs[0]
    assert knsb.get_tab(above) is knsb.tabs[-1]


def test_negative_exponent_tab_is_usable_and_decreasing():
    """Nakka's KNSB tab 2 has n = -0.313: a real, locally-valid plateau fit.
    It must not be rejected, and r must fall with pressure inside the band."""
    tab = get_propellant(DEFAULT_PROPELLANT_NAME).tabs[1]
    assert tab.n < 0.0
    lo, hi = tab.min_pressure * 1.01, tab.max_pressure * 0.99
    assert tab.burn_rate(hi) < tab.burn_rate(lo)
    # ...and it still joins continuously enough to its neighbours to be sane.
    assert 1.0e-3 < tab.burn_rate(lo) < 2.0e-2


def test_burn_rate_is_elementwise_and_clamps_negative_pressure():
    tab = get_propellant(LEGACY_KNSB_NAME).tabs[0]
    profile = np.array([-1.0e5, 0.0, 1.0e6])
    rates = tab.burn_rate(profile)
    assert rates.shape == profile.shape
    assert rates[0] == 0.0 and rates[1] == 0.0
    assert rates[2] == pytest.approx(burn_rate_m_per_s(1.0e6), rel=1e-12)


def test_all_builtin_propellants_are_physically_sane():
    for name, prop in BUILTIN_PROPELLANTS.items():
        assert prop.density > 1000.0, name
        assert prop.tabs, name
        for tab in prop.tabs:
            assert tab.max_pressure > tab.min_pressure, name
            assert 1.0 < tab.k < 1.4, name
            assert 500.0 < tab.c_star_ideal < 1800.0, name
        # tabs must tile upward without gaps
        for lo, hi in zip(prop.tabs, prop.tabs[1:]):
            assert lo.max_pressure == hi.min_pressure, name


def test_malformed_tabs_are_rejected():
    with pytest.raises(ValueError, match="range must increase"):
        PropellantTab(1.0e6, 1.0e6, 1e-5, 0.3, 1.2, 1500.0, 40.0)
    with pytest.raises(ValueError, match="gamma > 1"):
        PropellantTab(0.0, 1.0e6, 1e-5, 0.3, 1.0, 1500.0, 40.0)
    with pytest.raises(ValueError, match="no tabs"):
        Propellant("empty", 1700.0, ())


def test_unknown_propellant_names_list_the_alternatives():
    with pytest.raises(KeyError, match="Nakka - KNSB"):
        get_propellant("KNSB")


def test_knsu_single_tab_matches_the_hand_computed_rate():
    """a = 1.0073115141607291e-4, n = 0.319 at 1 MPa."""
    tab = get_propellant("Nakka - KNSU").tabs[0]
    expected = 0.00010073115141607291 * 1.0e6**0.319
    assert tab.burn_rate(1.0e6) == pytest.approx(expected, rel=1e-15)
    assert math.isclose(tab.r_gas, R_UNIVERSAL / 41.98)
