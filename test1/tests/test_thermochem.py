"""ext/thermochem.py (Step 6.4b), headless.

The effective-M convention is the load-bearing idea: a generated tab must
make OUR closure reproduce CEA'S c* exactly (round trip pinned below), and
on KNSB it lands at 39.8 g/mol -- independently on top of openMotor's
effective 39.9, which is the external cross-check that the convention is
the right one. Live-CEA tests run for real; rocketcea is pinned in the venv
since the 6.4a spike.
"""

import pytest

from rocket_sim.ext import thermochem
from rocket_sim.propellant import R_UNIVERSAL, PropellantTab, c_star_ideal


def test_effective_m_round_trips_the_cstar():
    m_eff = thermochem.effective_molar_mass(1.127, 1594.9, 910.3)
    assert c_star_ideal(1.127, R_UNIVERSAL / m_eff, 1594.9) == \
        pytest.approx(910.3, rel=1e-12)


def test_the_shipped_references_load_and_cover_the_kn_family():
    for name, recipe in thermochem.RECIPES.items():
        points = thermochem.load_reference(name)
        assert len(points) >= 5
        pressures = [p.pc for p in points]
        assert min(pressures) <= 1.0e6 and max(pressures) >= 10.0e6
        for point in points:
            assert 1400.0 < point.t0 < 1900.0        # KN family flame temps
            assert 1.10 < point.gamma < 1.16
            assert 30.0 < point.m_eff < 50.0
            # the convention's invariant, for every shipped point
            assert c_star_ideal(point.gamma, R_UNIVERSAL / point.m_eff,
                                point.t0) == pytest.approx(point.cstar,
                                                           rel=1e-9)


def test_knsb_reference_matches_nakka_and_openmotor():
    points = thermochem.load_reference("KNSB (KNO3/sorbitol 65/35)")
    at_5mpa = min(points, key=lambda p: abs(p.pc - 5.0e6))
    assert at_5mpa.t0 == pytest.approx(1600.0, abs=30.0)     # Nakka ~1600 K
    assert at_5mpa.m_eff == pytest.approx(39.9, abs=1.0)     # openMotor 39.9


def test_live_cea_agrees_with_the_shipped_reference():
    """points_for takes the live path when rocketcea imports (it does in
    this venv); the same recipe must reproduce the baked file."""
    name = "KNSB (KNO3/sorbitol 65/35)"
    live = thermochem.points_for(name, [5.0e6])[0]
    baked = min(thermochem.load_reference(name), key=lambda p: abs(p.pc - 5e6))
    assert live.t0 == pytest.approx(baked.t0, rel=1e-6)
    assert live.m_eff == pytest.approx(baked.m_eff, rel=1e-6)


def test_interpolation_is_linear_and_clamped():
    points = [thermochem.ThermoPoint(2.0e6, 1500.0, 1.12, 40.0, 900.0),
              thermochem.ThermoPoint(4.0e6, 1600.0, 1.14, 42.0, 920.0)]
    mid = thermochem._interpolate(points, 3.0e6)
    assert (mid.t0, mid.gamma, mid.m_eff) == (1550.0, 1.13, 41.0)
    low = thermochem._interpolate(points, 1.0e6)
    assert low.t0 == 1500.0 and low.pc == 1.0e6              # clamped


def test_reference_files_round_trip(tmp_path):
    name = "KNSB (KNO3/sorbitol 65/35)"
    points = [thermochem.ThermoPoint(2.0e6, 1500.0, 1.12, 40.0, 900.0)]
    path = thermochem.save_reference(name, points, tmp_path / "x.json")
    assert thermochem.load_reference(name, path) == points


def test_tabs_from_points_keep_the_covering_tabs_ballistics():
    """k/T0/M from the points; (a, n) from whichever SOURCE tab covers each
    band's midpoint -- thermochemistry never invents a burn law."""
    source = (PropellantTab(0.0, 4.0e6, 1.0e-5, 0.30, 1.20, 1600.0, 40.0),
              PropellantTab(4.0e6, 12.0e6, 2.0e-5, 0.45, 1.21, 1610.0, 41.0))
    points = [thermochem.ThermoPoint(2.0e6, 1550.0, 1.125, 39.5, 905.0),
              thermochem.ThermoPoint(6.0e6, 1590.0, 1.127, 39.8, 910.0)]
    tabs = thermochem.tabs_from_points(points, [0.0, 4.0e6, 8.0e6], source)
    assert (tabs[0].a, tabs[0].n) == (1.0e-5, 0.30)   # low band <- tab 1
    assert (tabs[1].a, tabs[1].n) == (2.0e-5, 0.45)   # high band <- tab 2
    assert (tabs[0].k, tabs[0].t, tabs[0].m) == (1.125, 1550.0, 39.5)
    assert (tabs[1].min_pressure, tabs[1].max_pressure) == (4.0e6, 8.0e6)
    with pytest.raises(ValueError):
        thermochem.tabs_from_points(points, [0.0, 4.0e6], source)
    with pytest.raises(ValueError):
        thermochem.tabs_from_points(points, [0.0, 4.0e6, 8.0e6], ())
