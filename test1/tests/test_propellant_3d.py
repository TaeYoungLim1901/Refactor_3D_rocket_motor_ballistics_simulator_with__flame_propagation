"""The 3D solver drives its burn-rate law from a Propellant's pressure tab.

Runs on a deliberately coarse 2 mm grid: these assertions are about which
coefficients reach the solver, not about resolved geometry.
"""

import math

import numpy as np
import pytest

from rocket_sim import geometry
from rocket_sim.ballistics import SimulationState
from rocket_sim.grain_shapes import BatesGrainParams
from rocket_sim.propellant import (
    DEFAULT_PROPELLANT_NAME, LEGACY_KNSB_NAME, get_propellant)

_AT = math.pi / 4.0 * 0.00618**2
_STEPS = 6


def _sim(**kwargs):
    params = BatesGrainParams(outer_radius=0.030, core_radius=0.010, length=0.100)
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, 2.0e-3)
    return SimulationState("bates", params, grid, 0.0, _AT, 6.0,
                           igniter_mass=3.0e-3, **kwargs)


def _run(sim, steps=_STEPS):
    trace = []
    for _ in range(steps):
        if not sim.step(0.05):
            break
        trace.append((sim.pc, sim.thrust, sim.ab))
    return np.array(trace)


def test_default_is_the_legacy_propellant():
    sim = _sim()
    assert sim.propellant is get_propellant(LEGACY_KNSB_NAME)
    assert sim.rho_p == 1841.0
    assert (sim.gamma, sim.t0) == (1.13, 1600.0)
    # r_gas comes back as R_UNIVERSAL / (R_UNIVERSAL / 200): exactly 200 while
    # R_UNIVERSAL was the incorrect 8314.0, one ulp high with the real value.
    assert sim.r_gas == pytest.approx(200.0, rel=1e-15)


def test_passing_the_legacy_propellant_explicitly_is_bit_identical():
    """The invariant that keeps the committed 3D goldens valid."""
    implicit = _run(_sim())
    explicit = _run(_sim(propellant=get_propellant(LEGACY_KNSB_NAME)))
    np.testing.assert_array_equal(implicit, explicit)


def test_nakka_knsb_reaches_the_solver_and_moves_the_answer():
    legacy = _sim()
    nakka = _sim(propellant=get_propellant(DEFAULT_PROPELLANT_NAME), cstar_eff=1.0)
    assert nakka.rho_p == 1750.0
    assert nakka.t0 == 1520.0 and nakka.gamma == 1.1361
    # Different density, thermochemistry and burn-rate law: results must move.
    assert not np.allclose(_run(legacy)[:, 0], _run(nakka)[:, 0], rtol=1e-3)


def test_tab_follows_the_chamber_pressure():
    """Nakka's KNSB tabs partition the pressure axis; as Pc climbs off the
    0.5 MPa seed, the solver must pick up different (a, n)."""
    sim = _sim(propellant=get_propellant(DEFAULT_PROPELLANT_NAME))
    seen = {sim.tab}
    coefficients = {(sim.a_si, sim.n)}
    for _ in range(_STEPS):
        if not sim.step(0.05):
            break
        seen.add(sim.tab)
        coefficients.add((sim.a_si, sim.n))
    assert len(seen) > 1, "pressure never left the seed tab"
    assert len(coefficients) == len(seen)
    for tab in seen:
        assert tab in sim.propellant.tabs


def test_thermochemistry_is_constant_across_nakka_tabs_so_c_star_holds():
    """Only (a, n) vary with pressure for Nakka's fits, so c* must not jump
    mid-run -- the rho_c re-anchoring path stays dormant here."""
    sim = _sim(propellant=get_propellant(DEFAULT_PROPELLANT_NAME))
    c_star_0 = sim.c_star
    for _ in range(_STEPS):
        if not sim.step(0.05):
            break
        assert sim.c_star == c_star_0


def test_explicit_scalars_pin_against_the_tab():
    prop = get_propellant(DEFAULT_PROPELLANT_NAME)
    sim = _sim(propellant=prop, rho_p=1900.0, gamma=1.2, r_gas=250.0, t0=1800.0)
    assert (sim.rho_p, sim.gamma, sim.r_gas, sim.t0) == (1900.0, 1.2, 250.0, 1800.0)
    # ...but the burn-rate coefficients still come from the tab.
    assert sim.a_si == prop.get_tab(sim.pc).a
    sim.step(0.05)
    assert (sim.gamma, sim.r_gas, sim.t0) == (1.2, 250.0, 1800.0)


def test_a_zero_override_is_not_silently_ignored():
    """`x or default` would swallow a 0.0 override; `is None` must not."""
    with pytest.raises(ZeroDivisionError):
        _sim(propellant=get_propellant(DEFAULT_PROPELLANT_NAME), r_gas=0.0)
