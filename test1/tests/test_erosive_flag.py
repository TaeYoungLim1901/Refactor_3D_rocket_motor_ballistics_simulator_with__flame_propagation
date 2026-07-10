"""Erosive burning is opt-in.

Lenoir-Robillard's alpha and beta are propellant- and motor-specific fits, and
no published calibration for KNSB was found (constants.py says as much). The
placeholders in use raise peak Pc by 7% and shorten the burn by 13%, which is
a large, unearned claim -- and openMotor, the code we are chasing parity with,
models no erosive burning at all. So it is off unless asked for.
"""

import math

import numpy as np
import pytest

from rocket_sim import geometry
from rocket_sim.ballistics import SimulationState
from rocket_sim.burn_rate import saint_robert_si
from rocket_sim.grain_shapes import BatesGrainParams

_AT = math.pi / 4.0 * 0.00618**2


def _sim(**kwargs):
    params = BatesGrainParams(outer_radius=0.030, core_radius=0.010, length=0.100)
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, 1.5e-3)
    return SimulationState("bates", params, grid, 0.0, _AT, 6.0,
                           igniter_mass=3.0e-3, **kwargs)


def test_erosive_is_off_by_default():
    assert _sim().erosive_enabled is False


def test_off_gives_a_uniform_rate_at_the_lumped_pressure():
    sim = _sim()
    sim.step(0.05)
    expected = saint_robert_si(sim.p_profile[0], sim.a_si, sim.n)
    # r is uniform along z, and equals r(Pc) at the pressure the step started
    # from -- which is what p_profile records when the quasi-1D solve is off.
    assert np.ptp(sim.r_profile) == 0.0
    assert sim.r_profile[0] == pytest.approx(expected, rel=1e-12)
    assert np.all(sim.g_profile == 0.0)
    assert np.ptp(sim.p_profile) == 0.0


def test_on_produces_an_axial_structure():
    sim = _sim(erosive_enabled=True)
    for _ in range(8):
        sim.step(0.05)
    # Mass flux accumulates from the closed head end toward the nozzle. Read
    # the peak, not the last node: the aft end cap has burned away, so the
    # final z-slice is a full-bore port where G collapses again.
    assert sim.g_profile[0] == 0.0
    assert sim.g_profile.max() > 100.0
    # the augmentation is worth ~25% of the base rate at the worst station
    assert sim.r_profile.max() / sim.r_profile.min() > 1.05


def test_on_raises_pressure_and_shortens_the_burn():
    """The measured trade recorded in the commit for this step."""
    def run(**kw):
        sim = _sim(**kw)
        peak = 0.0
        while sim.t < 5.0 and sim.step(0.05):
            peak = max(peak, sim.pc)
        return peak, sim.t

    peak_off, t_off = run()
    peak_on, t_on = run(erosive_enabled=True)
    assert peak_on > peak_off
    assert t_on < t_off


def test_the_axial_pressure_gradient_is_negligible():
    """Switching the quasi-1D solve off also drops its axial pressure profile.
    That is defensible: the constant-density Bernoulli closure never resolves
    more than ~0.015 MPa of head-to-aft drop, against a plateau of 8 MPa, and
    keeping it while zeroing only the erosive term changes total impulse by
    0.03% (measured, Step 1.3)."""
    sim = _sim(erosive_enabled=True)
    worst = 0.0
    while sim.t < 3.0 and sim.step(0.05):
        worst = max(worst, float(np.ptp(sim.p_profile)))
    assert 0.0 < worst < 0.05e6
