"""Regression: a flame seeded on an end cap of a mask port gives ~zero
INITIAL burning area (that slice carries no measurable phi=0 surface yet),
which must NOT be read as instant burnout -- the flame spreads and the motor
lights. Guarded by SimulationState._burn_started.
"""

import numpy as np
import pytest

from rocket_sim import geometry
from rocket_sim.ballistics import SimulationState
from rocket_sim.grain_shapes import CGrainParams, DGrainParams, BatesGrainParams


# These motors are nozzle-limited (At = 30 mm^2) and never pressurize far, so
# they burn slowly: the D-grain reaches burnout at t = 5.35 s. The cut-off only
# exists to stop a runaway test, not to assert a burn time.
_MAX_TIME = 8.0


def _run(shape, params, pct):
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length, 1.0e-3)
    sim = SimulationState(shape, params, grid, pct, 30e-6, 6.0,
                          ignition_mode="partial", igniter_mass=3e-3)
    peak = 0.0
    n = 0
    while True:
        active = sim.step(0.05)
        peak = max(peak, sim.pc)
        n += 1
        if not active or sim.t >= _MAX_TIME:
            break
    return n, peak, sim._burned_out


# These assert that the motor LIGHTS -- that a degenerate initial burning area
# is not mistaken for burnout. They are not pressure regressions. The bar was
# 3 MPa while the Ab-integral mass source over-fed the chamber (the D-grain's
# balance ratio was 1.22); with a conservative source it peaks at 2.66 MPa.
_MIN_PEAK_PC = 2.0e6


@pytest.mark.parametrize("shape,params", [
    ("cgrain", CGrainParams(0.030, 0.008, 0.0, 0.100)),
    ("dgrain", DGrainParams(0.030, 0.015, 0.100)),
])
def test_end_cap_seed_still_lights(shape, params):
    # seeding exactly on the bottom cap (0%) used to burn out on step 1
    n, peak, burned = _run(shape, params, 0.0)
    assert n > 20, (shape, "died early", n)
    assert peak > _MIN_PEAK_PC, (shape, "never pressurized", peak / 1e6)
    assert burned, (shape, "should reach real burnout at the end")


def test_burn_started_guard_does_not_change_normal_grains():
    # BATES has a real initial burning area, so _burn_started is True from
    # step 1 and the burnout logic is unchanged -- it still lights and runs.
    n, peak, burned = _run("bates", BatesGrainParams(0.030, 0.010, 0.100), 0.0)
    assert n > 20 and peak > 3.0e6 and burned


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-v"]))
