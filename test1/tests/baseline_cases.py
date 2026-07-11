"""Reference 3D cases for the regression golden files.

Shared by tools/gen_3d_baseline.py (writes the goldens) and
tests/test_3d_regression.py (asserts against them), so the two can never
drift apart. The parameters mirror the GUI defaults in the GUI motor panel --
the case a user actually sees on first launch.

The goldens lock CURRENT behavior bit-for-bit. Regenerate them only from a
step that intentionally changes physics, and quantify the change in the
commit message (see docs/MASTER_PLAN.md).
"""

import math

from rocket_sim import geometry
from rocket_sim.ballistics import run_simulation
from rocket_sim.grain_shapes import BatesGrainParams

# Recorded per macro step, in this column order.
CHANNELS = ("t", "pc", "thrust", "ab", "vc", "m_gen", "m_out")

MM = 1.0e-3

# GUI defaults (the GUI motor panel): 60 mm OD / 100 mm long / 20 mm core BATES,
# chamber hugging the grain (vc_extra = 0), 6.18 mm throat, 15.14 mm exit.
_D_THROAT = 6.18 * MM
_D_EXIT = 15.14 * MM

_BATES = dict(
    shape="bates",
    params=BatesGrainParams(outer_radius=30.0 * MM, core_radius=10.0 * MM,
                            length=100.0 * MM),
    voxel_size=1.0 * MM,
    ignition_mode="partial",
    ignition_height_pct=0.0,
    dt_macro=0.05,
    max_time=5.0,
    At=math.pi / 4.0 * _D_THROAT**2,
    epsilon=(_D_EXIT / _D_THROAT) ** 2,
    vc_extra=0.0,
    cd=1.0,
    cstar_eff=0.976,
    nozzle_eff=1.0,
    div_angle_deg=12.0,
    throat_length=0.0,
)

CASES = {
    # Igniter disabled: the pre-igniter seed-pressure-only startup, and the
    # configuration a propellant/closure comparison must use.
    "baseline_3d_bates": dict(_BATES, igniter_mass=0.0, igniter_burn_time=0.3),
    # GUI default igniter: 3 g burning over 0.3 s.
    "baseline_3d_bates_igniter": dict(_BATES, igniter_mass=3.0e-3,
                                      igniter_burn_time=0.3),
    # Erosive burning is off by default (its Lenoir-Robillard coefficients are
    # uncalibrated); this case is the only thing locking that code path.
    "baseline_3d_bates_erosive": dict(_BATES, igniter_mass=3.0e-3,
                                      igniter_burn_time=0.3,
                                      erosive_enabled=True),
}


def run_case(name):
    """Run one reference case headlessly. Returns the SimulationResult."""
    cfg = dict(CASES[name])
    params = cfg.pop("params")
    grid = geometry.make_grid_isotropic(
        params.outer_radius, params.length, cfg.pop("voxel_size"))
    return run_simulation(cfg.pop("shape"), params, grid, **cfg)
