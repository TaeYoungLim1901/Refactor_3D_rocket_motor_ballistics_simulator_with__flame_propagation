"""Cross-engine validation sweep: every 3D-capable grain shape through BOTH
the 3D level-set engine and the 0D transient engine, same motor, matched
assumptions -- the standing check that the two independent discretizations
of the same physics still agree.

    python tools/cross_engine_sweep.py [--voxel 1.0] [--shapes bates,star,...]

Method
------
* One 60 mm OD x 100 mm grain per shape, port geometry chosen to exercise
  that shape's distinctive feature (fins, slot to the wall, taper, ...).
* The throat is auto-sized per shape from the 0D regression's PEAK burning
  area at Kn = 320, so every shape runs the same mid-tab pressure regime
  (~3.5-4 MPa on Nakka KNSB) instead of whatever its Ab happens to give.
* Assumptions are aligned the way docs/validation_report.md argues they must
  be: igniter mass 0, 3D ignition full_core (the 0D model's implicit
  assumption -- everything alight at t=0), same nozzle, same c* efficiency.
* Burn time is compared with openMotor's own criterion applied to BOTH
  engines (last sample with thrust >= 0.1% of peak): the raw end times are
  not comparable, since the 3D engine appends a blowdown tail to ambient.

What the engines legitimately disagree on (see the report):
* sliver removal exists only in 3D (thin-fin shapes lose ~2-8% of the load
  as structurally-failed slivers rather than burning it),
* voxel vs 750-px-map discretization,
* the 0D conical inherits openMotor's small-angle defect on purpose.

Exit code 0 always -- this is a REPORTING harness; judgment lives in the
validation report and the reviewer, not a threshold that would have to be
loosened every time a shape with a legitimate difference is added.
"""

import argparse
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from rocket_sim import geometry
from rocket_sim.ballistics import SimulationState
from rocket_sim.grain_shapes import (
    BatesGrainParams, CGrainParams, ConicalGrainParams, DGrainParams,
    FinocylGrainParams, MoonGrainParams, RodTubeGrainParams, StarGrainParams,
    XCoreGrainParams)
from rocket_sim.motor import (GrainSpec, MotorConfig, NozzleSpec, RsimExtras,
                              SimSettings)
from rocket_sim.propellant import get_propellant
from rocket_sim.regression2d import regression_for
from rocket_sim.sim0d import run_0d

MM = 1.0e-3
G0 = 9.80665
KN_TARGET = 320.0            # ~3.7 MPa plateau on Nakka KNSB (mid tab 3)
CSTAR_EFF = 0.976
DT_MACRO = 0.05
MAX_TIME = 15.0
EXIT_OVER_THROAT = 2.5       # exit diameter / throat diameter

PROP = get_propellant("Nakka - KNSB")

# 60 mm OD x 100 mm long, one grain per shape, ports sized to leave a
# substantial web while exercising the shape's distinctive feature.
SHAPES = {
    "bates":   BatesGrainParams(outer_radius=30*MM, core_radius=10*MM, length=100*MM),
    "star":    StarGrainParams(outer_radius=30*MM, core_radius=8*MM,
                               point_radius=16*MM, star_points=5,
                               fillet_radius=1.5*MM, length=100*MM),
    "finocyl": FinocylGrainParams(outer_radius=30*MM, core_radius=8*MM,
                                  fin_count=6, fin_width=4*MM,
                                  fin_length=8*MM, length=100*MM),
    "moon":    MoonGrainParams(outer_radius=30*MM, core_radius=12*MM,
                               core_offset=6*MM, length=100*MM),
    "xcore":   XCoreGrainParams(outer_radius=30*MM, slot_width=8*MM,
                                slot_length=40*MM, length=100*MM),
    "cgrain":  CGrainParams(outer_radius=30*MM, slot_width=10*MM,
                            slot_offset=8*MM, length=100*MM),
    "dgrain":  DGrainParams(outer_radius=30*MM, slot_offset=8*MM, length=100*MM),
    "rodtube": RodTubeGrainParams(outer_radius=30*MM, rod_radius=8*MM,
                                  core_radius=16*MM, length=100*MM),
    "conical": ConicalGrainParams(outer_radius=30*MM, forward_core_radius=8*MM,
                                  aft_core_radius=14*MM, length=100*MM),
}


def size_throat(shape, params):
    """Throat area from the 0D regression's peak Ab at KN_TARGET."""
    reg = regression_for(shape, params, "Neither")
    webs = np.linspace(0.0, reg.wall_web * 0.995, 80)
    ab_peak = max(reg.burning_area(float(w)) for w in webs)
    return ab_peak / KN_TARGET


def thrust_burn_time(t, thrust):
    """openMotor's burnout criterion, applied identically to both engines:
    the last sample with thrust >= 0.1% of peak."""
    t, thrust = np.asarray(t), np.asarray(thrust)
    if thrust.max() <= 0.0:
        return 0.0
    alive = np.nonzero(thrust >= 1.0e-3 * thrust.max())[0]
    return float(t[alive[-1]]) if alive.size else 0.0


def run_0d_case(shape, params, d_throat):
    cfg = MotorConfig(
        grains=[GrainSpec.from_params(shape, params)],
        nozzle=NozzleSpec(throat_diameter=d_throat,
                          exit_diameter=EXIT_OVER_THROAT * d_throat,
                          div_angle_deg=12.0),
        propellant=PROP, settings=SimSettings(),
        rsim=RsimExtras(engine="0d_ode", cstar_eff=CSTAR_EFF,
                        igniter_mass=0.0, igniter_burn_time=0.3))
    res = run_0d(cfg)
    if not res.success:
        return dict(error="; ".join(str(a) for a in res.alerts))
    t = np.array(res.channels["time"])
    force = np.array(res.channels["force"])
    return dict(peak_pc=res.max_pressure(), impulse=res.impulse(),
                t_burn=thrust_burn_time(t, force),
                m_prop=res.propellant_mass())


def run_3d_case(shape, params, d_throat, voxel):
    grid = geometry.make_grid_isotropic(params.outer_radius, params.length,
                                        voxel, warn_over_soft_limit=False)
    sim = SimulationState(
        shape, params, grid, ignition_height_pct=0.0,
        At=math.pi / 4.0 * d_throat**2, epsilon=EXIT_OVER_THROAT**2,
        propellant=PROP, cstar_eff=CSTAR_EFF, cd=1.0, div_angle_deg=12.0,
        ignition_mode="full_core", igniter_mass=0.0, vc_extra=0.0)
    t_l, pc_l, f_l = [0.0], [0.0], [0.0]
    while sim.t < MAX_TIME and sim.step(DT_MACRO):
        t_l.append(sim.t); pc_l.append(sim.pc); f_l.append(sim.thrust)
    t, pc, thrust = map(np.array, (t_l, pc_l, f_l))
    return dict(peak_pc=float(pc.max()),
                impulse=float(np.trapezoid(thrust, t)),
                t_burn=thrust_burn_time(t, thrust),
                m_prop=sim.m_prop,
                mass_balance=sim.mass_balance_ratio,
                consumed_frac=sim.mass_consumed / sim.m_prop,
                sliver_frac=sim.sliver_mass_total / sim.m_prop)


def main():
    parser = argparse.ArgumentParser(description="3D vs 0d_ode, every shape")
    parser.add_argument("--voxel", type=float, default=1.0, help="mm")
    parser.add_argument("--shapes", default=",".join(SHAPES),
                        help="comma-separated subset")
    args = parser.parse_args()
    names = [s for s in args.shapes.split(",") if s in SHAPES]

    print(f"voxel {args.voxel} mm | Kn target {KN_TARGET:.0f} | Nakka KNSB, "
          f"eta_c* {CSTAR_EFF} | igniter 0, full_core (matched assumptions)\n")
    header = (f"{'shape':>8} {'Dt mm':>6} | {'Pc0d':>6} {'Pc3d':>6} {'dPc%':>6} | "
              f"{'It0d':>6} {'It3d':>6} {'dIt%':>6} | {'tb0d':>5} {'tb3d':>5} | "
              f"{'mbal':>6} {'cons':>5} {'slvr':>5}")
    print(header)
    print("-" * len(header))

    for name in names:
        params = SHAPES[name]
        at = size_throat(name, params)
        d_throat = math.sqrt(4.0 * at / math.pi)
        r0 = run_0d_case(name, params, d_throat)
        if "error" in r0:
            print(f"{name:>8}  0D ERROR: {r0['error']}")
            continue
        t0 = time.perf_counter()
        r3 = run_3d_case(name, params, d_throat, args.voxel * MM)
        dt = time.perf_counter() - t0
        dpc = 100.0 * (r3["peak_pc"] / r0["peak_pc"] - 1.0)
        dit = 100.0 * (r3["impulse"] / r0["impulse"] - 1.0)
        print(f"{name:>8} {d_throat/MM:6.2f} | "
              f"{r0['peak_pc']/1e6:6.3f} {r3['peak_pc']/1e6:6.3f} {dpc:+6.2f} | "
              f"{r0['impulse']:6.1f} {r3['impulse']:6.1f} {dit:+6.2f} | "
              f"{r0['t_burn']:5.2f} {r3['t_burn']:5.2f} | "
              f"{r3['mass_balance']:6.4f} {r3['consumed_frac']:5.3f} "
              f"{r3['sliver_frac']:5.3f}", flush=True)

    print("\ncolumns: Pc [MPa] peak | It [N.s] impulse | tb [s] thrust >= 0.1% "
          "of peak | 3D health: mass_balance (want ~1), consumed/m_prop, "
          "sliver mass fraction")


if __name__ == "__main__":
    main()
