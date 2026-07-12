# Architecture — read this first

Orientation for anyone (human or AI) opening this codebase cold. It states what
the program computes, where each piece lives, and the invariants that are easy
to violate without noticing. The editing rules and war stories live in the
`CLAUDE.md` files next to the code; this file is the map.

## What this program computes

Internal ballistics of a solid rocket motor: given a propellant, a grain
geometry and a nozzle, predict chamber pressure `Pc(t)` and thrust `F(t)` from
ignition to burnout. The physics chain, common to every engine:

1. **Burn rate** — Saint-Robert's law, `r = a·Pc^n`, with `(a, n, k, T0, M)`
   held in pressure-banded tables (`propellant.py`). Tab selection uses the
   *previous* step's pressure and strict `<` boundaries (openMotor semantics,
   reproduced deliberately).
2. **Geometry** — how much surface `Ab(w)` is burning after the front has
   regressed a web distance `w`, and how much volume it swept. This is where
   the three engines differ; everything else they share.
3. **Chamber** — mass balance. Gas mass is `ρc·Vc`, and `Vc` *grows* as the
   surface recedes, so the conservative source is Sutton's `(ρp − ρc)·Ab·r`:

   `d(ρc·Vc)/dt = m_gen − Cd·Pc·At/c*`,  `Pc = ρc·R·T0`

4. **Nozzle** — `c* = η_c*·c*_ideal(γ, R, T0)`, thrust `F = Cf·Pc·At` with
   openMotor's loss chain (divergence, throat friction, efficiency) in
   `nozzle.adjusted_cf`. Delivered impulse is `⟨c*·Cf/g0⟩ ×` (mass ejected) —
   which is why engines that disagree 2–3% on pressure agree ~0.1% on impulse.

## The three engines, and why there are three

| engine | geometry | chamber | exists because |
|---|---|---|---|
| `0d_qs` | closed forms + 2D fast-marching web map (`regression2d.py`) | algebraic `Pc = (Kn·ρp·a·c*)^(1/(1−n))`, no gas state | **verification**: reproduces openMotor to round-off (~1e-15). The parity contract — it keeps openMotor's `ρp ≫ ρc` simplification and its exact discretization quirks. Never "improve" it. |
| `0d_ode` | same regression | transient conservative ODE above | **the default answer**: real ignition/tail-off transients, mass ledger closes as O(dt²). Plateau sits 1.6–2.7% below `0d_qs` *by design* (the ρc term openMotor drops). |
| `3d` | voxel level set: `φt + r·|∇φ| = 0`, sign convention **φ > 0 = solid** | same conservative ODE, macro-stepped | geometry the closed forms cannot express (3D end effects, cones, DXF ports, multi-grain stacks with flame spread) and watching the burnback. |

The project's stated purpose (docs/MASTER_PLAN.md): openMotor is the
*reference*, not the target — `0d_qs` proves we can reproduce it exactly, so
that when `0d_ode`/`3d` deviate, the deviation is a defended physical claim,
not an error bar. `docs/parity_report.md` quantifies both directions;
`docs/validation_report.md` is the standing 3D↔0D cross-check.

## Module map (`src/rocket_sim/`)

Layering rule: everything above the line imports no Qt/VTK, so the physics is
headless and testable; the GUI is a consumer.

```
propellant.py     Propellant/PropellantTab, built-in library, c*_ideal,
                  pressure_from_kn (the ONE Kn closure, openMotor-validated)
burn_rate.py      saint_robert_si — the single definition of the law
motor.py          MotorConfig: the document (grains/nozzle/settings/propellant
                  + rsim extras). validate() reports SimAlerts, never raises.
regression2d.py   0D geometry: closed forms (bates/rodtube/conical/endburner)
                  + GrainRegressionMap (2D skfmm web map) for everything else
sim0d.py          both 0D engines' step loops, channel recording, termination
grain_shapes.py   parameter dataclasses, r(θ)/mask/SDF port definitions —
                  SHARED by 0D, 3D, ignition and the GUI preview, so all four
                  burn the same geometry by construction
geometry.py       voxel grid, OD-inhibit mask, marching-cubes Ab, smoothed-
                  Heaviside solid volume (the 3D mass source)
levelset.py       numba Godunov narrow-band advance + skfmm reinitialize.
                  Frozen numerics; boundary stencil is linear-extrapolated
                  (a zeroed boundary difference PINNED the end faces — the
                  largest physics defect found in this project, Step 7.5)
ignition.py       flame-spread arrival-time field (partial) / all-zeros (full)
quasi1d.py        optional Lenoir–Robillard erosive augmentation (default OFF:
                  coefficients are uncalibrated placeholders — a flag, not a claim)
ballistics.py     ChamberModel (gas/ODE/thrust) + GrainState3D (φ + measures)
                  + SimulationState (one grain) — the 3D engine
motor3d.py        MotorSim3D: N GrainState3D + ONE ChamberModel (multi-grain);
                  with one grain it is bit-identical to SimulationState
nozzle.py         Cf chain shared verbatim by 0D and 3D
alerts.py         SimAlert (ERROR blocks a run, WARNING does not)
fileio/           rsim (native YAML) / ric (openMotor interop) / eng (RASP) /
                  csv_export / testdata / propellants (user library)
ext/              opt-in extensions; NO engine imports ext/, so goldens are
                  structurally immune: characterize (a,n,η from static fire),
                  twophase (ψ, σp as a propellant-tab transformation),
                  hardware (case sizing), thermochem (CEA tables, effective-M)
gui/              PySide6. main_window + motor_panel (document-driven),
                  sim_worker (QThread owns the sim), viz_panel (VTK, lazy),
                  units (SI-to-the-glass display conversion)
```

## Invariants that caused real bugs when violated

- **φ > 0 is solid** (positive-inside), opposite of the common convention.
- **SI ends at the glass.** Engines, documents, goldens, CSVs are SI; display
  units exist only in `gui/units.py` widgets. Documents never store units.
- **Mass conservation is measured three independent ways** and they must agree
  without tuning: `m_gen` from smoothed-Heaviside swept volume, consumption
  from voxel-counting the gas region, ejection from `∫Cd·Pc·At/c*`.
  `mass_balance_ratio` ∈ ~[0.98, 1.01] for resolved features. Three separate
  historical defects each hid behind another that cancelled it — **never**
  rescale one measurement to match another; fix whichever drifted.
- **`v_dot` (gas-volume growth fed to the ODE) is the voxel increment**, not
  the Heaviside swept volume. The two disagree 14% at ignition; mixing bases
  reopens a created-from-nothing gas leak (Step 4.5).
- **Sliver failure is deliberate physics**: an isolated solid fragment below
  2% of the load is removed geometrically (thin webs break up in a real
  chamber), and its mass is *not* injected into the chamber. The 0D engines
  burn every sliver. The two therefore bracket reality on thin-fin shapes.
- **Golden regression**: `tests/golden/*.csv` pin the 3D engine bit-for-bit
  (rtol 1e-12 — a tripwire, not a tolerance; 1 ulp of input moves late-burn
  samples by ~1e-3 through 75 chaotic-but-deterministic steps). Regenerate
  only from a commit that intentionally changes physics, with measured deltas
  in the commit message. openMotor parity goldens are separate and never move.
- **Entry-script `__file__` differs frozen** (PyInstaller): resolve shipped
  assets through a package anchor (`paths.PACKAGE_ROOT`), never from the
  entry script. See `packaging/README.md` for the full landmine list.

## How to verify anything

```
# all of it (~4 min; 500+ tests)
PYTHONPATH=src venv/Scripts/python -m pytest tests/ -q

# the physics locks specifically
pytest tests/test_3d_regression.py       # 3D goldens, bit-identical
pytest tests/test_sim0d_parity.py        # openMotor round-off parity
pytest tests/test_mass_conservation.py   # the three-way ledger

# cross-engine consistency, every shape (writes a table)
venv/Scripts/python tools/cross_engine_sweep.py

# the packaged exe proves itself
powershell packaging/build.ps1           # fails unless frozen selftest passes
```

A physics change follows one protocol: state the expected deviation *before*
coding, run the suite, regenerate goldens only if the change was the point,
and put the measured numbers in the commit message. The status table in
`docs/MASTER_PLAN.md` records every step this project has taken under that
protocol, including the ones that found cancelling errors.
