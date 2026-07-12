# RocketDuck — Solid Rocket Motor Internal Ballistics

A solid rocket motor simulator: grain burnback, chamber pressure, thrust.
Three engines, ten grain geometries, a propellant editor, hardware sizing, and
static-fire characterization, in one window.

Everything internal is SI. Display units (mm/in, MPa/psi, N/lbf, g/kg/lb) are a
preference and never touch the saved document.

## Run it

**New here? Start with the beginner's guide** — no math required:
[`docs/USER_GUIDE.md`](docs/USER_GUIDE.md) (English) ·
[`docs/USER_GUIDE.ko.md`](docs/USER_GUIDE.ko.md) (한국어).

**Packaged (nothing to install):** run `RocketDuck.exe` from a build produced by
[`packaging/build.ps1`](packaging/README.md).

**From source:**

```powershell
python -m venv venv
venv\Scripts\pip install -r requirements.txt
$env:PYTHONPATH = "$PWD\src"
venv\Scripts\python -m rocket_sim.gui.app
```

Python **3.14** (the pinned wheels are built for it). Headless:

```powershell
venv\Scripts\python -m rocket_sim.cli sim0d motor.rsim -o out.csv --engine 0d_ode
```

## The three engines

| | what it is | when to use it |
|---|---|---|
| `0d_qs` | Quasi-steady. `Pc` from `Kn` algebraically, no chamber volume. | **Verification.** Reproduces openMotor to round-off (~1e-15). |
| `0d_ode` | Transient chamber ODE. Conserves gas mass, so `Vc` growth and ignition/tail-off transients are real. | **The default answer.** Seconds to run. |
| `3d` | Level-set burnback on a voxel grid, quasi-1D erosive option, flame-spread ignition, multi-grain stacks. | Geometry the closed forms cannot express; watching the burnback. |

**`0d_ode` and `3d` do not reproduce openMotor, on purpose.** openMotor's closure
uses the standard ρ_p ≫ ρ_c simplification and drops the term for gas expanding
into the volume the grain vacates. Keeping it lowers the plateau by 1.6–2.7%.
`0d_qs` keeps openMotor's approximation — that is the parity contract.

Pressure and impulse are different claims: engines that disagree by 2.7% on peak
pressure agree to 0.05% on total impulse, because both eject the loaded
propellant exactly once.

## Grains

BATES, star, finocyl, moon burner, X-core, C-slot, D-grain, rod & tube, conical,
end burner, and arbitrary ports imported from DXF. Multi-grain stacks in both 0D
and 3D, mixed shapes allowed. The editor's cross-section preview is drawn from
the same field the simulator seeds its level set from — the preview *is* what
will burn.

## Files

| | |
|---|---|
| `.rsim` | native document (YAML, SI) |
| `.ric` | openMotor motor file — imports and exports, verified against openMotor's own reader/writer |
| `.eng` | RASP thrust curve |
| `.csv` | channel table (SI), and static-fire data in |

## Beyond openMotor

Test-data overlay and (a, n, η_c\*) characterization from a static fire ·
two-phase flow loss and grain-temperature sensitivity · case/hardware sizing with
MEOP and burst · NASA-CEA thermochemistry (live `rocketcea` if present, shipped
tables otherwise) · 3D burnback animation export.

## Accuracy, honestly

- Verified against openMotor on ten motors: closed-form grains agree to
  **round-off**; map-based grains to **≤1.6% on impulse, ≤1 step on burn time**.
  See [`docs/parity_report.md`](docs/parity_report.md), which also documents where
  we deliberately *diverge* and why.
- The 3D and 0D engines agree on peak pressure to **≤1%** on fully-resolved
  geometry (BATES/conical/moon), and converge under grid refinement. Where they
  differ more (thin-fin shapes), the difference is a *stated modeling choice* —
  3D writes off structurally-failed slivers, 0D burns them, and the two bracket
  reality. Per-shape numbers: [`docs/validation_report.md`](docs/validation_report.md).
- Erosive burning is **off by default**: the Lenoir–Robillard coefficients are
  uncalibrated placeholders and no published KNSB fit was found. It is a flag, not
  a claim.
- Results are predictions under idealized assumptions (Help ▸ Theory lists them).
  **They are not a substitute for testing, and this software is not a safety
  authority.** Sizing a case from a simulated MEOP without a proof test is how
  people get hurt.

## License

**MIT** — see [`LICENSE`](../LICENSE) at the repository root. In particular:
the simulation results come with no warranty of any kind, and (see the accuracy
section above) are not a substitute for testing.

openMotor (GPLv3) is *not* incorporated: it is driven as a black box by the
gitignored comparison harness, its equations were reimplemented from public
physics, and only propellant data values — facts, not expression — were taken
(MASTER_PLAN decision D8). This codebase therefore carries no GPL obligation
and can be MIT.

## Credit

Burn-rate, density and thermochemistry data for the KN- propellants follow
**Richard Nakka**'s published work.

**[openMotor](https://github.com/reilleya/openMotor)** (GPLv3, Andrew Reilley and
contributors) is the reference this project is verified against. Its source was
read as the authority on propellant tab semantics, the `.ric` format, the loss
chain and much of the UI vocabulary. openMotor is driven as a black box by
`tools/openmotor_compare/` (a gitignored clone) purely to generate comparison
goldens; no openMotor code is vendored here. Credit and thanks.

## Development

**Start with [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md)** — the module map,
the three engines, and the invariants that caused real bugs when violated.
`docs/MASTER_PLAN.md` is the binding plan and the status table;
`docs/validation_report.md` is the standing cross-engine consistency check.
`CLAUDE.md` (root, `src/rocket_sim/`, `src/rocket_sim/gui/`, `tests/`) carry the
editing rules and the pitfalls that already cost someone a day.

```powershell
$env:PYTHONPATH = "$PWD\src"; venv\Scripts\python -m pytest tests\ -q
```

495 tests. `tests/golden/` pins the 3D engine bit-for-bit (rtol 1e-12) and the
openMotor parity set; regenerate goldens **only** from a step that intentionally
changes physics, and put the measured deltas in the commit message.
