# rocket_sim core physics — editing rules

## Do not touch
- `levelset.py` `@njit` kernels (`levelset_step_band`, `_max_abs_over_band`)
  — with ONE settled exception, the boundary stencil (Step 7.5, below). The
  interior scheme is frozen.
- `geometry.py` marching-cubes A_b pipeline (`compute_burning_surface_*`) —
  it is accurate: on an exact analytic SDF it measures Ab to within 0.3%.
- `quasi1d.py`, `ignition.py` internals (parameter pass-through is fine).
- `levelset.reinitialize` must stay sub-cell accurate. Never reintroduce an
  EDT of the sign mask (see below).

## The end faces could not regress (Step 7.5 — fixed, don't undo)
`levelset_step_band` set the OUT-OF-BOUNDS one-sided difference to zero. The
grain's end faces lie exactly ON the z = 0 / z = length planes — that is what
`extrude_and_cap` builds, `phi = min(phi_2d, min(z, L-z))` — and those planes
are the domain boundary. At k = 0 the F >= 0 Godunov branch then read

    gz = max(max(dzm, 0)^2, min(dzp, 0)^2) = max(0, 0) = 0

because dzm was 0 and dzp is POSITIVE (solid ahead), so `min(dzp, 0)` threw it
away. Every neighbour in that plane is also phi = 0, so gx = gy = 0 as well:
`|grad phi| = 0` and **the boundary node never moved.** Measured: the face was
frozen for the first 3 mm of web and then lagged permanently by ~4 mm, while
the core wall — in the grid interior — tracked the commanded web to 0.013 mm.
That control is what localized the defect to the boundary.

The grain therefore never shortened, so the core's lateral area
`2 pi (rc + w) * L_eff` stayed too big (L_eff = 79 mm at w = 19.3 mm, against
61.4 mm exact). `A_b` ran from −0.4% at w=0 to **+27%** by burnout, peak A_b
+15%, and the 3D engine's peak Pc sat **+17% over `0d_ode`**. It was also NOT
monotone in the voxel size: whether `ceil(L/voxel)*voxel == L` decided whether
the AFT face landed on the boundary plane too, so the physics answer depended
on a rounding accident (+9.1 / +16.3 / +9.2% at 1.5 / 1.0 / 0.7 mm).

Fixed by LINEAR EXTRAPOLATION of the ghost node (`dzm := dzp` at k = 0), which
is exactly the value a signed-distance field takes continuing into the gas.
Radial boundary cells are all inhibited (`r >= 1.15 R > OD`, from the grid
margin) so x/y are unaffected in practice; the symmetric treatment is there
because nothing guarantees that forever.

    end-face tracking error   -4 mm    -> -0.002 mm
    peak A_b vs analytic      +15.1%   -> +2.0%
    3D peak Pc vs 0d_ode      +17%     -> +1.4%   (and monotone in the grid)

Goldens moved: peak Pc **−16.6 / −16.3 / −12.8%**, impulse **+0.73 / +0.56 /
+0.65%**, burn time −3.7 / −3.7 / −2.2%. **The impulse barely moving is the
correct signature** — `It = <c* Cf / g0> * (mass ejected)` and the loaded grain
burns exactly once either way. What was wrong was the burn's distribution IN
TIME, not its total. (Same lesson as Step 4.4: pressure and impulse are
different claims.) `mass_consumed / m_prop` went 0.99 -> 1.00034 and Isp per kg
consumed vs ejected converged, 134.3/136.8 s -> 135.2/135.6 s.

`tests/test_endface_regression.py` pins all three layers: the face tracks the
web, `A_b(w)` matches the closed-form BATES, and the kernel advances a front
sitting on the k=0 plane. The analytic BATES is an exact reference here, not an
approximation — eikonal erosion of the rectangle [rc, R] x [0, L] by radius w
is [rc + w, R] x [w, L − w], corners intact.

The residual 3D-vs-0D impulse gap (−2.8% at 0.7 mm) is voxel discretization
plus sliver removal (2% of the mass), and it converges with the grid. Not a
defect.

## Mass conservation (Steps 1.5–1.7) — three fixes, do not undo any
`SimulationState.mass_balance_ratio` = generated / consumed must stay within
~2% of 1: a motor cannot burn mass its grain does not contain. It is a real
check — the numerator comes from a smoothed-Heaviside swept volume, the
denominator from an independent voxel count of the gas region — and it holds
across all grain shapes (0.983–1.010). `Isp` per kilogram actually consumed
now agrees with the model's own c*·Cf chain (135 s vs 134 s); it used to read
155–172 s, which is impossible.

1. **`reinitialize` was an EDT of the SIGN MASK.** It could not know where
   inside a cell the interface lay, so it snapped the interface to the cell
   boundary and regrew the grain on every call — a *bias*, worse as the grid
   was refined. Now `skfmm.distance` (sub-cell accurate, narrow-band). The
   interface no longer moves under reinitialization, so the old "only reinit
   after a full cell of travel" rule is a cost control, not a correctness one.
2. **`m_gen` was the trapezoidal Ab integral** `rho_p * int(Pb(z) r(z) dz)`.
   Coarea holds in the continuum, but marching cubes measures the discrete
   isosurface, which is rougher than the surface the front sweeps — it ran
   ~11% high on BATES, 22% on the D-grain. `m_gen` is now `rho_p * (swept
   volume)/dt` via `geometry.smooth_solid_volume` (a raw voxel count cannot
   see a front that moved a fraction of a cell). Ab is still measured — for Kn
   and the erosive quasi-1D profile — just not for the mass balance.

3. **`compute_inhibited_mask` froze propellant, not the case.** It inhibited
   `r >= outer_radius - 2*max(dx)`, so a two-cell annulus of grain never burned
   — 14.5% of the web at 1 mm, 20% at 1.4 mm. Total impulse therefore *rose*
   with grid refinement (481 → 577 N·s from 1.4 to 0.5 mm) instead of
   converging, and the GUI's Delivered ISP (impulse / LOADED mass) read ~116 s
   for KNSB. It now inhibits `r >= outer_radius`. Impulse converges to within
   ±2% (601–626 N·s over the same range) and Delivered ISP reads 135.5 s.

Never rescale `m_gen` by a fudge factor to make the ratio close; that hides
whichever of the two measurements has drifted.

**Two of these errors were cancelling.** The phantom Ab mass inflated impulse
~+22%; the frozen propellant annulus cut it ~−15%. Fixing either one alone
makes the answer look *worse*. If you touch one, re-check `mass_balance_ratio`,
`mass_consumed / m_prop`, and Isp against `c* * Cf / g0` together.
The `> 0.95` figure holds for the reference BATES (0.980). Star and finocyl sit
near 0.92 at 1 mm voxels — pre-existing, from sliver removal on thin fins, not
a mass leak. Compare a shape against itself before and after, never against
BATES.

Known cosmetic issue (pre-existing, untouched): `stats_panel`'s `kn_init` is
`ab[0]/At`, and with flame-spread ignition `ab[0]` is ~0, so it reads ~0.3.

## Conventions & invariants (violating these caused real bugs)
- **φ > 0 = solid propellant** (positive-inside). Not the usual negative-inside.
- Outside the grain OD the mask is *solid* (case-bonded), so grid corners are
  NOT free volume; but the grid z-extent can overshoot z=length by up to one
  voxel, so `compute_free_volume` includes a full-cross-section aft gas
  sliver. Consequences:
  - `m_prop` must be voxel-counted inside the OD cylinder, NOT
    `pi*R^2*L - Vc0` (that formula is biased low ~1-2% by the sliver).
  - Aft-slice lookups (e.g. `port_area_initial`) must back off one cell from
    z=length or they land in the sliver (full-plane φ<0).
- `vc_extra` (chamber volume beyond the grain envelope) enters ONLY the ODE
  gas volume `self.vc`; the burnout invariant `unburned_now = active_volume
  _total - (vc - vc_extra)` must strip it — naive addition forces instant
  spurious burnout on large chambers.
- `_vc_initial` is grid-only (no vc_extra). `active_volume_total` is grid-based.
- c* model: `c_star = eta * c_star_ideal(gamma, R, T0)`; `KNSB_CSTAR=870` is
  reference-only. `cd` is threaded through mass_flow_out / ODE rhs args /
  blowdown tau — keep all three in sync. `c_star_ideal` now LIVES IN
  `propellant.py` (ballistics re-exports it); propellant.py must never import
  ballistics.
- Propellant data lives in `propellant.py` (tabbed, SI, openMotor-compatible),
  NOT in constants.py. `R_UNIVERSAL = 8314.462618` is openMotor's
  `motorlib.constants.gasConstant`, read off the pinned clone. It was 8314.0,
  on the belief that openMotor truncated; it does not. Tab boundaries use strict `<`, so a
  pressure exactly on one belongs to no tab and falls back to the nearest
  (lower tab wins ties) — openMotor's behavior, reproduced on purpose.
  `KNSB (legacy)` reproduces the old scalar constants: `m = R_UNIVERSAL / 200`,
  and `r_gas` back out one ulp high (200.00000000000003) since 8314.462618 does
  not divide as cleanly as 8314.0 did. Its `c_star_ideal` is unaffected (the
  two round to the same double).
- **A 1-ulp input change moves the 3D goldens by ~1e-3.** That single ulp of
  `r_gas` feeds the chamber ODE, and 75 coupled macro steps of ODE + marching
  cubes + reinit amplify it to 9.5e-4 relative on late-burn thrust (peak Pc and
  impulse move < 1.3e-6). The solver is deterministic — two runs are bit-for-bit
  — so this is chaos, not noise. Consequence: `rtol=1e-12` in
  `test_3d_regression.py` detects *any* floating-point-level change, which is
  the intent, but **never read the size of a golden diff as the size of a
  physics change.** Late-burn thrust is near zero, so its relative error is the
  loudest and the least meaningful. Quantify physics with peak Pc, impulse and
  burn time.
- `burn_rate.saint_robert_si(p, a_si, n)` is the ONE definition of the law;
  `PropellantTab.burn_rate` and `quasi1d` both call it. `burn_rate_m_per_s`
  is only the spec-unit (mm/s per MPa^n) wrapper for the legacy preset.
  Anything downstream of `SimulationState` speaks SI `a_si`, never mm/MPa —
  that includes `pressure_quasi_steady` and `integrate_ballistics_step`.
- `SimulationState._select_tab(pc)` runs at the top of every macro step using
  the START-of-step pressure (openMotor uses the previous step's too). It
  refreshes a_si/n, and gamma/R/T0/c* only when the tab's (k, t, m) actually
  change — then it re-anchors rho_c to hold Pc continuous. Explicit
  rho_p/gamma/r_gas/t0 kwargs PIN that quantity against the tab (`is None`
  checks, not `or` — a 0.0 override must not be swallowed).
- Star grain (`grain_shapes.py`): tips exactly on R_p, valleys on R_c;
  feasibility is STRICTER than D >= 2*r_f — the tangency ordering u_t <= u_v
  and the tangent-side checks in `_star_flank_geometry` are load-bearing
  (extreme fillets otherwise produce a discontinuous boundary).
  `core_boundary_radius` is the single source of truth shared with
  ignition.py — new port shapes must go through it (or generalize ignition).
- Fillets do NOT necessarily shrink Ab0 (+3% for the reference star); the
  physical check is early progressivity (dAb/dt) softening.
- Erosive burning is OPT-IN (`SimulationState(erosive_enabled=True)`), default
  off: Lenoir-Robillard's alpha/beta are uncalibrated placeholders and
  openMotor models no erosive burning. ON raises peak Pc +7.1% and shortens
  the burn −13.4% (impulse +1.6%, since the same propellant burns). OFF also
  drops the quasi-1D axial pressure profile — defensible, that gradient never
  exceeds 0.015 MPa against an 8 MPa plateau and is worth 0.03% of impulse.
  `tests/golden/baseline_3d_bates_erosive.csv` is the only thing locking the
  quasi1d path; keep it.
- Igniter model: constant-rate mass source m_ig/t_ig while t < t_ig, added
  ONLY to the ODE generation term (`m_gen_ode`); `self.m_gen` stays
  grain-only. igniter_mass=0 is arithmetically identical to no igniter.
  GUI default 3 g / 0.3 s -- baseline-CSV comparisons must set it to 0.

## Startup / burnout guard
- Burnout (`ab <= ab_zero_tol` or near-total consumption) is only declared
  once `_burn_started` is True (Ab has exceeded the tolerance at least once).
  A flame seeded exactly on an end cap of a MASK port has ~zero measurable
  INITIAL burning area (that z-slice is all phi<=0), which without the guard
  read as instant burnout on step 1. Don't remove the guard; normal grains
  have a real initial Ab so `_burn_started` is True from step 1 and their
  behavior is unchanged (bit-identical).

## Grid sizing is advisory, not capped (MASTER_PLAN D11)
- `make_grid_isotropic` no longer raises on a big grid: past
  `WARN_VOXELS_PER_AXIS`/`WARN_TOTAL_VOXELS` it emits a RuntimeWarning
  (suppress with `warn_over_soft_limit=False`). Users with the RAM may run
  unbounded grids; the GUI asks for confirmation instead (`MainWindow.
  _confirm_grid_cost`). Do not reintroduce a hard cap.
- `estimate_grid_cost(...)` gives dims/cells/bytes without allocating.
  `BYTES_PER_CELL_SOLVER = 96` is EMPIRICAL: peak working set of a full BATES
  burn minus a ~150 MB process baseline, measured at 1.2/0.9/0.75 mm voxels
  (84.9/88.7/89.6 B/cell). Re-measure it if the solver's array set changes.

## The initial condition was an EDT of a sign mask too (Step 3.3)
The same defect as mass-conservation fix 1, one function away, and it survived
Step 1.5:
`build_grain_sdf` seeded phi with `sdf_from_mask_2d`. A mask cannot say where
inside a cell the boundary lies, so phi=0 was quantized to the voxel grid and
marching cubes measured a staircase. `A_b(0)` read **+3% to +5% high and did not
converge** (reference star at 1.4/1.0/0.7/0.5 mm: +3.29/+4.26/+4.51/+4.35%).
Non-convergence, not the size of the error, is what made it untrustworthy.

Now `grain_shapes.core_zero_field_2d` places the zero set on the true port
boundary analytically — `r - r_core(theta)`, or an exact field for the
mask-only ports, all clipped to the OD exactly as `_port_mask_2d` does — and
`core_sdf_2d` fast-marches it into a distance. Errors: −2.55/−1.68/−1.01/−0.65%,
monotone. **Redistancing is not optional**: the front advances by `phi -= r*dt`,
which moves the surface by r*dt only where |grad phi| = 1, and
`r - r_core(theta)` has |grad phi| > 1 at a star's tips. (The raw seed's
`A_b(0)` is slightly *better*; that measures the surface, not the speed it moves
at. Don't be tempted.)

Effect was small because `m_gen` is volume-based (fix #2) and the dynamic-mode
ODE never reads `ab` — only `quasi_steady` does. Goldens moved: peak Pc −0.84% /
−0.02% / +0.02%, impulse −0.21% / −0.24% / **+2.43%** (bates / igniter /
erosive). The erosive case is large because `ab` and `pb_profile` feed the
quasi-1D term directly. `mass_consumed/m_prop` on the reference BATES improved
0.956 → 0.980; `m_prop` is a voxel count and did not move.

Three callers share the one field: `build_grain_sdf`,
`ignition._core_wall_distance` (mask shapes only — the r(theta) branch keeps its
radial distance and stays bit-identical), and `regression2d.GrainRegressionMap`.
`sdf_from_mask_2d` survives only for `core_boundary_polylines`, a display path.
Never seed a level set from it.

## ChamberModel / GrainState3D (Step 7.1 — the multi-grain seam)
- `SimulationState` is now a COMPOSITION: one `ChamberModel` (gas state,
  tab machinery, ODE, thrust, blowdown, igniter) + one `GrainState3D` (phi,
  grid, ignition field, profile cache, Heaviside solid volume, slivers).
  Every numeric expression was moved VERBATIM and the goldens pin
  bit-identity — treat both components as frozen physics, same as the old
  monolith.
- The public attribute surface survives via read-only property delegates on
  SimulationState (`pc`, `phi`, `m_prop`, `_burn_started`, ...). Do not
  assign to those names on the wrapper; state changes go through component
  methods (`chamber.integrate`, `grain.advance`, ...).
- ChamberModel is grain-agnostic on purpose: it consumes (m_gen, Ab, Vc,
  v_dot) from whoever sums them. motor3d (7.2) composes ONE chamber with a
  LIST of GrainState3D, each on its own grid.

## motor3d.py — the multi-grain 3D engine (Step 7.2)
- `MotorSim3D` = N `GrainState3D` (one grid each, sized to its own OD/length)
  + the ONE shared `ChamberModel`; per step every live grain measures and
  advances, the chamber integrates the sums (m_gen, Ab, Vc, v_dot). Grains
  burn out individually; blowdown starts when the last one finishes.
- **Single-grain bit-identity is the contract**: with one grain it executes
  the same component calls in the same order as SimulationState, and
  `test_motor3d.py` pins pc/ab/thrust/vc/m_gen bitwise per step. Don't
  reorder the loop bodies without re-verifying that test.
- The plan's "plateau within 5% of 0d_ode" acceptance was RETRACTED (same
  structure as the 4.3/4.4 retractions): the single-grain 3D and 0D engines
  already disagree +22% (reference BATES) / −28% (tiny BATES) -- a
  PRE-EXISTING cross-engine gap 7.2 neither created nor can fix. What 7.2
  adds is the summation, pinned analytically instead: quasi-steady peak
  ratio for two identical grains = 2^(1/(1-n)) (measured 2.7718 vs 2.7713).
  The absolute 3D-vs-0D gap is an OPEN QUESTION for a future step.
- Partial ignition on a stack: the grain holding the global seed spreads
  normally; every other grain spreads from its seed-facing end plus
  (axial distance)/v_flame. Erosive runs per grain with zero inlet flux
  until 7.3 chains g_inlet.
- **The seed IS global to the stack — this gets misread, so here is the
  measurement.** On 2 x 100 mm BATES at 0%, the aft grain's `Ab` is exactly
  0.000 until t = 0.70 s (= 100 mm / v_flame 0.15 m/s = 0.667 s), and it then
  lights AT ITS OWN FORWARD FACE — the only face the flame can arrive at. So
  every grain does appear to light "from its 0% end", and that is correct, not
  a per-grain seed. The bug signature would be a seed ring in the MIDDLE of
  each grain at 50%; instead a 50% seed lands on the grain INTERFACE (forward
  grain gets local_pct = 100, aft grain local_pct = 0). The flame is
  continuous: grain k's aft end and grain k+1's forward end light at the same
  instant, `length_k / v_flame`.
  `full_core` is the thing that really does light every surface of every grain
  at t=0 — it IGNORES the height field entirely (the GUI grays the widget).

## Two-phase / grain-temperature corrections (Step 6.2)
- `Propellant` grew psi (condensed mass fraction), cs (condensed-phase
  specific heat), sigma_p and t_ref; `RsimExtras.grain_temp` (K) is the soak
  temperature. All defaults are exact no-ops.
- `ext/twophase.effective_propellant` transforms the TABS (gamma' mixture
  heat-capacity ratio, M' = M/(1-psi), a' = a exp(sigma_p dT)); it is called
  at exactly two places -- `sim0d.run_0d` and the GUI's
  `worker_config_from_motor` -- and returns the SAME object at the defaults,
  so golden bit-identity is structural. Do not add call sites inside engine
  loops; do not "optimize" the identity short-circuit away.
- psi is for GAS-phase (k, t, m) tabs. The built-ins are already equilibrium
  MIXTURE properties (openMotor simulates the mixture; that is why its KNSB
  M is 39.9 g/mol): psi on top of them double-counts the condensed phase.
  Built-ins therefore keep psi = 0 -- that is data, not a missing feature.

## 0D engine (sim0d.py)
- `run_0d(MotorConfig)` runs one of two engines, chosen by `rsim.engine`.
  `"0d_qs"` is openMotor's simulation loop, reimplemented from the transcript in
  `docs/openmotor_notes.md` section 3. It has no chamber ODE and no free volume:
  Kn fixes Pc algebraically via `propellant.pressure_from_kn`. `"0d_ode"` is
  Step 4.4's transient chamber (below). Everything else in the loop is shared.
- Parity with openMotor on the closed-form grains is **round-off** (~1e-15 on
  Pc, thrust, Kn, regression; identical sample counts). That was bought by
  copying the discretization, not the formulas: previous-step pressure drives
  regression, `force[0] = 0`, the throat erodes *after* the force that ignored
  it. If you "clean up" any of those, parity dies. `tests/test_sim0d_parity.py`
  will tell you immediately.
- Two deliberate departures, both reporting-only. openMotor's `mass` channel
  lags its `regression` by one sample; ours does not, so `massFlow`/`massFlux`
  differ too. Nothing in the closure reads a mass, so Pc/F/Kn are untouched —
  compare mass columns against the goldens shifted by one. And there is no
  `machNumber` channel (openMotor computes it only to raise a warning).
- `nozzle.adjusted_cf` is shared with `ballistics._update_thrust`. Changing it
  moves the 3D goldens. It must stay bit-identical to the inline chain it
  replaced.
- `pressure_from_kn` lives in `propellant.py` because openMotor puts it on the
  propellant and because `tests/test_openmotor_goldens.py` validates it against
  openMotor's own Kn/pressure columns without running either simulator.

## `0d_ode` conserves mass, so it CANNOT agree with openMotor (Step 4.4)

Chamber gas mass is `rho_c * Vc`, and `Vc` GROWS as the surface recedes. The
correct source is Sutton's `(rho_p - rho_c) * Ab * r`. openMotor's closure --
and therefore `0d_qs` and `pressure_from_kn` -- uses `rho_p * Ab * r`, the
standard `rho_p >> rho_c` simplification. The dropped term is `rho_c/rho_p` ~
1.1-1.2% of the source, and `Pc ~ Kn^(1/(1-n))` amplifies it to

    dP/P = -(rho_c/rho_p)/(1-n)

= **-1.64% (KNSB legacy, n=0.32), -2.66% (Nakka KNSB, n=0.52)** on the
reference BATES plateau. This gap is the design, not a tolerance. Do not tune
it, and do not "restore parity" by deleting the term.

**Total impulse moves by +0.04%, not -2.7%.** `It = <c* Cf / g0> * (mass
ejected)`, both engines now eject the loaded propellant exactly once, and Cf
barely notices 2.7% of pressure. Pressure and impulse are not the same claim.

- The mass ledger closes as `O(dt^2)` -> 0 (-0.353% / -0.048% / -0.0033% at
  dt = 0.03 / 0.0075 / 0.001875). `0d_qs`'s does not converge -- it has no
  chamber gas state at all, only trapezoid error. Neither is a defect.
- At the Ab peak the conservative residual bottoms out near **2.5e-4 and does
  not vanish with dt**. That floor is `tau * rho_c' / rho_c` with `tau = Vc c* /
  (Cd R T0 At)` ~ 14.3 ms -- the chamber is a first-order lag chasing a
  decelerating fixed point. Verified to 0.5%. Chasing it to zero breaks the
  physics, not the code.
- Blowdown is not a branch: once every grain is past `burnout_web_thres` the
  source is zero and the same loop depressurizes the chamber. `kn` reads zero
  one sample BEFORE `massFlow` does -- Ab is measured after regressing, so the
  step that eats the last of the web reports no burning area. openMotor's
  `int(isWebLeft)` gate does the same.
- Seed pressure is `settings.igniter_pressure`, which is what openMotor's
  retired `igniterPressure` meant. Without it `r(0) = 0` and nothing lights.
- An end burner has `Vc(0) = 0` (it fills its casing): the transient engine
  reports an ERROR alert unless `rsim.vc_extra > 0`. `0d_qs` never notices.
- `ballistics.chamber_pressure_ode_rhs` grew `v_dot` (gas-volume growth rate)
  and integrates over `Vc(t) = vc + v_dot*t`. `v_dot = 0.0` is bit-identical to
  the form it replaced, and is what blowdown passes. The 3D engine passes a real
  `v_dot` since Step 4.5 -- see below.

## The 3D chamber ODE created gas from nothing (Step 4.5 — fixed, don't undo)
`SimulationState.step` used to re-measure `vc` between macro steps while
carrying `rho_c` across unchanged, so each step silently added `rho_c * dVc` of
gas. The effective source was `(rho_p + rho_c) * Ab * r` -- the correct term
with the WRONG SIGN, making the 3D engine twice as wrong as the quasi-steady
approximation it exists to improve on. The nozzle ejected 0.773% more mass than
the grain ever generated (`int m_out dt / int m_gen dt = 1.00773`).

Now `step` passes `vc = self.vc` (the START of the step) and
`v_dot = (vc_new - self.vc) / dt_macro`, so `Vc(t)` runs continuously into the
next step and `rho_c * Vc` is conserved. Golden movement, reference BATES:

    case        peak Pc     burn time   impulse    int m_out / int m_gen
    bates        -1.77%       +0.18%     -1.55%    1.00773 -> 0.99816
    igniter      -1.92%        0.00%     -1.53%    1.01417 -> 1.00327
    erosive      -2.09%        0.00%     -1.76%    1.01724 -> 1.00522

(the two igniter cases stay above 1 because `m_gen` is grain-only and the 3 g
charge is not in it: 3 g / 0.45 kg = +0.66%.) The residual -0.18% is trapezoidal
quadrature on 60-odd samples, not a source; the scheme conserves `rho_c*Vc` by
construction, which `test_the_gas_volume_is_continuous_across_macro_steps` pins.

**`v_dot` is the VOXEL volume's increment, deliberately.** It must not be the
smoothed-Heaviside swept volume that feeds `m_gen`: the two measures of the gas
volume differ by 14% at ignition, decaying to 2% (they are the two independent
sides of `mass_balance_ratio`). Mixing bases makes `Vc(t)` discontinuous across
the step boundary and reopens the leak. The staircase in the voxel increment is
harmless here -- it modulates a 1.4% correction, and the plateau's total
variation moved 2.966 -> 3.018.

**And two errors were cancelling, again.** The phantom +0.77% was masking the
~1% by which the smoothed-Heaviside source reads *under* the voxel-counted
consumption. Removing it exposes that gap, so `Isp` per kilogram CONSUMED fell
135.96 -> 134.27 s while `Isp` per kilogram EJECTED -- which is the model's own
`<c* Cf / g0>`, a nozzle property -- barely moved, 137.01 -> 136.84 s. That is
the expected signature, not a regression: `mass_balance_ratio` (0.98964 ->
0.99008) is what watches the surviving 1%, and it did not move. On the GUI's
default Nakka KNSB it now reads 0.99998. Never rescale anything to close it.

Note what `mass_balance_ratio` does NOT see: it compares the chamber's SOURCE
to the grain's loss and says nothing about the OUTLET. The leak lived at the
outlet for three phases. `tests/test_mass_conservation.py` now checks both ends.

## 0D regression (regression2d.py)
- `regression_for(shape, params, inhibited_ends)` returns the closed form for
  bates/rodtube/conical/endburner and a 2D skfmm map otherwise. `A_b`, `V` and
  `web_left` compose exactly as openMotor's `PerforatedGrain` does.
- `dV/dw = -A_b(w)` is the cheap self-consistency check; every grain satisfies
  it to 1e-11 EXCEPT conical, which inherits an openMotor small-angle
  approximation and is off by sin^2(alpha). That is deliberate — see
  `docs/openmotor_notes.md`. Do not "fix" it without a parity decision.
- `peak_mass_flux` is evaluated at the aft face (the tightest section) for
  perforated grains, at BOTH ends for conical (its port narrows the other way),
  and is identically zero for an end burner. Verified against the pinned clone
  to 5e-15 or exactly.
- **The map seeds `port_field_2d`, NOT `core_zero_field_2d`.** The web is the
  distance from the burning port wall; a C or D grain's port runs out to the
  case, so the OD-clipped field puts a slice of the inhibited case wall into the
  zero set and counts it as burning surface (C grain: +7.1% on the initial
  perimeter). The 3D level set needs the clip — out there is case, not gas — so
  the two fields exist separately. Do not merge them.
- **Do not cull contour segments by a pixel margin.** openMotor drops everything
  within 3 px of the OD; copied here, it deleted real surface wherever the front
  went tangent to the case (moon at burnout: perimeter −17.9%, halving with the
  grid — an O(dx) chop). Cut at the outer radius itself. The coarea identity
  `dA_face/dw = -P_core` is the cheap detector: it holds to ≤0.9% for every map
  shape now, and was violated by 2.4–12.7% with the cull.
- `face_area` is a voxel count against a strict `>`. When you probe its
  derivative, keep BOTH levels off the grid of values the web map takes — a D
  grain's is `slot_offset - x` (integer multiples of the cell), a C grain's is
  `|y| - slot_width/2` (half-integer multiples). Land on one and a whole column
  joins the count at once, which looks exactly like a physics bug.
- `endburner` is 0D-only (`motor.ZERO_D_ONLY_SHAPES`): no port, no
  cross-section, and `build_grain_sdf` raises for it. openMotor gives it no
  `inhibitedEnds`, so neither do we, and it must be the forward-most grain.

## Known limitations (documented, do not "fix" casually)
- Late-burn Ab sawtooth on web-uniform shapes (worst: moon burner): when a
  large surface reaches sub-voxel web thickness against the inhibited OD
  shell simultaneously, EDT reinitialization makes the measured isosurface
  flicker (+/-30 cm^2, +/-1 MPa over the last ~20% of the burn). Verified
  resolution-INsensitive (1.0 -> 0.7 mm barely changes it) -- inherent to
  sign-pattern-only reinit at coherent burnthrough, not a bug in the burn
  logic. Integral quantities are barely affected. A real fix needs
  sub-cell-accurate reinit (research-grade, touches the frozen levelset
  kernels). Backlogged.

## Motor document (motor.py / fileio/)
- `MotorConfig` is the single description of a motor: grains, nozzle, settings,
  propellant, and an `rsim` block for what openMotor has no field for. It
  imports no Qt and holds no numpy except a DXF polygon.
- Grain `properties` use OUR SI radius field names, not openMotor's diameters:
  star's parameterization genuinely differs, so a shared schema is impossible.
  `fileio/ric.py` owns the lossy conversion and warns; it REFUSES an openMotor
  star rather than guessing. Unknown .ric keys survive in `ric_raw`.
- Every grain type must have a validator in `motor.GRAIN_TYPES` and the GUI's
  `_GRAIN_VALIDATORS` (a test pins them equal). BATES had none, and a core
  wider than the grain simulated to zero mass without complaint.
- `alerts.SimAlert` is reported, not raised: ERROR blocks a run, WARNING does
  not. Validation never raises for user-entered geometry.

## Grain shapes
- Star-shaped-about-axis (bates, star, finocyl, moon, xcore): implemented via
  `core_boundary_radius` (r(theta)); shared with ignition.py.
- MASK_ONLY_SHAPES (cgrain, dgrain, rodtube, dxf): no r(theta) — built as a
  direct 2D mask in `_port_mask_2d`; `core_boundary_radius` RAISES for these.
  dxf carries a polygon (meters, recentered) loaded by
  `load_dxf_core_polygon` (ezdxf; lazy import).
- conical: core radius varies with z, so it CANNOT use the 2D extrude path —
  dedicated 3D analytic SDF `_conical_sdf` (perpendicular distance to the
  cone wall). Not in MASK_ONLY_SHAPES. Its cross-section changes along z,
  so core_boundary_polylines exports the forward+aft circles.
  build_grain_sdf branches conical BEFORE the mask path.
- Ignition (G5): ALL shapes support partial (flame-spread) AND full-core
  ignition. `ignition._core_wall_distance` supplies the shape-specific
  core-wall distance (r(theta) radial for r-theta shapes — unchanged/
  bit-identical; 2D cross-section SDF for mask shapes; cone-wall distance
  for conical), then the shared two-route arrival-time formula runs. There
  is no full-core-only set anymore; the GUI never locks the ignition combo.
- `core_boundary_polylines(shape, params, voxel)` extracts the phi=0 initial
  core outline for any shape (skimage find_contours) -- used by CSV export.

## Performance
- Hot loop is `SimulationState.step`: marching cubes
  (`compute_burning_surface_profile`, ~2x/step) and EDT `reinitialize`
  dominate. The start-of-step burning-surface profile is cached from the
  previous step's end-of-step measurement (`self._cached_profile`) -- same
  phi (front not yet advanced) and same mask (`_combined_mask(t+dt)` ==
  `_combined_mask(t_next)`), so it is bit-identical. Halves marching-cubes
  calls, ~26% faster. If you change when phi is measured/mutated relative to
  the cache set/read points, re-verify bit-identically (cached vs a subclass
  that forces `_cached_profile = None` each step).
- Bit-identical regression is `tests/test_3d_regression.py` against
  `tests/golden/baseline_3d_bates*.csv` (regenerate with
  `tools/gen_3d_baseline.py`; cases in `tests/baseline_cases.py`).
  The old `test1/motor_data.csv` is a superseded Step-3-era artifact
  (predates the c*/loss chain and the igniter) — do not compare against it.

## Tests
`test1/tests/test_star_geometry.py`, `test_new_grains.py`, `test_mask_grains.py`,
`test_conical_grain.py` — run after any grain_shapes change.
