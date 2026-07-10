# rocket_sim core physics — editing rules

## Do not touch
- `levelset.py` `@njit` kernels (`levelset_step_band`, `_max_abs_over_band`).
- `geometry.py` marching-cubes A_b pipeline (`compute_burning_surface_*`).
- `quasi1d.py`, `ignition.py` internals (parameter pass-through is fine).

## OPEN DEFECT: the chamber ODE is fed ~20% more mass than the grain loses
`integral(m_gen dt)` exceeds `rho_p * (V_solid(0) - V_solid(end))` by 21% at
the 1 mm default (1.14 at 1.4 mm, 1.33 at 0.5 mm — it gets WORSE with
resolution, so this is not a convergence error). Consequences: Pc, thrust and
total impulse are over-predicted; delivered Isp per kilogram of propellant
actually consumed reads 172 s where the model's own c*/Cf chain implies
139 s. Two measured contributions, both from the voxelized level set:
- `compute_burning_surface_profile` overestimates Ab by ~4% at t=0 (against
  the exact analytic BATES surface) and drifts to ~15% late in the burn. The
  t=0 bias does not shrink with voxel size (3.8 / 2.7 / 3.8% at 1.0 / 0.7 /
  0.5 mm): `build_grain_sdf` derives phi from an EDT of a voxel mask, so the
  isosurface is bumpy from the start; sign-only EDT reinit roughens it further
  as the burn proceeds.
- The front regresses ~8% slower than the commanded r (core radius advances
  9.08 mm/s where the burn-rate law asks for 9.86 mm/s + erosive).
Do not paper over this by rescaling m_gen. See docs/MASTER_PLAN.md Step 1.5.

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
  NOT in constants.py. `R_UNIVERSAL = 8314.0` deliberately matches openMotor's
  truncated value rather than CODATA. Tab boundaries use strict `<`, so a
  pressure exactly on one belongs to no tab and falls back to the nearest
  (lower tab wins ties) — openMotor's behavior, reproduced on purpose.
  `KNSB (legacy)` reproduces the old scalar constants exactly (R=200 round-
  trips through m = 8314/200); keep it that way or the goldens move.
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
