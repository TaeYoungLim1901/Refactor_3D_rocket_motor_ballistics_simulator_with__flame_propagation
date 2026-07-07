# rocket_sim core physics — editing rules

## Do not touch
- `levelset.py` `@njit` kernels (`levelset_step_band`, `_max_abs_over_band`).
- `geometry.py` marching-cubes A_b pipeline (`compute_burning_surface_*`).
- `quasi1d.py`, `ignition.py` internals (parameter pass-through is fine).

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
  blowdown tau — keep all three in sync.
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

## Tests
`test1/tests/test_star_geometry.py` — run after any grain_shapes change.
Regression baseline: `test1/motor_data.csv` (see test1/CLAUDE.md).
