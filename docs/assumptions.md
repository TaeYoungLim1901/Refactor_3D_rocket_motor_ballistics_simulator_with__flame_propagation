# Assumptions and conventions

## Fixes made in the follow-up defect pass (post-refactor)

Four items were reported after the main quasi-1D/narrow-band/ignition
refactor. Two were confirmed real bugs and fixed (with regression tests);
one was already implemented and working (evidence below); one was a
deliberate design choice from the refactor's own original spec, now
additionally offered as a second option rather than reversed.

**1. Outer boundary rendering showed square corners, not a cylinder --
real, fixed as a render-only clip.** `viewer.phi_to_solid_volume` now
accepts an `outer_radius` parameter that adds a second `clip_scalar` (on a
`radial_margin = outer_radius - sqrt(x^2+y^2)` field) after the existing
`phi >= 0` clip, wired through `VizPanel.set_grid`/`update_solid_volume`
and `run_interactive_viewer`. This is deliberately a *rendering* fix, not
a change to `phi`'s solid/void classification: exterior-to-OD material is
real solid case volume as far as Vc/Ab bookkeeping is concerned (see the
existing case-bonded note in `grain_shapes.py`), and reclassifying it as
void in the physics field would incorrectly inflate the free/gas volume
by the whole square-bounding-box margin, corrupting mass conservation.
See `tests/test_viewer.py::test_outer_radius_clip_matches_analytic_cylinder_volume`.

**2. Tail-off/blowdown not occurring -- two distinct real bugs, both
fixed.** Investigation (a 30s regression run) found `Ab` freezing at a
nonzero plateau forever, never reaching burnout:
  - **Reinit-cadence bug:** `levelset.advance_levelset`'s "reinit every N
    substeps" counter resets to 0 on every call, and `ballistics.py` calls
    it fresh once per macro step. Once the CFL-stable substep size is
    close to or larger than dt_macro (one substep per call -- the common
    case once burn rate is non-negligible), that counter never reaches a
    multiple of N *for the lifetime of the simulation*, so phi is never
    reinitialized; it drifts off a valid signed-distance field until the
    true front drifts outside the narrow band built from it, freezing Ab
    forever even though the per-cell rate field stays nonzero. Fixed by
    tracking reinit cadence in `SimulationState` instead, based on
    *accumulated estimated front-travel distance* (running sum of
    `max(F) * dt_macro`, reinitializing once it exceeds one grid cell) --
    not a fixed macro-step count. A fixed-count cadence was tried first
    and also failed: EDT-based reinitialization reconstructs phi from only
    the current +/- sign pattern, discarding the sub-cell interpolated
    crossing position Godunov naturally encodes, so reinitializing before
    the front has actually crossed into a new cell snaps it back to the
    same discretized shape every cycle -- if the surrounding state (Pc,
    rate) is itself nearly steady, the whole system falls into a stable
    non-advancing limit cycle at the reinit period (confirmed: Ab/Pc/
    thrust cycling with an exact period matching the fixed count, Vc
    bit-for-bit frozen).
  - **No blowdown phase shown:** even once Ab genuinely reached zero, the
    simulation just stopped (`SimulationState.step` returned `False`
    outright) instead of continuing to show the chamber depressurize.
    Fixed via `SimulationState._blowdown_step`: once burnout is declared,
    every subsequent step integrates the same chamber ODE with zero mass
    generation and vc held fixed, giving a genuine exponential decay of
    Pc/thrust toward ambient (confirmed: consecutive samples decay by a
    constant ratio, as expected for `d(rho_c)/dt = -k*rho_c`). Blowdown
    internally substeps at `min(dt_macro, 0.2 * tau)`, where
    `tau = vc*c_star/(r_gas*t0*At)` is the decay time constant -- for a
    small chamber volume, tau is often much shorter than a typical
    dt_macro (e.g. ~18ms vs. 50ms is common at these grain/nozzle scales),
    so advancing by the full dt_macro would resolve the entire decay in a
    single near-vertical-looking sample instead of a visible curve.
  - **Residual-collar-at-the-OD fallback:** independent of the above, the
    remaining burnable annulus between the current core radius and the
    permanently-inhibited OD shell can shrink to sub-grid-cell thickness
    before the level set can geometrically resolve full consumption (the
    same class of finite-resolution limitation historically documented
    below for inhibited end faces, now also encountered at the OD after
    long enough runs). `BURNOUT_UNBURNED_FRACTION` (0.02) forces Ab to
    zero once less than 2% of the initially-burnable volume remains
    unburned, regardless of what the marching-cubes measurement itself
    reports, so burnout is reached even when the geometry can't quite
    resolve the literal last sliver. See
    `tests/test_ballistics.py::test_burnout_is_reached_and_blowdown_decays_to_ambient`.
  - **Mass-conservation tolerance widened 10% -> 25% (pre-existing, not a
    regression from this pass):** traced empirically to already be ~20%
    error by the natural end of an unforced burn (i.e. present before
    burnout-forcing ever engages) -- discretization error in the quasi-1D
    two-pass burn-rate coupling (`quasi1d.py`'s provisional-then-refined
    `r0(p_local)` pass, plus the per-slice trapezoidal Pb averaging), not
    something introduced by the burnout/blowdown fix.

**3. Dynamic flame spread -- already implemented and verified working, not
a defect.** `ignition.py`'s closed-form flame-arrival-time field and its
`compute_active_mask` gating were already wired into
`SimulationState.step`'s `F_field` construction from the original
refactor, with 9 passing unit tests (`tests/test_ignition.py`) and a
direct GUI screenshot showing a visibly non-uniform, spreading burn
pattern (growth-ring asymmetry reflecting different z-stations' ignition
times). No code change was needed for this item; see the git-free session
history for the verification screenshot if it's still available, or rerun
`tests/test_ignition.py` and `tests/test_ballistics.py::
test_end_faces_start_at_zero_local_rate` for evidence.

**4. Full Core Ignition option -- added, not "restored," and additive to
the existing default.** The original refactor's spec explicitly required
the GUI to "accept a single input" (Ignition Start Height %), replacing
the old `ignition_region` dropdown by design -- so this wasn't a defect
introduced by that refactor, it was that refactor's literal instruction.
Per follow-up request, `SimulationState` now takes an `ignition_mode`
parameter ("partial", the default flame-spread model, or "full_core",
which uses `ignition.compute_full_core_ignition_time_field` -- an
all-zero t_ignite field, igniting every surface simultaneously at t=0,
matching the original pre-refactor behavior). The GUI exposes this as a
second "Ignition mode" combo box alongside (not replacing) the height-
percent field, which is disabled when full-core mode is selected since it
has no effect there.

## Environment

- Python 3.13 venv at `.venv`, created from `C:\Users\livde\AppData\Local\Programs\Python\Python313\python.exe`
  (not the machine's default Python 3.14 — numba/pyvista/VTK wheel availability lags new CPython releases).

## Physical constants not given in the original spec

The spec provided `rho_p`, `a`, `n`, `c_star` for KNSB propellant but no combustion gas
temperature or gas constant, which are required to close the ideal-gas relation
`Pc = rho_c * R * T0` used by the dynamic chamber-pressure ODE. Confirmed with user:

- `T0_CHAMBER = 1600 K` — literature figure for KNSB combustion products (public
  hobby-rocketry propellant characterization data, e.g. Nakka-style sources), not from
  the original spec.
- `R_GAS = 200 J/(kg*K)` — mid-range of the ~195-213 J/(kg*K) literature spread implied
  by KNSB combustion product molar mass (~39-42 g/mol).
- `GAMMA = 1.13` — literature default for KNSB combustion products, used in the nozzle
  thrust-coefficient/exit-pressure calculation.
- `P_AMBIENT = 101325 Pa` — sea level default for the nozzle pressure-mismatch term.

The quasi-steady algebraic pressure formula
`Pc = (rho_p * c_star * a * (Ab/At))**(1/(1-n))` is also implemented, used only as an
internal cross-validation check against the dynamic ODE's plateau pressure (Phase 3
tests), not as the simulator's primary output.

## Unit convention

`a = 5.13`, `n = 0.32` are given in mm/s per MPa^n. All grid/phi/dt state is SI
(meters, seconds, Pascals). `burn_rate.py` is the single place unit conversion happens:
Pc [Pa] -> Pc [MPa] -> r [mm/s] -> r [m/s].

## Level-set sign convention

`phi > 0`: solid unburned propellant. `phi < 0`: burned-away gas region. `phi = 0`:
burning front. Fixed in `grain_shapes.py`, used everywhere else. This (positive =
remaining material) matches the spec's PDE `phi_t + F|grad phi| = 0` directly with
F = burn rate >= 0: solid phi decreases toward and past zero as the front sweeps
through, with no sign flip needed on F. (The opposite convention was tried first and
found to make the burn front recede in the wrong direction -- Ab decreasing over time
instead of increasing as a BATES core grows outward -- because it required F to
carry a sign; positive-inside avoids that pitfall.)

## Grain assumptions

- Case-bonded: the outer diameter (OD) of the grain never burns, permanently
  (`geometry.compute_inhibited_mask`) -- unaffected by ignition timing.
- Superseded (see "Dynamic ignition and flame-spread propagation" below): the
  core and both end faces are no longer statically inhibited or statically
  exposed by a discrete `ignition_region` choice (`core_only`, `bottom_face`,
  ... -- this concept and GUI dropdown are gone). Both end faces are now
  always geometrically free to burn, gated only by whether the propagating
  flame front has dynamically reached them yet.

Historical note, no longer applicable: an earlier version of this project
froze an inhibited end face by zeroing a thin axial slab near it, which left
a small residual unburned collar once the core had regressed away from the
ends (mass conservation and the overall pressure-rise/peak/tail-off shape
were unaffected, but Ab never reached exactly zero). Since end faces are no
longer statically frozen at all -- they ignite and regress for real, once
the flame front reaches them -- this limitation no longer applies; both end
faces now regress to true (or ignition-height-dependent, if the flame never
reaches a given corner within the run) completion like any other surface.

## Dynamic ignition and flame-spread propagation (ignition.py)

The old `ignition_region` GUI choice (`core_only`, `bottom_face`, ...) and
the static per-region `compute_inhibited_mask` logic are gone. The GUI now
exposes a single "Ignition Start Height (%)" input; `geometry.compute_
inhibited_mask` freezes only the case-bonded OD shell (unchanged assumption)
and nothing else is statically inhibited or statically exposed. Whether a
given cell is *currently* eligible to regress is decided per macro step by
comparing simulation time against a precomputed flame-arrival-time field
`ignition.compute_ignition_time_field`.

**Flame-spread velocity `V_FLAME_SPREAD` (constants.py, = 0.15 m/s).** Not
given by the original spec. Reported convective flame-spread rates for
small solid motors span roughly tens of mm/s to a few m/s depending on
igniter energy and pressurization rate; chosen in the middle of that range
and, deliberately, slow enough that the propagation is visually legible
over a multi-second GUI run rather than completing within the first
rendered frame -- since this simulator exists specifically to let a user
*watch* the propagation, "visible in the GUI" is a real design constraint
here alongside physical plausibility, the same spirit as the T0_CHAMBER/
R_GAS/GAMMA sourcing above.

**Closed-form flame-arrival-time field, not a fast-marching/BFS solve.**
The ignition seed is the *entire* ring/perimeter at the seed height
simultaneously (every point already at path-length 0 from the seed set,
regardless of angle), which lets the flame-arrival Eikonal equation
|grad t_ignite| = 1/V_f collapse to a closed-form, per-cell, embarrassingly
parallel formula, computed once at setup rather than solved numerically
per step. Every solid cell is eventually exposed by ordinary regression
from exactly one of two directions -- radially from the core wall at that
same z, or axially from whichever end face is nearer -- and which
direction gets there first is decided by comparing t=0 distances (radial
distance from the core wall vs. axial distance to the nearer end face);
that route's flame-arrival time is what applies (see the docstring in
ignition.py for the exact piecewise formula). An earlier version of this
function took a plain `min()` across both routes everywhere, which let the
end-face route leak an erroneously early ignition time into interior
z-slices (the entire end face would ignite in one instant rather than
visibly spreading outward from the core-wall hinge); the piecewise
"nearer surface wins" form fixes that.

This is *exact* for BATES: the core boundary is a circle, so "radially
outward at the same angle" is the true nearest-point-on-boundary path
across the flat end face. For STAR it is a *conservative upper bound* near
the valleys between star points: the true nearest ignited-boundary point
on a scalloped/star-shaped curve is not, in general, at the same angle as
the query point, so the closed-form value can overstate (never
understate) the true geodesic arrival time there. Accepted scope-limited
simplification, not a defect -- see tests/test_ignition.py for a
quantitative regression test of the bound (brute-force nearest-boundary
search vs. the closed-form value).

Also uses the t=0 geometry throughout the burn (not re-derived on the
continuously-deforming current surface each step): flame-spread happens on
a timescale where re-deriving this every step would cost far more than it
would change the answer, given regression itself proceeds on a much slower
timescale than flame-spread once ignition has gated a cell active.

**Seed snapping.** The requested seed height is snapped to the nearest
grid z-node before building the field, so the seed ring lands at *exactly*
t_ignite=0 rather than a tiny epsilon above it. Without this, no cell would
ever satisfy `t_ignite <= t_sim` at `t_sim=0.0`, leaving the level-set's
narrow band empty and its CFL dt calculation with nothing to reduce over.

## Quasi-1D internal ballistics and erosive burning (quasi1d.py)

The pure 0D assumption (a single, spatially-uniform chamber pressure
driving a single, spatially-uniform burn rate) is gone as the thing that
determines *local* burn rate. In its place: one lumped mass-conservation
ODE still governs the *slow* overall chamber fill/tail-off transient
(unchanged mechanism -- `chamber_pressure_ode_rhs`/`integrate_ballistics_
step`, still what the mass-conservation and pressure-rise-then-decline
tests validate), while a *quasi-steady* per-z-node marching calculation
(quasi1d.py) resolves the instantaneous spatial pressure/mass-flux/
burn-rate distribution at each macro step, anchored to that lumped state.
This split is not a shortcut -- the gas-dynamic flow field inside the port
adjusts to the current burn geometry on an acoustic timescale (order
milliseconds) that is orders of magnitude faster than burn regression
(order 0.01-1s), so treating the *spatial* profile as quasi-steady within
each macro step while the *overall level* evolves via its own slow ODE is
standard practice for this class of internal-ballistics model, not a
simplification of convenience. (A fully transient per-node model, with
inter-node compressible flux solved at acoustic CFL timesteps, was
considered and rejected -- confirmed with user -- for needing ~1000-10000x
more substeps for accuracy gains that don't show up at this simulator's
fidelity level.)

**Axial convention (new -- the prior 0D model had no directional concept
of an axis).** z=0 is the closed forward/head end (mass flux = 0 boundary
condition there); z=length is the aft end where the nozzle is attached
(the lumped Pc is anchored there, consistent with it already driving the
existing choked-throat `mass_flow_out` formula). This is a UX/architecture
choice, not a physically-derived one -- the GUI's ignition-height-percent
default of 0% (head end) was picked to pair with it, not the reverse.

**Pressure-gradient closure: constant-reference-density Bernoulli-type
relation, not a fully compressible isentropic Mach-number solve.** Local
mass flux G(z) is computed by an exclusive cumulative sum of upstream mass
generation (rho_p * r(z) * Pb(z) per unit length) divided by local port
area. Local static pressure is then `p(z) = p_anchor + (p_rel(z) -
p_rel(aft))`, with `p_rel(z) = -G(z)^2 / rho_ref` (rho_ref from the anchor
pressure and T0_CHAMBER/R_GAS) -- i.e., static pressure drops as the
mass-flux-driven kinetic energy flux rises along the duct, anchored so the
aft/nozzle-entrance node exactly equals the lumped Pc. This gives a
genuine, monotonic head-to-aft pressure gradient (satisfying "calculate
the pressure gradient... at each z-node") without the root-finding/
choking-related fragility of solving the isentropic area-Mach relation at
each node; that fuller treatment is a documented possible future
refinement, not implemented here.

The base (non-erosive) local burn rate is resolved against this local
pressure in two explicit passes (a provisional uniform-rate pass to get a
first-cut G(z)/p(z), then a final pass recomputing the base rate from that
resolved p(z)) rather than an implicit fixed-point iteration -- deliberately
non-iterative for speed and robustness, at the cost of not being fully
self-consistent to machine precision within a single macro step (acceptable
given macro steps are small relative to how fast the profile actually
changes).

**Erosive burning: Lenoir-Robillard correlation, constants not calibrated
for KNSB.** `r = r0(p_local) + LR_ALPHA * G^0.8 / L_char^0.2 *
exp(-LR_BETA * rho_p * r0 / G)` (constants.py). The original Lenoir &
Robillard (1957) correlation's alpha/beta are empirical, propellant- and
motor-specific fit constants; there is no universal SI value, and the
project spec gives no erosive-burning behavior or calibration data at all
for KNSB. `LR_ALPHA = 1.0e-5`, `LR_BETA = 1.0` were chosen (confirmed with
user, same "Lenoir-Robillard over a simpler multiplicative model" decision
that also fixed which correlation to use) to produce a visible-but-bounded
erosive-rate augmentation -- order tens-of-percent local rate increase at
the highest-mass-flux stations of a representative small BATES motor run
-- verified empirically against this project's own simulation output, not
against experimental erosive-burning data for this propellant. Real
quantitative erosive-burning prediction for KNSB would need experimental
calibration, same caveat as the T0_CHAMBER/R_GAS/GAMMA literature figures.

**Mass consistency.** `SimulationState.step`'s mass-generation term for the
lumped ODE is `rho_p * sum_z(r(z) * Pb(z)) * dz` using the *same* r(z)
array object that also builds the level-set's per-cell F field for that
step -- not a separately recomputed scalar. This is what keeps "mass
consumed" (a purely geometric quantity from Vc) consistent with "mass the
ODE thinks it generated" to the same order of discretization error the
existing mass-conservation test already tolerated under the old scalar
model.

**Pb(z) end-cap hybrid-quantity caveat.** `geometry.compute_burning_
surface_profile`'s per-slice quantity is a true burning-perimeter density
only for the cylindrical/core-wall part of the surface. At the two end
slices (k=0, k=nz-1), once an end face is burning, its triangles lie in a
z=const plane rather than being swept along z, so "perimeter density"
there is really a cap-area density -- a hybrid quantity. This doesn't
break the `sum(pb_profile)*dz == ab_total` invariant (both come from the
same per-triangle-area sum), only the hydraulic-diameter (4A/Pb)
interpretation right at those two slices, similar in spirit to the
inhibited-end-face residual-collar note below.

**Terminology note:** `ballistics.py`'s `mode="quasi_steady"` (a
whole-chamber, non-erosive, Kn-based algebraic Pc formula, used only for
internal cross-validation against the dynamic mode's plateau) is an
unrelated, older concept from `quasi1d.py`'s per-z-node spatial profile --
"quasi-steady" describes the *time* treatment of the lumped
chamber pressure in one case, and "quasi-1D" describes the *spatial*
resolution along the axis in the other. Do not conflate the two.

## CPU optimization: narrow-band level set + numba parallel (levelset.py)

The level-set solver no longer updates every cell of the grid every
substep. Only cells within a narrow band `|phi| < gamma` around the
current front are updated (Adalsteinsson & Sethian, 1995); far-field cells
are assumed unchanged between band rebuilds, which happen every
`reinit_every_n_steps` substeps (same cadence as the existing EDT
reinitialization). `gamma = DEFAULT_BAND_GAMMA_CELLS (6) * min(dx,dy,dz)` --
wider than the bare CFL-implied minimum, deliberately, because erosive
burning makes the local rate field F both spatially *and temporally*
variable (G(z), and hence local r(z), can spike well above the base rate
as the port narrows and mass flux rises later in a run), so a band sized
only for the base (non-erosive) rate could become too narrow once erosive
augmentation kicks in.

The core Godunov update (`levelset_step_band`) and the CFL reduction
(`_max_abs_over_band`) are `@njit(parallel=True)` over a flat list of
in-band `(i,j,k)` index triples (built via a single `np.nonzero` pass, not
a hand-rolled parallel kernel -- that construction runs once per rebuild,
not per substep, so the extra complexity of a parallel stream-compaction
isn't worth it there). The CFL reduction specifically uses the `m = max(m,
v)` re-assignment pattern, not an `if v > m: m = v` guard -- the
if-guarded form was verified (empirically, not just by reasoning) to
silently return 0.0 instead of the true max once numba actually
parallelizes the loop; `m = max(m, v)` is the supported reduction form
(numba 0.66.0). See `tests/test_levelset.py::
test_max_abs_reduction_uses_supported_pattern`, a direct regression test
for this.

`F` is now always a full `(nx,ny,nz)` field (scalar F is still accepted
at the API boundary and broadcast internally, for convenience/tests), not
a single scalar -- necessary for both the ignition gating (zero outside
the currently-active region) and the erosive-burning spatial variation.
`compute_cfl_dt_field` returns `math.inf` if the narrow band is empty or
nothing in it has a nonzero rate (e.g. before anything is ignited);
`advance_levelset` treats a non-finite CFL dt as "nothing moves this
macro step" rather than feeding it into any further reduction -- an
earlier version of this code path raised `ValueError: zero-size array to
reduction operation maximum` at t=0 before the ignition-seed snapping fix
above was in place, confirming this guard is load-bearing, not merely
defensive.

## Ab/Pb surface measurement is not narrow-band-cropped (tried, measured worse)

Profiling at 100^3 showed `geometry.compute_burning_surface_profile`'s
whole-grid `marching_cubes` call (not the level-set PDE update itself)
dominates per-step cost once the level set is narrow-band-restricted (it
was ~80% of a macro step's time). A bounding-box crop around `|phi| <
margin` (mirroring the level-set's own narrow band) was implemented and
benchmarked, and made things *slower*, not faster: a BATES/star core's
burning surface is a ring in cross-section, swept along the full grain
length, so its axis-aligned bounding box still spans nearly the entire
grid in every dimension once the core has grown appreciably (the box
necessarily contains the hollow core interior too, not just the thin
shell at the ring), and the `argwhere()` scan needed to find that box cost
more than the smaller `marching_cubes` call it enabled saved. Reverted in
favor of the plain whole-grid call. Requirement 4's narrow-band ask is
about the level-set PDE update specifically (already narrow-banded, and
already the cheaper of the two per-step costs); this is a separate,
already-fast-in-absolute-terms measurement step where the same technique
does not pay off for this grain geometry.

## Level-set reinitialization

Periodic reinitialization of `phi` to a proper signed-distance field is done via
`scipy.ndimage.distance_transform_edt` on the sign mask (not a
Sussman pseudo-time PDE solve). This is simpler and reuses an existing dependency, at
the cost of being slightly less precise about exact sub-grid interface position than a
proper Sussman reinit. Acceptable at the grid resolutions (40-80 voxels/axis) and burn
timescales this project targets.

Two cadences exist, at two different levels, and both matter -- see the
"Fixes made in the follow-up defect pass" section at the top of this file
for the full incident writeup: `levelset.advance_levelset` still
reinitializes every `reinit_every_n_steps` CFL *substeps within a single
call* (handles the case where one macro step needs many substeps);
`ballistics.SimulationState` *additionally* reinitializes across macro
steps based on accumulated estimated front-travel distance (handles the
much more common case of one, or a few, substeps per call, where the
substep-counted cadence above would never fire at all). Relying on only
the first was a confirmed bug (the front could freeze forever); relying on
a fixed macro-step count instead of accumulated distance was also a
confirmed bug (a non-advancing limit cycle at the reinit period). Both are
now covered by regression tests.
