# Cross-Engine Validation Report (교차 엔진 검증 보고서)

`docs/parity_report.md` proves the `0d_qs` engine reproduces **openMotor** to
round-off. This report answers the *other* question a reviewer will ask: do the
two discretizations we built ourselves — the 0D regression engine (`0d_ode`) and
the 3D level set (`3d`) — agree with **each other** on the same motor, and where
they disagree, is every disagreement a *defended claim* rather than an error?

Reproduce every number here with:

```
python tools/cross_engine_sweep.py [--voxel 1.0] [--shapes ...]
```

## Method (방법)

- One 60 mm OD × 100 mm grain per shape, all nine 3D-capable geometries.
- Throat auto-sized per shape from the 0D regression's **peak** burning area at
  Kn = 320, so every shape runs the same mid-tab pressure regime (~3.5–4 MPa on
  Nakka KNSB) — deviations are comparable across shapes instead of being
  functions of whatever Ab each shape happens to have.
- Assumptions aligned: igniter mass 0, 3D ignition `full_core` (the 0D model's
  implicit assumption — everything alight at t = 0), same nozzle chain, same
  η_c\* = 0.976. Both engines carry the conservative (ρ_p − ρ_c) chamber source,
  so the openMotor-approximation offset (§5 of the parity report) is *absent*
  from this comparison by construction.
- Burn time compared with openMotor's own criterion applied identically to both
  engines (last sample with thrust ≥ 0.1% of peak); raw end times are not
  comparable because the 3D engine appends a blowdown tail to ambient.

## Results — 1.0 mm voxel (기준 해상도)

| shape | ΔPc_peak | ΔIt | 3D mass ledger | consumed/load | sliver |
|---|---|---|---|---|---|
| **bates** | **+0.8%** | −3.6% | 0.997 | 0.982 | 3.8% |
| **conical** | **+0.8%** | **−0.4%** | 1.001 | 1.004 | 1.6% |
| **moon** | **−0.8%** | **+1.1%** | 1.012 | 1.000 | 2.1% |
| star | −13.0% | −7.9% | 0.990 | 0.933 | 8.7% |
| finocyl | −15.1% | −9.4% | 0.989 | 0.929 | 9.1% |
| xcore | −10.5% | −6.1% | 0.999 | 0.931 | 8.9% |
| rodtube | −12.8% | −5.9% | 0.986 | 0.969 | 5.1% |
| cgrain | −13.0% | +2.0% | 1.017 | 1.001 | 1.9% |
| dgrain | +13.8% | +4.7% | 1.031 | 1.000 | 2.0% |

(Δ = 3D relative to `0d_ode`; ledger = `mass_balance_ratio`, want ~1.)

## Findings (판정)

### 1. The core physics agrees to ≤1% — bates / conical / moon

Three shapes whose features the 1 mm grid fully resolves put the two engines
within **±0.8% on peak pressure**. These three span a circular core, a z-varying
analytic 3D SDF, and an off-center map-based port — i.e. all three geometry
pipelines. This is the number that validates the chamber model, the burn-rate
chain and the Step-7.5 boundary condition simultaneously, because the two
engines share **none** of their geometry code.

### 2. The thin-fin gap is the sliver model, and it is deliberate — star / finocyl / xcore / rodtube

Geometry-only comparison (constant burn rate, no chamber, no sliver removal)
shows the 3D burning area tracking the 0D map to **−2 … −5% through 70% of the
web** on these shapes; the engine-level impulse gap instead tracks the *sliver
fraction* almost one-for-one (star: 9.5% of the load written off ↔ −8.6%
impulse). Voxel refinement confirms the split:

| star | 1.0 mm | 0.7 mm | 0.5 mm |
|---|---|---|---|
| ΔPc_peak | −13.0% | −11.9% | −11.5% |
| ΔIt | −7.9% | −8.5% | −8.6% |
| sliver | 8.7% | 9.4% | 9.5% |
| ledger | 0.990 | 0.998 | 0.999 |

The *resolution-driven* part shrinks; the *sliver* part does not, because it is
not an error: the 3D engine removes an isolated solid fragment below 2% of the
load as structurally failed (a thin fin web in a 1500 K, 4 MPa chamber breaks up
rather than burning at its own tiny surface — `GrainState3D.consume_slivers`),
while the 0D engines burn every sliver to completion, as openMotor does.

**The two engines therefore bracket reality on thin-fin shapes**: 0D is the
optimistic bound (all sliver mass burns), 3D the conservative one. Real motors
expel sliver fragments; the truth is in between and closer to which bound
depends on the propellant's mechanical properties, which this program does not
model. The GUI now prints the written-off sliver mass in Statistics so the user
reads delivered ISP against the mass that actually burned — a silent 9%
write-off is not acceptable in a public tool.

### 3. The slab-breakthrough gap converges — dgrain (and cgrain, xcore endgame)

D-grain was the sweep's red flag: the only positive deviation, and a mass
ledger (1.031) outside the documented [0.983, 1.010] band. Refinement:

| dgrain | 1.0 mm | 0.7 mm | 0.5 mm |
|---|---|---|---|
| ΔPc_peak | +13.8% | +10.7% | **+3.3%** |
| ΔIt | +4.7% | +3.3% | **+1.6%** |
| ledger | 1.031 | 1.038 | **1.006** |

It converges — non-monotonically at coarse voxels (whether the flat chord face
lands on or between grid planes is a rounding accident, the same class as the
Step-7.5 non-monotonicity) but decisively. The mechanism is *coherent
breakthrough*: the D-grain's entire flat face reaches the case wall
simultaneously along a line, the worst case for a voxelized front (the same
class as the documented moon-burner endgame sawtooth). Not a defect; a
resolution requirement.

**Guidance**: for slot-to-wall and thin-fin geometry, use a voxel ≤ 1/5 of the
smallest feature (fin width, fillet, terminal web). The default 1 mm is
adequate for BATES-class ports; it is *marginal* for a 4 mm fin.

### 4. Peaks at ignition are transient-dominated — cgrain / dgrain

Both slot-to-wall shapes are regressive (peak at ignition), so their peak-Pc
comparison measures the two engines' *startup transients* (seed pressure
conventions, first-step ordering) more than their geometry; their **impulse**
agrees to +2 … +5% at 1 mm and +1.6% at 0.5 mm. Compare integrals, not first
samples, on regressive grains.

### 5. Incidental defect found and fixed

The sweep's setup work exposed one real bug: the flame-spread seed snapped to
the nearest grid node *including the aft overshoot node* past z = L, making the
aft hinge time negative (−3 ms at a 100% seed height). Fixed (snap restricted
to nodes on the grain), regression-tested, bit-identical for every seed that
already snapped inside — which includes all goldens.

## Standing caveats a reviewer should know (한계 — 선제 공개)

- **Erosive burning is a flag, not a claim**: Lenoir–Robillard coefficients are
  uncalibrated placeholders; default OFF; no published KNSB fit found.
- **Sliver failure threshold (2% of load) is a modeling choice**, not a
  measured material property. Its *consequences* are now visible (Statistics)
  and bounded by the 0D engines.
- **The flame-spread speed (0.15 m/s) is an order-of-magnitude constant**
  chosen inside the literature range; it shapes the startup transient only.
- Tab-boundary crossings (e.g. 3.79 MPa on Nakka KNSB, where n jumps −0.0145 →
  0.5245) amplify small Ab differences asymmetrically; comparisons made near a
  boundary look worse than the geometry warrants.
- No comparison against *measured* thrust curves ships with this repository.
  The characterization module (`ext/characterize.py`) exists precisely so a
  user can fit (a, n, η_c\*) from their own static fire; published-motor
  validation is future work and requires trustworthy geometry data we declined
  to reconstruct from memory.
