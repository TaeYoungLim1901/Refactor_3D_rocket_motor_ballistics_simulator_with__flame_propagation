"""Internal ballistics: a lumped chamber-pressure ODE (the slow overall
chamber fill/tail-off transient) coupled to a quasi-1D per-z-slice erosive-
burning model (the spatial pressure/mass-flux/burn-rate distribution),
itself coupled to the level-set burn area and a dynamic, flame-spread-gated
ignition field (ignition.py).

Two Pc closure modes for the lumped ODE (see docs/assumptions.md):
  "dynamic"       -- integrates rho_c via the given mass-conservation ODE and
                     Pc = rho_c * R * T0 (the project's primary/default mode),
                     with the ODE's mass-generation term now the *integral*
                     of the quasi-1D local burn-rate profile (quasi1d.py)
                     rather than a single scalar Ab*r(Pc).
  "quasi_steady"  -- algebraic Kn-based formula (whole-chamber, non-erosive),
                     used only as an internal cross-validation check against
                     the dynamic mode's plateau. Not to be confused with
                     quasi1d.py's per-z-node profile -- see that module's
                     docstring for the disambiguation.
"""

import math
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.ndimage import label

from rocket_sim import geometry, grain_shapes, ignition, levelset, nozzle, quasi1d
from rocket_sim.burn_rate import burn_rate_coefficient_si, saint_robert_si
from rocket_sim.constants import (
    GAMMA, IGNITION_PC, KNSB_A_MM_S_MPA, KNSB_CSTAR, KNSB_CSTAR_EFF, KNSB_N,
    KNSB_RHO_P, P_AMBIENT, R_GAS, T0_CHAMBER, V_FLAME_SPREAD,
)
from rocket_sim.propellant import (  # c_star_ideal re-exported for callers
    LEGACY_KNSB_NAME, c_star_ideal, get_propellant)

# The legacy KNSB coefficient in SI, so the module-level defaults below keep
# their historical values now that they are expressed in m/(s*Pa^n).
_LEGACY_A_SI = burn_rate_coefficient_si(KNSB_A_MM_S_MPA, KNSB_N)

# Reinitialize phi (EDT-based signed-distance cleanup) once the front has
# accumulated an estimated travel distance of about one grid cell, tracked
# here as SimulationState._reinit_progress_accum -- NOT on a fixed
# macro-step or substep count. Two distinct bugs motivate this, both
# confirmed by direct regression runs before this fix existed:
#
# 1. levelset.advance_levelset's own internal "reinit every N substeps"
#    counter resets to 0 on every call, and this function calls it fresh
#    once per macro step. Once the CFL-stable substep size is close to or
#    larger than dt_macro (one substep per call -- the common case once
#    burn rate is non-negligible), that internal counter never reaches a
#    multiple of N *for the lifetime of the whole simulation*, so phi is
#    never reinitialized at all; it drifts away from a valid
#    signed-distance field until the true front drifts outside the narrow
#    band built from it, freezing Ab at a nonzero plateau forever (no
#    burnout, no tail-off) even though the per-cell burn rate field stays
#    nonzero throughout.
# 2. A fixed-MACRO-STEP-COUNT reinit cadence (e.g. "every 5 macro steps")
#    is not sufficient either: EDT-based reinitialization recomputes phi
#    from *only* the current +/- sign pattern -- it has no notion of the
#    sub-cell interpolated crossing position Godunov updates naturally
#    encode (e.g. phi=+0.3 next to phi=-0.7 implies a crossing 30% into
#    that cell; EDT instead reconstructs +1*dx/-1*dx, discarding that
#    sub-cell offset entirely). When the front's per-cycle travel is
#    smaller than one grid cell (common: e.g. r=0.005 m/s * 5 steps *
#    dt_macro=0.05s = 1.25mm, less than a ~1.77mm cell at 40 voxels/axis),
#    no cell's sign has flipped yet, so reinit snaps phi back to the exact
#    same discretized shape every cycle -- and if the surrounding state
#    (pressure, rate) is itself nearly steady, the whole system falls into
#    a stable non-advancing limit cycle at the reinit period (confirmed:
#    Ab/Pc/thrust cycled with an exact 5-step period, Vc bit-for-bit
#    frozen, in a 30s regression run using this fixed-count approach).
#
# Accumulating estimated distance (running sum of max|F| * dt_macro) and
# only reinitializing once it exceeds one grid cell sidesteps both: reinit
# cannot fire before genuine, non-erasable (already sign-flipped) progress
# has actually occurred, regardless of how the burn rate varies over time.
# See docs/assumptions.md.


@dataclass
class ChamberState:
    rho_c: float
    pc: float


def mass_flow_out(pc, At, c_star=KNSB_CSTAR, cd=1.0):
    """m_dot_out = Cd * Pc * At / c* (generalized with a discharge
    coefficient; Cd = 1 preserves the original expression)."""
    return cd * pc * At / c_star


def mass_flow_gen(rho_p, ab, r):
    return rho_p * ab * r


def pressure_quasi_steady(ab, At, rho_p=KNSB_RHO_P, a_si=_LEGACY_A_SI,
                           n=KNSB_N, c_star=KNSB_CSTAR, cd=1.0):
    """Closed-form quasi-steady Pc solving rho_p*Ab*r(Pc) = Cd*Pc*At/c_star,
    using the burn-rate law's power-law form (a_si in m/(s*Pa^n)). This is
    also openMotor's whole-chamber closure, so it is the seed of the coming
    0D engine. Validation-only here (see module docstring); the dynamic mode
    is the simulator's primary output. Whole-chamber and non-erosive by
    design (see docs/assumptions.md)."""
    if ab <= 0.0 or At <= 0.0:
        return 0.0
    kn_term = rho_p * ab * a_si * c_star / (cd * At)
    return kn_term ** (1.0 / (1.0 - n))


def chamber_pressure_ode_rhs(t, y, m_gen_total, At, vc, c_star, r_gas, t0, cd=1.0,
                              v_dot=0.0):
    """d(rho_c)/dt for a chamber whose gas volume grows at the constant rate
    `v_dot` (the solid the burning surface vacates, m^3/s).

    The conserved quantity is the gas MASS, not its density:

        d(rho_c * Vc)/dt = m_gen_total - m_out       Vc(t) = vc + v_dot * t

    so, expanding the product and dividing by Vc(t),

        drho_c/dt = (m_gen_total - rho_c*v_dot - m_out) / (vc + v_dot*t)

    The `- rho_c * v_dot` is the gas already in the chamber expanding into the
    volume the grain gave up; with m_gen_total = rho_p*Ab*r it turns the source
    into Sutton's (rho_p - rho_c)*Ab*r. Dropping it does not merely neglect a
    term -- an engine that then advances Vc between steps at fixed rho_c carries
    that term with the WRONG SIGN, feeding the chamber rho_c*dVc/dt of gas from
    nowhere. That was this module until Step 4.5, and it ejected 0.773% more
    mass than the grain generated.

    `v_dot = 0.0` reduces this bit-for-bit to the form it replaced, and is what
    `_blowdown_step` passes: with the grain consumed, Vc really is constant.
    """
    rho_c = max(y[0], 0.0)
    pc = rho_c * r_gas * t0
    m_out = mass_flow_out(pc, At, c_star, cd)
    return [(m_gen_total - rho_c * v_dot - m_out) / (vc + v_dot * t)]


def integrate_ballistics_step(rho_c0, m_gen_total, ab, At, vc, dt, mode="dynamic",
                               rho_p=KNSB_RHO_P, c_star=KNSB_CSTAR,
                               r_gas=R_GAS, t0=T0_CHAMBER,
                               a_si=_LEGACY_A_SI, n=KNSB_N, cd=1.0, v_dot=0.0):
    """Advance the chamber state by dt, holding ab/vc/m_gen_total fixed at
    their already-updated (post level-set-step) values for this substep.

    m_gen_total: rho_p * sum_z(r(z)*Pb(z))*dz from quasi1d.py's resolved
    per-slice profile -- this is what mode="dynamic"'s ODE integrates (not
    recomputed from a scalar r(Pc) inside the ODE, since that would only be
    consistent with the old pure-0D model). ab is still used by
    mode="quasi_steady", which has its own separate, non-erosive whole-
    chamber algebraic formula.

    v_dot: rate of growth of the gas volume over this step, m^3/s. At the
    default 0.0 `vc` is simply the (constant) gas volume; otherwise `vc` is its
    value at the START of the step and vc + v_dot*dt is its value at the end.
    """
    if mode == "quasi_steady":
        pc = pressure_quasi_steady(ab, At, rho_p=rho_p, a_si=a_si, n=n, c_star=c_star, cd=cd)
        rho_c = pc / (r_gas * t0)
        return ChamberState(rho_c=rho_c, pc=pc)

    if mode != "dynamic":
        raise ValueError(f"unknown mode: {mode!r}")

    if vc <= 0.0:
        return ChamberState(rho_c=0.0, pc=0.0)

    sol = solve_ivp(
        chamber_pressure_ode_rhs, [0.0, dt], [rho_c0],
        args=(m_gen_total, At, vc, c_star, r_gas, t0, cd, v_dot),
        method="RK45", rtol=1e-6, atol=1e-9,
    )
    rho_c = max(float(sol.y[0, -1]), 0.0)
    return ChamberState(rho_c=rho_c, pc=rho_c * r_gas * t0)


# Once fewer than this fraction of the initially-burnable volume remains
# unburned, Ab is forced to 0 (burnout declared) regardless of what the
# level-set/marching-cubes measurement itself reports. This is not a
# cosmetic threshold: the remaining burnable annulus/collar can shrink to
# sub-grid-cell thickness against the permanently-inhibited OD shell before
# the level set can geometrically resolve full consumption (the same class
# of finite-resolution residual-collar limitation historically documented
# for inhibited end faces, encountered here at the OD after long enough
# runs) -- without this fallback, Ab can plateau at a small nonzero
# residual indefinitely instead of ever reaching zero. See
# docs/assumptions.md.
BURNOUT_UNBURNED_FRACTION = 0.02

# Once mode="dynamic" blowdown has decayed pc to within this ratio of
# ambient, the simulation is considered finished (matches how thrust
# curves are conventionally terminated once chamber pressure returns to
# ambient -- the ODE's exponential decay is asymptotic and never reaches
# ambient exactly).
BLOWDOWN_PC_STOP_RATIO = 1.01

# --- Thermodynamic sliver failure (see SimulationState._consume_slivers) ---
# A connected chunk of still-burnable propellant whose volume falls below
# this fraction of the initially-burnable volume is treated as a
# structurally-compromised sliver: in a real high-Tc/high-Pc chamber such a
# thin fragment mechanically breaks up rather than continuing to regress
# slowly at its own tiny surface area for many more macro steps (which is
# what a pure geometric level-set otherwise predicts, producing an
# unphysically long, low tail on the thrust curve). Removal is geometric
# only: the sliver's topology is zeroed in phi so its burn-area contribution
# becomes exactly 0, but its solid mass is NOT injected into the chamber
# ODE's mass-generation term -- dumping rho_p*volume/dt_macro there acted as
# a nonphysical detonation impulse that spiked Pc/thrust at burnout. The
# chamber instead blows down naturally through the nozzle.
# See docs/assumptions.md.
SLIVER_VOLUME_FRACTION = 0.02

# The connected-component (scipy.ndimage.label) scan is only run once the
# total remaining burnable solid has dropped below this fraction of the
# initial burnable volume. Early in the burn the propellant is a single
# large connected body far above the sliver threshold, so scanning then
# would only ever find that one body and cost a full-grid labelling for
# nothing; detached slivers appear only in the burn tail. See
# docs/assumptions.md.
SLIVER_SCAN_UNBURNED_FRACTION = 0.30

# Full 26-connectivity (faces + edges + corners) for the sliver labelling:
# a chunk touching the main body only at a voxel corner is still physically
# attached, so treating it as its own isolated sliver would be wrong.
_SLIVER_CONNECTIVITY = np.ones((3, 3, 3), dtype=int)


@dataclass
class SimulationResult:
    t: np.ndarray
    pc: np.ndarray
    ab: np.ndarray
    vc: np.ndarray
    thrust: np.ndarray
    m_gen: np.ndarray
    m_out: np.ndarray
    phi_final: np.ndarray


class SimulationState:
    """One coupled level-set + chamber-ODE + quasi-1D-erosive-burning
    simulation, advanced one macro-step at a time via .step(). Used by both
    run_simulation (headless) and the GUI's SimWorker, so the per-step
    coupling logic exists in exactly one place.

    Each macro step: (1) locate the currently-ignited surface (ignition.py),
    (2) burning-perimeter/port-area profiles along z from the current phi,
    (3) quasi-1D local pressure/mass-flux/erosive burn-rate profile
    (quasi1d.py) anchored to the current lumped Pc, (4) broadcast that
    profile into a per-cell F field and advance the level set with it,
    (5) recompute Ab/Vc from the new phi, (6) integrate the lumped chamber
    ODE over dt_macro using the profile-integrated mass-generation rate,
    holding Ab/Vc fixed at the new values, (7) compute thrust from the
    resulting Pc.

    z=0 is the closed head end; z=length is the aft/nozzle end (see
    quasi1d.py and docs/assumptions.md for this convention).
    """

    def __init__(self, shape, params, grid, ignition_height_pct, At, epsilon,
                 mode="dynamic", p_amb=P_AMBIENT, gamma=None, rho_p=None,
                 cstar_eff=None, r_gas=None, t0=None, propellant=None,
                 erosive_enabled=False,
                 ignition_pc=IGNITION_PC, v_flame=V_FLAME_SPREAD,
                 ignition_mode="partial", vc_extra=0.0, cd=1.0,
                 nozzle_eff=1.0, div_angle_deg=0.0, throat_length=0.0,
                 igniter_mass=0.0, igniter_burn_time=0.3):
        """erosive_enabled: add the quasi-1D Lenoir-Robillard erosive-burning
        augmentation (quasi1d.py). OFF by default because its alpha and beta
        are uncalibrated placeholders -- no published fit for KNSB was found --
        and openMotor models no erosive burning at all. Turning it on raises
        peak Pc by 7% and shortens the burn by 13% on the reference BATES.
        With it off, r is uniform, r(Pc): the quasi-1D axial pressure gradient
        it also carries is worth 0.02 MPa out of 8 (0.25%), so dropping it
        changes total impulse by 0.03%.

        propellant: a propellant.Propellant. Defaults to KNSB (legacy),
        whose single tab reproduces this project's original constants exactly.
        Its pressure-selected tab supplies rho_p, a, n, gamma, R and T0 each
        macro step; passing any of rho_p/gamma/r_gas/t0 explicitly pins that
        one quantity and overrides the tab.

        ignition_mode: "partial" (default) -- the flame-spread model
        seeded at ignition_height_pct, per ignition.compute_ignition_time_
        field. "full_core" -- every surface ignites simultaneously at t=0
        (ignition_height_pct is ignored), matching the original project's
        instant-full-core-ignition behavior; see ignition.compute_full_
        core_ignition_time_field.

        igniter_mass / igniter_burn_time: end-burning igniter model -- the
        igniter charge releases its mass at the constant rate m_ig/t_ig
        while t < t_ig, as an extra source term in the chamber mass
        balance (products assumed at the same T0/R as the main propellant).
        Without it the seed-pressure-only bootstrap blows down while the
        flame is still spreading (the V-shaped startup dip); a real igniter
        sustains mass flow through that window. igniter_mass = 0 disables
        the term and reproduces the pre-igniter behavior exactly.
        """
        self.grid = grid
        self.At = At
        self.epsilon = epsilon
        self.mode = mode
        self.p_amb = p_amb
        self.propellant = (propellant if propellant is not None
                           else get_propellant(LEGACY_KNSB_NAME))
        self.erosive_enabled = erosive_enabled
        # Explicit scalars pin a quantity against the tab (None = follow it).
        self._overrides = {"gamma": gamma, "r_gas": r_gas, "t0": t0}
        self.rho_p = rho_p if rho_p is not None else self.propellant.density
        # Delivered c* = eta_c* x c*_ideal(gamma, R, T0) (openMotor model,
        # plan §B.1/B.4). The default eta = KNSB_CSTAR_EFF = 0.976 reproduces
        # the historical KNSB_CSTAR = 870 m/s to within 0.02% (0.976 x
        # 891.440 = 869.65). openMotor itself has no c* efficiency: set 1.0.
        self.cstar_eff = KNSB_CSTAR_EFF if cstar_eff is None else cstar_eff
        self.cd = cd
        self.nozzle_eff = nozzle_eff
        self.div_angle_deg = div_angle_deg
        self.throat_length = throat_length
        self.igniter_burn_time = igniter_burn_time
        self.igniter_rate = (igniter_mass / igniter_burn_time
                             if igniter_mass > 0.0 and igniter_burn_time > 0.0
                             else 0.0)
        # gamma / r_gas / t0 / c_star / a_si / n / tab all come from here.
        self.tab = None
        self._select_tab(ignition_pc)

        x2d, y2d = grid.meshgrid_2d()
        self.phi = grain_shapes.build_grain_sdf(shape, params, x2d, y2d, grid.z)
        self.od_inhibited_mask = geometry.compute_inhibited_mask(grid, shape, params)
        # Total volume that could ever be free/gas (excludes the permanently
        # -inhibited OD shell) -- the denominator for the near-total
        # -consumption burnout fallback below.
        self.active_volume_total = grid.voxel_volume * float(np.count_nonzero(~self.od_inhibited_mask))

        if ignition_mode == "full_core":
            self.t_ignite = ignition.compute_full_core_ignition_time_field(grid)
        elif ignition_mode == "partial":
            z_seed = ignition.seed_height_to_z(ignition_height_pct, params.length)
            self.t_ignite = ignition.compute_ignition_time_field(grid, shape, params, z_seed, v_flame)
        else:
            raise ValueError(f"unknown ignition_mode: {ignition_mode!r}")

        self.rho_c = ignition_pc / (self.r_gas * self.t0) if mode == "dynamic" else 0.0
        self.pc = ignition_pc
        self.t = 0.0

        combined_mask = self._combined_mask(self.t)
        self.ab = geometry.compute_burning_surface_area(
            self.phi, grid.dx, grid.dy, grid.dz, combined_mask)
        v_port0 = geometry.compute_free_volume(self.phi, grid.voxel_volume)
        # _vc_initial stays GRID-ONLY: it anchors the unburned-fraction
        # burnout invariant against active_volume_total, which is likewise
        # grid-based. vc_extra -- chamber free volume beyond the grain
        # envelope (Step 4), a constant that lives outside the grid -- enters
        # only the ODE gas volume self.vc, never the burnout bookkeeping.
        self._vc_initial = v_port0
        self.vc_extra = vc_extra
        self.vc = v_port0 + vc_extra
        # Loaded propellant mass (for Isp in the GUI stats panel): voxel-count
        # the solid inside the OD cylinder. NOT pi*R_od^2*L - vc: the grid's z
        # extent can overshoot z=length by up to one voxel (see geometry.
        # isotropic_grid_dims), so vc carries a full-cross-section aft gas
        # sliver that would bias that analytic-envelope difference low by
        # ~1-2%. The voxel count is self-consistent with the voxelized port.
        inside_od = (x2d**2 + y2d**2) <= params.outer_radius**2
        self.m_prop = self.rho_p * grid.voxel_volume * float(
            np.count_nonzero((self.phi > 0.0) & inside_od[:, :, None]))
        # Initial aft-end port area (stats panel: port/throat ratio). The
        # slice index backs off one cell from z = length so it can never
        # land in the beyond-the-cap gas sliver (full-plane phi < 0).
        z_aft = max(0, min(grid.nz - 1, int(round(params.length / grid.dz)) - 1))
        self.port_area_initial = float(
            geometry.compute_port_area_profile(self.phi, grid.dx, grid.dy)[z_aft])
        self.thrust = 0.0
        self.m_gen = 0.0
        self.m_out = 0.0
        # Sub-voxel solid volume, carried across steps: the mass source is its
        # decrease (see step()). Cached, so one Heaviside integral per step.
        self._eps = geometry.HEAVISIDE_EPS_CELLS * min(grid.dx, grid.dy, grid.dz)
        self._solid_volume = geometry.smooth_solid_volume(
            self.phi, grid.voxel_volume, self._eps)
        # Mass-conservation diagnostic: the chamber ODE's cumulative grain
        # source vs the propellant the grid has actually lost, measured
        # independently by voxel count. They must agree -- a motor cannot burn
        # mass its grain does not contain. See mass_balance_ratio.
        self.mass_generated = 0.0
        self.mass_consumed = 0.0
        self.active = self.ab > 0.0
        self._burned_out = False
        # Whether combustion has actually begun (Ab has exceeded the zero
        # tolerance at least once). Guards the burnout check so a degenerate
        # near-zero INITIAL burning area -- e.g. a flame seeded exactly on an
        # end cap of a mask port, where that slice carries no measurable
        # phi=0 surface yet -- is not mistaken for grain consumption before
        # the flame has spread. Set True the first step Ab is real.
        self._burn_started = False
        # Cache of the end-of-step (ab_new, pb_profile_new). The next step's
        # start-of-step burning-surface measurement uses the SAME phi (front
        # not yet advanced) and the SAME combined mask (_combined_mask(t+dt)
        # == _combined_mask(t_next)), so it is bit-identical -- reuse it and
        # halve the marching-cubes calls per step. None on the first step.
        self._cached_profile = None

        # introspectable per-step quasi-1D fields (GUI/test access)
        self.r_profile = np.zeros(grid.nz)
        self.g_profile = np.zeros(grid.nz)
        self.p_profile = np.full(grid.nz, self.pc)
        self.F_field = np.zeros((grid.nx, grid.ny, grid.nz))
        self._reinit_progress_accum = 0.0

        # introspectable sliver-failure diagnostics (see _consume_slivers).
        # "removed" = geometrically deleted from phi; this mass is dropped
        # from the gas balance, never injected into the chamber ODE.
        self.sliver_mass_last = 0.0   # solid mass removed this step, kg
        self.n_slivers_last = 0       # count of slivers removed this step
        self.sliver_mass_total = 0.0  # cumulative solid mass removed, kg

    @property
    def mass_balance_ratio(self):
        """mass_generated / mass_consumed. 1.0 is exact conservation; above 1
        the chamber is being fed propellant the grain never had. NaN before
        anything has burned.

        The two are measured independently -- the source from a smoothed
        Heaviside volume, the denominator from a voxel count of the gas region
        (via vc) -- so this is a real check, not an identity. Both exclude the
        mass deleted by sliver removal.
        """
        if self.mass_consumed <= 0.0:
            return float("nan")
        return self.mass_generated / self.mass_consumed

    def _select_tab(self, pressure):
        """Adopt the propellant tab covering `pressure` (openMotor selects it
        from the PREVIOUS step's pressure, and so does step()).

        Nakka's tabs vary only (a, n) -- gamma, T0 and molar mass are constant
        across a propellant -- so in practice only the burn-rate law changes
        and c* stays put. A user propellant whose tabs disagree on (k, t, m)
        is still handled: c* is recomputed, and rho_c is re-anchored to hold
        Pc continuous (the alternative, holding density, would step Pc).
        """
        tab = self.propellant.get_tab(pressure)
        if tab is self.tab:
            return
        self.tab = tab
        self.a_si, self.n = tab.a, tab.n
        pinned = self._overrides
        gamma = tab.k if pinned["gamma"] is None else pinned["gamma"]
        r_gas = tab.r_gas if pinned["r_gas"] is None else pinned["r_gas"]
        t0 = tab.t if pinned["t0"] is None else pinned["t0"]
        thermo_changed = (gamma, r_gas, t0) != (
            getattr(self, "gamma", None), getattr(self, "r_gas", None),
            getattr(self, "t0", None))
        self.gamma, self.r_gas, self.t0 = gamma, r_gas, t0
        if thermo_changed:
            self.c_star = self.cstar_eff * c_star_ideal(gamma, r_gas, t0)
            if getattr(self, "rho_c", 0.0) > 0.0:
                self.rho_c = self.pc / (r_gas * t0)

    def _combined_mask(self, t_sim):
        active_mask = ignition.compute_active_mask(self.t_ignite, t_sim)
        return self.od_inhibited_mask | ~active_mask

    def _update_thrust(self):
        if self.pc > self.p_amb:
            pe = nozzle.exit_pressure_ratio(self.epsilon, self.gamma) * self.pc
            cf_ideal = nozzle.thrust_coefficient(self.pc, pe, self.p_amb, self.epsilon, self.gamma)
            # openMotor's loss chain, now shared with the 0D engine
            # (nozzle.adjusted_cf). Bit-identical to the inline version.
            d_throat = math.sqrt(4.0 * self.At / math.pi)
            cf = nozzle.adjusted_cf(cf_ideal, d_throat, self.throat_length,
                                    self.div_angle_deg, self.nozzle_eff)
            # Clamped at 0: the simple isentropic Cf formula can go slightly
            # negative when pc is only just above p_amb (pe < p_amb for a
            # fixed expansion ratio sized for a much higher operating
            # pressure -- an over-expanded-flow artifact of the ideal-nozzle
            # equations, not a real negative-thrust condition). Gradual
            # flame-spread ignition genuinely passes through this low-pc
            # regime for a few steps at the start of every run (unlike
            # instant-full-core ignition, which blows past it before any
            # step is ever sampled), and blowdown passes through it again
            # at the tail end, so this guard is load-bearing, not
            # defensive-only.
            self.thrust = max(nozzle.thrust(self.pc, self.At, cf), 0.0)
        else:
            self.thrust = 0.0

    def _blowdown_step(self, dt_macro):
        """Ab is permanently zero (the grain is fully consumed, or forced
        into burnout by the near-total-consumption fallback in step()): the
        chamber depressurizes through the nozzle alone with no further mass
        generation. vc is held fixed (no more propellant geometry to
        evolve) -- the ODE's linear mass_out(pc) term against zero
        generation gives a genuine exponential decay of pc/thrust toward
        ambient, rather than the simulation simply stopping at its last
        active values.

        Uses min(dt_macro, a fraction of the decay time constant) as the
        actual step size, not dt_macro itself: for a small chamber volume
        the exponential time constant tau = vc*c_star/(r_gas*t0*At) is
        often much shorter than a typical macro step (e.g. tau ~ 18ms vs.
        dt_macro = 50ms is common at these grain/nozzle scales), so
        advancing by the full dt_macro would resolve the whole decay in a
        single, near-vertical-looking sample instead of a visible curve.
        This only changes the internal step granularity during blowdown;
        callers (run_simulation/SimWorker) are unaffected -- they just keep
        calling step() and recording until max_time or self.active is
        False, whatever increment self.t actually advanced by.
        """
        tau = self.vc * self.c_star / max(self.r_gas * self.t0 * self.At * self.cd, 1e-30)
        dt = min(dt_macro, 0.2 * tau) if tau > 0.0 else dt_macro
        dt = max(dt, 1e-6)

        state = integrate_ballistics_step(
            self.rho_c, 0.0, 0.0, self.At, self.vc, dt, mode=self.mode,
            rho_p=self.rho_p, c_star=self.c_star, r_gas=self.r_gas, t0=self.t0,
            cd=self.cd)
        self.rho_c, self.pc = state.rho_c, state.pc
        self.m_out = mass_flow_out(self.pc, self.At, self.c_star, self.cd)
        self.m_gen = 0.0
        self.ab = 0.0
        self._update_thrust()
        self.t += dt
        self.active = self.pc > BLOWDOWN_PC_STOP_RATIO * self.p_amb
        return self.active

    def _consume_slivers(self):
        """Detect isolated, structurally-compromised propellant slivers in the
        current phi field and remove them geometrically (requirement 3).

        A "sliver" is a connected component of still-burnable solid (phi > 0
        and not permanently OD-inhibited) whose volume is below
        SLIVER_VOLUME_FRACTION of the initially-burnable volume. Physically,
        such a thin fragment cannot survive the high-Tc/high-Pc chamber: it
        mechanically breaks up rather than continuing to regress slowly at
        its own tiny surface area, which is what a pure geometric level set
        otherwise predicts, producing an unphysically long, low tail on the
        thrust curve.

        Removal is strictly geometric -- topology only, no mass transfer.
        Each sliver's cells are driven to the gas side of phi and phi is
        reinitialised to a valid signed-distance field, so the narrow-band
        solver and the Ab/Vc measures taken after this call see the sliver
        as gone: its burn-area contribution is exactly 0 from this step on,
        and the chamber ODE therefore receives no further generation from it
        and decays into natural blowdown. The removed solid mass is NOT
        added to the ODE's mass-generation term: releasing rho_p*volume over
        a single dt_macro (mass/dt_macro) drove m_gen toward a nonphysical
        detonation-like impulse and spiked Pc/thrust at burnout. The mass is
        instead dropped from the gas balance entirely -- a deliberate, small
        (< SLIVER_VOLUME_FRACTION per sliver) conservation error, accepted
        in exchange for a numerically stable, physically-plausible tail-off
        (see docs/assumptions.md).

        Returns the total solid mass (kg) removed this step -- diagnostics
        only (sliver_mass_last/_total, tests, GUI); callers must not feed it
        back into the ODE.

        Only runs the (full-grid) connected-component labelling once the total
        remaining burnable solid is already a small fraction of the initial
        (SLIVER_SCAN_UNBURNED_FRACTION): detached slivers only appear in the
        burn tail, so scanning earlier would label a single large body for no
        benefit. See docs/assumptions.md.
        """
        self.sliver_mass_last = 0.0
        self.n_slivers_last = 0

        unburned_initial = self.active_volume_total - self._vc_initial
        if unburned_initial <= 0.0:
            return 0.0

        solid_burnable = (self.phi > 0.0) & (~self.od_inhibited_mask)
        remaining_vol = float(np.count_nonzero(solid_burnable)) * self.grid.voxel_volume
        if remaining_vol <= 0.0:
            return 0.0
        # Gate: skip the labelling entirely until the burn is well into its
        # tail (the only regime detached slivers exist in).
        if remaining_vol > SLIVER_SCAN_UNBURNED_FRACTION * unburned_initial:
            return 0.0

        labels, n_components = label(solid_burnable, structure=_SLIVER_CONNECTIVITY)
        if n_components == 0:
            return 0.0

        # counts[c] = voxel count of component c (index 0 is background).
        counts = np.bincount(labels.ravel(), minlength=n_components + 1)
        threshold_vol = SLIVER_VOLUME_FRACTION * unburned_initial
        sliver_labels = [c for c in range(1, n_components + 1)
                          if counts[c] * self.grid.voxel_volume < threshold_vol]
        if not sliver_labels:
            return 0.0

        remove_mask = np.isin(labels, sliver_labels)
        removed_mass = self.rho_p * float(np.count_nonzero(remove_mask)) * self.grid.voxel_volume

        # Force the sliver topology to the gas side, then reinitialise so phi
        # is a valid signed-distance field again. A sliver is by definition an
        # isolated body surrounded by gas, so driving its cells one cell
        # negative creates no new interface for the (now sub-cell accurate)
        # reinitialize() to place.
        min_cell = min(self.grid.dx, self.grid.dy, self.grid.dz)
        self.phi[remove_mask] = -min_cell
        self.phi = levelset.reinitialize(self.phi, self.grid.dx, self.grid.dy, self.grid.dz)
        self._reinit_progress_accum = 0.0

        self.sliver_mass_last = removed_mass
        self.n_slivers_last = len(sliver_labels)
        self.sliver_mass_total += removed_mass
        return removed_mass

    def step(self, dt_macro, ab_zero_tol=1e-9):
        """Advance by one macro step. Once burnout is reached (see
        BURNOUT_UNBURNED_FRACTION), switches permanently to _blowdown_step
        instead of stopping outright, so Pc/thrust visibly decay toward
        ambient rather than the run just ending at its last active values.
        Returns False once blowdown itself has decayed to ambient, True
        otherwise."""
        if self._burned_out:
            return self._blowdown_step(dt_macro)

        # Tab selection from the pressure at the START of the step, matching
        # openMotor's explicit use of the previous step's pressure.
        self._select_tab(self.pc)

        # combined_mask is still needed for F_field below; only the
        # (expensive) marching-cubes profile is cached from the prior step.
        combined_mask = self._combined_mask(self.t)
        if self._cached_profile is not None:
            ab, pb_profile = self._cached_profile
        else:
            ab, pb_profile = geometry.compute_burning_surface_profile(
                self.phi, self.grid.dx, self.grid.dy, self.grid.dz, combined_mask)

        unburned_initial = self.active_volume_total - self._vc_initial
        # self.vc includes vc_extra (constant chamber volume outside the
        # grid); strip it so the fraction compares grid volumes to grid
        # volumes -- otherwise a large chamber drives unburned_fraction
        # negative and forces instant spurious burnout.
        unburned_now = self.active_volume_total - (self.vc - self.vc_extra)
        unburned_fraction = (unburned_now / unburned_initial) if unburned_initial > 0.0 else 0.0

        if ab > ab_zero_tol:
            self._burn_started = True
        # Burnout (Ab consumed to ~0, or nearly all propellant gone) can only
        # be declared once combustion has actually started -- otherwise a
        # flame still spreading from a degenerate end-cap seed would be read
        # as instant burnout on step 1 (see _burn_started note in __init__).
        if self._burn_started and (
                ab <= ab_zero_tol or unburned_fraction <= BURNOUT_UNBURNED_FRACTION):
            self._burned_out = True
            return self._blowdown_step(dt_macro)

        if self.erosive_enabled:
            area_profile = geometry.compute_port_area_profile(self.phi, self.grid.dx, self.grid.dy)
            r_profile, g_profile, p_profile = quasi1d.compute_local_burn_rate_profile(
                pb_profile, area_profile, self.pc, self.grid.dz, rho_p=self.rho_p,
                a_si=self.a_si, n=self.n, r_gas=self.r_gas, t0=self.t0)
        else:
            # Saint-Robert at the lumped chamber pressure, everywhere.
            r_profile = np.full(self.grid.nz, saint_robert_si(self.pc, self.a_si, self.n))
            g_profile = np.zeros(self.grid.nz)
            p_profile = np.full(self.grid.nz, self.pc)

        F_field = np.where(~combined_mask, r_profile[None, None, :], 0.0)
        self.F_field = F_field  # introspectable: the actual per-cell rate applied this step
        self.phi = levelset.advance_levelset(
            self.phi, self.grid.dx, self.grid.dy, self.grid.dz, F_field,
            self.od_inhibited_mask, dt_total=dt_macro)

        self._reinit_progress_accum += float(F_field.max()) * dt_macro if F_field.size else 0.0
        min_cell = min(self.grid.dx, self.grid.dy, self.grid.dz)
        if self._reinit_progress_accum >= min_cell:
            self.phi = levelset.reinitialize(self.phi, self.grid.dx, self.grid.dy, self.grid.dz)
            self._reinit_progress_accum = 0.0

        # Thermodynamic sliver failure (requirement 3): detect any
        # structurally-compromised isolated slivers and zero their topology,
        # mutating phi in place BEFORE Vc/Ab are re-measured below -- so the
        # sliver contributes exactly 0 to ab_new/pb_profile_new and the ODE
        # sees no further generation from it. Its solid mass is deliberately
        # NOT injected into m_gen: dumping mass/dt_macro as a source term
        # released the whole sliver in one step and drove the ODE with a
        # nonphysical detonation-like impulse (terminal Pc/thrust spike).
        # With no injection, the ODE transitions naturally into exponential
        # blowdown, d(rho_c*Vc)/dt = -m_out. See _consume_slivers.
        self._consume_slivers()

        vc = geometry.compute_free_volume(self.phi, self.grid.voxel_volume) + self.vc_extra
        combined_mask_new = self._combined_mask(self.t + dt_macro)
        ab_new, pb_profile_new = geometry.compute_burning_surface_profile(
            self.phi, self.grid.dx, self.grid.dy, self.grid.dz, combined_mask_new)
        # Feed this measurement forward: next step's start-of-step profile is
        # this exact (phi, mask) pair (see _cached_profile note in __init__).
        self._cached_profile = (ab_new, pb_profile_new)

        # Mass generation = the propellant the front actually swept this step.
        #
        # This used to be rho_p * integral(Pb(z) r(z) dz) dt, the trapezoidal
        # Ab integral. Both are the coarea formula, but only in the continuum:
        # marching cubes measures the area of the discrete isosurface, which is
        # rougher than the smooth surface the front sweeps, so the integral ran
        # 11% above the volume the grain actually lost -- the motor burned mass
        # it did not have. Differencing the swept volume is conservative by
        # construction, and needs the smoothed Heaviside because at dt_macro
        # the front usually moves a fraction of a cell (a voxel count would
        # read zero, then a whole cell layer). Ab is still measured, for Kn and
        # the erosive quasi-1D profile -- just no longer for the mass balance.
        #
        # Sliver removal deletes solid geometrically, without burning it, so
        # its volume is excluded rather than dumped into the chamber over one
        # dt (which drove a detonation-like Pc spike -- see _consume_slivers).
        solid_volume_new = geometry.smooth_solid_volume(
            self.phi, self.grid.voxel_volume, self._eps)
        swept = (self._solid_volume - solid_volume_new
                 - self.sliver_mass_last / self.rho_p)
        self._solid_volume = solid_volume_new
        m_gen = self.rho_p * max(swept, 0.0) / dt_macro

        # Igniter source term: active while t < t_ig (constant-rate,
        # end-burning charge). Added only to the ODE's generation term --
        # self.m_gen stays grain-only for bookkeeping and plots.
        m_gen_ode = m_gen + (self.igniter_rate
                             if self.t < self.igniter_burn_time else 0.0)
        # The chamber conserves gas MASS, rho_c * Vc, and Vc grows as the front
        # recedes. Integrating rho_c at a frozen Vc (which is what this did
        # before Step 4.5, passing the END-of-step vc and no v_dot) leaves the
        # gas already in the chamber at its old density while its container
        # grows -- rho_c * dVc of gas out of nothing, every step. The sign is
        # what makes it serious: the correct term is MINUS rho_c * dVc/dt, so
        # the effective source was (rho_p + rho_c)*Ab*r where it should have
        # been (rho_p - rho_c)*Ab*r. The nozzle ejected 0.773% more mass than
        # the grain ever generated (measured, tests/golden/baseline_3d_bates).
        #
        # vc is the VOXEL count and self.vc is its value one step ago, so
        # Vc(t) = self.vc + v_dot*t runs continuously from one step's end to the
        # next one's start: no volume ever jumps at fixed density, and rho_c*Vc
        # is conserved to the integrator's tolerance. Do not "improve" v_dot to
        # the smoothed-Heaviside swept volume that feeds m_gen -- the two
        # measures disagree by 14% of Vc at ignition (they are what
        # mass_balance_ratio compares), and mixing them reopens the leak.
        state = integrate_ballistics_step(
            self.rho_c, m_gen_ode, ab_new, self.At, self.vc, dt_macro, mode=self.mode,
            rho_p=self.rho_p, c_star=self.c_star, r_gas=self.r_gas, t0=self.t0,
            a_si=self.a_si, n=self.n, cd=self.cd,
            v_dot=(vc - self.vc) / dt_macro)
        self.rho_c, self.pc = state.rho_c, state.pc
        m_out = mass_flow_out(self.pc, self.At, self.c_star, self.cd)
        self._update_thrust()

        self.t += dt_macro
        self.ab = ab_new
        self.vc = vc
        self.m_gen = m_gen
        self.m_out = m_out
        self.active = True
        self.r_profile, self.g_profile, self.p_profile = r_profile, g_profile, p_profile
        # Mass-conservation bookkeeping. The denominator is a voxel count of
        # the gas region (through vc), independent of the Heaviside integral
        # the source above uses, so the ratio is a real check. Sliver mass left
        # the grid without burning, so neither side counts it.
        self.mass_generated += m_gen * dt_macro
        self.mass_consumed = self.rho_p * (
            unburned_initial - (self.active_volume_total - (vc - self.vc_extra))
        ) - self.sliver_mass_total
        return True


def run_simulation(shape, params, grid, ignition_height_pct, dt_macro, max_time,
                    At, epsilon, mode="dynamic", p_amb=P_AMBIENT, gamma=None,
                    rho_p=None, cstar_eff=None, r_gas=None,
                    t0=None, propellant=None, erosive_enabled=False,
                    ignition_pc=IGNITION_PC, v_flame=V_FLAME_SPREAD,
                    ignition_mode="partial", ab_zero_tol=1e-9, vc_extra=0.0,
                    cd=1.0, nozzle_eff=1.0, div_angle_deg=0.0, throat_length=0.0,
                    igniter_mass=0.0, igniter_burn_time=0.3):
    """Headless coupled macro-step driver. Stops when the grain is fully
    consumed (Ab ~ 0) or max_time is reached. See SimulationState for the
    per-step coupling logic (shared with the GUI's SimWorker)."""
    sim = SimulationState(shape, params, grid, ignition_height_pct, At, epsilon,
                           mode=mode, p_amb=p_amb, gamma=gamma, rho_p=rho_p,
                           cstar_eff=cstar_eff, r_gas=r_gas, t0=t0,
                           propellant=propellant, erosive_enabled=erosive_enabled,
                           ignition_pc=ignition_pc,
                           v_flame=v_flame, ignition_mode=ignition_mode,
                           vc_extra=vc_extra, cd=cd, nozzle_eff=nozzle_eff,
                           div_angle_deg=div_angle_deg, throat_length=throat_length,
                           igniter_mass=igniter_mass, igniter_burn_time=igniter_burn_time)

    t_list = [sim.t]
    pc_list = [0.0]
    ab_list = [sim.ab]
    vc_list = [sim.vc]
    thrust_list = [0.0]
    m_gen_list = [0.0]
    m_out_list = [0.0]

    while sim.t < max_time:
        if not sim.step(dt_macro, ab_zero_tol=ab_zero_tol):
            break
        t_list.append(sim.t)
        pc_list.append(sim.pc)
        ab_list.append(sim.ab)
        vc_list.append(sim.vc)
        thrust_list.append(sim.thrust)
        m_gen_list.append(sim.m_gen)
        m_out_list.append(sim.m_out)

    return SimulationResult(
        t=np.array(t_list), pc=np.array(pc_list), ab=np.array(ab_list),
        vc=np.array(vc_list), thrust=np.array(thrust_list),
        m_gen=np.array(m_gen_list), m_out=np.array(m_out_list), phi_final=sim.phi,
    )
