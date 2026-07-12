"""Multi-grain 3D burnback (Step 7.2): one grid per grain, one chamber.

MotorSim3D composes N GrainState3D (each on a grid sized to its own OD and
length -- a small spacer grain no longer pays for the largest grain's grid)
with the ONE ChamberModel Step 7.1 extracted. Per macro step, every live
grain measures and advances on its own grid; the chamber integrates the
SUMS:

    m_gen = sum_i rho_p * swept_i / dt      Ab = sum_i Ab_i
    Vc    = sum_i V_free,i + vc_extra       v_dot = sum_i dV_i / dt

Grains butt end to end (forward first, same as the 0D stack); any chamber
volume beyond the grain envelopes is already in vc_extra, so there is no
separate gap term. Each grain reaches burnout on ITS OWN Ab/unburned
criteria and simply stops contributing; the motor enters blowdown when the
last grain finishes.

Ignition: multi-grain default is full_core. Partial (flame-spread) seeds at
the global height (percent of the STACK length): the grain containing the
seed runs its normal local flame spread, every other grain runs a spread
from its seed-facing END plus a time offset of (axial distance from the
seed to that end) / v_flame -- the flame walks the port at the same speed
it walks a single grain.

The quasi-1D erosive option applies per grain with a zero inlet flux (each
grain sees only its own generation); feeding grain k's outflow into grain
k+1's inlet is Step 7.3.

Single-grain equivalence: with one grain this class executes the same
component calls in the same order as SimulationState.step, and a test pins
the two bit-identical -- the multi-grain engine is the single-grain engine
plus a sum.
"""

import numpy as np

from rocket_sim import geometry, quasi1d
from rocket_sim.ballistics import (
    BLOWDOWN_PC_STOP_RATIO, BURNOUT_UNBURNED_FRACTION, ChamberModel,
    GrainState3D)
from rocket_sim.burn_rate import saint_robert_si
from rocket_sim.constants import IGNITION_PC, P_AMBIENT, V_FLAME_SPREAD


class MotorSim3D:
    """The stack analogue of SimulationState, same public surface where it
    matters to the worker: t/pc/thrust/ab/m_prop/port_area_initial/
    g_profile/phi/active/_burned_out and step(dt)."""

    def __init__(self, grain_defs, voxel_size, At, epsilon, mode="dynamic",
                 p_amb=P_AMBIENT, propellant=None, cstar_eff=None,
                 erosive_enabled=False, ignition_pc=IGNITION_PC,
                 v_flame=V_FLAME_SPREAD, ignition_mode="full_core",
                 ignition_height_pct=0.0, vc_extra=0.0, cd=1.0,
                 nozzle_eff=1.0, div_angle_deg=0.0, throat_length=0.0,
                 igniter_mass=0.0, igniter_burn_time=0.3):
        """grain_defs: [(shape, params), ...] forward to aft."""
        self.chamber = ChamberModel(
            At, epsilon, mode, p_amb, propellant, None, None, cstar_eff,
            None, None, cd, nozzle_eff, div_angle_deg, throat_length,
            igniter_mass, igniter_burn_time, ignition_pc)
        self.erosive_enabled = erosive_enabled
        self.t = 0.0

        lengths = [params.length for _, params in grain_defs]
        z_starts = np.concatenate([[0.0], np.cumsum(lengths)[:-1]])
        stack_length = float(sum(lengths))
        z_seed = ignition_height_pct / 100.0 * stack_length

        self.grains = []
        for (shape, params), z0 in zip(grain_defs, z_starts):
            grid = geometry.make_grid_isotropic(
                params.outer_radius, params.length, voxel_size,
                warn_over_soft_limit=False)
            if ignition_mode == "partial":
                # The grain holding the seed spreads from it; the others
                # spread from their seed-facing end, delayed by the axial
                # distance the flame must first cover to reach them.
                if z0 <= z_seed <= z0 + params.length:
                    local_pct = (z_seed - z0) / params.length * 100.0
                    offset = 0.0
                elif z_seed < z0:
                    local_pct = 0.0                  # head end faces the seed
                    offset = (z0 - z_seed) / v_flame
                else:
                    local_pct = 100.0                # aft end faces the seed
                    offset = (z_seed - (z0 + params.length)) / v_flame
                grain = GrainState3D(shape, params, grid, local_pct,
                                     "partial", v_flame, self.chamber.rho_p)
                if offset > 0.0:
                    grain.t_ignite = grain.t_ignite + offset
            else:
                grain = GrainState3D(shape, params, grid, 0.0, "full_core",
                                     v_flame, self.chamber.rho_p)
            grain.burned_out = False
            self.grains.append(grain)

        self.ab = sum(g.initial_burning_area() for g in self.grains)
        self.vc_extra = vc_extra
        # Per-grain gas volume, so each grain's burnout invariant compares
        # its own grid volumes (mirrors the single-grain vc bookkeeping).
        self._vc_grain = [g._vc_initial for g in self.grains]
        self.vc = sum(self._vc_grain) + vc_extra
        self.m_prop = sum(g.m_prop for g in self.grains)
        self.port_area_initial = self.grains[-1].port_area_initial
        self.m_gen = 0.0
        self.m_out = 0.0
        self.mass_generated = 0.0
        self.active = self.ab > 0.0
        self._burned_out = False
        self.g_profile = np.zeros(1)
        self.phi = self.grains[0].phi     # 7.4 renders the whole stack

    # -- delegation (the worker's read surface) -----------------------------------
    pc = property(lambda self: self.chamber.pc)
    thrust = property(lambda self: self.chamber.thrust)
    rho_c = property(lambda self: self.chamber.rho_c)

    @property
    def phis(self):
        """[(grid, phi), ...] forward to aft -- the 7.4 visualization feed."""
        return [(g.grid, g.phi) for g in self.grains]

    @property
    def sliver_mass_total(self):
        """Cumulative propellant written off as failed slivers, whole stack
        (kg) -- the worker reports it to the stats panel."""
        return sum(g.sliver_mass_total for g in self.grains)

    def _blowdown_step(self, dt_macro):
        dt = self.chamber.blowdown(dt_macro, self.vc)
        self.m_out = self.chamber.mass_flow_out()
        self.m_gen = 0.0
        self.ab = 0.0
        self.chamber.update_thrust()
        self.t += dt
        self.active = self.chamber.pc > BLOWDOWN_PC_STOP_RATIO * self.chamber.p_amb
        return self.active

    def step(self, dt_macro, ab_zero_tol=1e-9):
        if self._burned_out:
            return self._blowdown_step(dt_macro)
        chamber = self.chamber
        chamber.select_tab(chamber.pc)

        # -- measure every live grain at the start of the step ------------------
        ab_total = 0.0
        live = []
        for i, grain in enumerate(self.grains):
            if grain.burned_out:
                continue
            mask = grain.combined_mask(self.t)
            ab_i, pb_i = grain.start_profile(mask)
            unburned_initial = grain.active_volume_total - grain._vc_initial
            unburned_now = grain.active_volume_total - self._vc_grain[i]
            fraction = (unburned_now / unburned_initial
                        if unburned_initial > 0.0 else 0.0)
            if ab_i > ab_zero_tol:
                grain._burn_started = True
            if grain._burn_started and (
                    ab_i <= ab_zero_tol
                    or fraction <= BURNOUT_UNBURNED_FRACTION):
                grain.burned_out = True
                continue
            ab_total += ab_i
            live.append((i, grain, mask, ab_i, pb_i))

        if not live:
            self._burned_out = True
            return self._blowdown_step(dt_macro)

        # -- advance and re-measure ------------------------------------------------
        swept_total = 0.0
        ab_new_total = 0.0
        g_peaks = []
        # Step 7.3: with erosive burning on, grain k+1's port receives the
        # upstream grains' outflow at its head end (the plan's g_inlet
        # chain). `live` is forward-to-aft, so a single carry suffices; a
        # burned-out grain between live ones generates nothing and the carry
        # passes through it unchanged.
        mdot_carry = 0.0
        for i, grain, mask, ab_i, pb_i in live:
            if self.erosive_enabled:
                area = geometry.compute_port_area_profile(
                    grain.phi, grain.grid.dx, grain.grid.dy)
                r_prof, g_prof, _ = quasi1d.compute_local_burn_rate_profile(
                    pb_i, area, chamber.pc, grain.grid.dz,
                    rho_p=chamber.rho_p, a_si=chamber.a_si, n=chamber.n,
                    r_gas=chamber.r_gas, t0=chamber.t0,
                    mdot_inlet=mdot_carry)
                # This grain's (erosive-augmented) generation joins the flow
                # the next grain sees.
                mdot_carry += chamber.rho_p * float(
                    np.sum(r_prof * pb_i)) * grain.grid.dz
            else:
                r_prof = np.full(grain.grid.nz, saint_robert_si(
                    chamber.pc, chamber.a_si, chamber.n))
                g_prof = np.zeros(grain.grid.nz)
            F_field = np.where(~mask, r_prof[None, None, :], 0.0)
            grain.advance(F_field, dt_macro)
            grain.consume_slivers(chamber.rho_p)
            self._vc_grain[i] = grain.free_volume()
            ab_i_new, _ = grain.end_profile(
                grain.combined_mask(self.t + dt_macro))
            ab_new_total += ab_i_new
            swept_total += grain.swept_volume(chamber.rho_p)
            g_peaks.append(float(g_prof.max()) if g_prof.size else 0.0)

        vc = sum(self._vc_grain) + self.vc_extra
        m_gen = chamber.rho_p * max(swept_total, 0.0) / dt_macro
        m_gen_ode = m_gen + chamber.igniter_source(self.t)
        chamber.integrate(m_gen_ode, ab_new_total, self.vc, dt_macro,
                          v_dot=(vc - self.vc) / dt_macro)
        self.m_out = chamber.mass_flow_out()
        chamber.update_thrust()

        self.t += dt_macro
        self.ab = ab_new_total
        self.vc = vc
        self.m_gen = m_gen
        self.mass_generated += m_gen * dt_macro
        self.active = True
        self.g_profile = np.array(g_peaks) if g_peaks else np.zeros(1)
        self.phi = self.grains[0].phi
        return True
