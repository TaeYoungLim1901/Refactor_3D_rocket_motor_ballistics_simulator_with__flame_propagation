"""QObject worker that owns the simulation state and steps it off the GUI thread.

Lives on a QThread (see main_window.py). Only ever touches numpy/numba
objects (SimulationState); never touches PyVista or Matplotlib widgets --
results are marshaled back to the main thread as plain data via step_done.

Two run modes share the thread:
  * the 3D engine steps macro-step by macro-step (configure + run_step, the
    re-arm chain in main_window) so the GUI can plot live and pause;
  * the 0D engines run WHOLESALE in run_0d -- a full burn takes well under a
    second, so there is nothing to pause, and the whole channel table comes
    back in one sim0d_done payload.
"""

from PySide6.QtCore import QObject, Signal, Slot

from rocket_sim import sim0d
from rocket_sim.ballistics import SimulationState
from rocket_sim.motor3d import MotorSim3D
from rocket_sim.regression2d import regression_for


class SimWorker(QObject):
    step_done = Signal(dict)
    sim0d_done = Signal(dict)

    def __init__(self):
        super().__init__()
        self.sim = None
        self.dt_macro = 0.05

    @Slot(object)
    def run_0d(self, motor_config):
        """Run a 0D engine (motor_config.rsim.engine picks which) start to
        finish and emit the result as plain data: the channel dict (lists of
        floats / per-grain lists), stringified alerts, and the summary scalars
        the stats panel wants. Never raises -- run_0d reports geometry errors
        through alerts with success=False."""
        result = sim0d.run_0d(motor_config)
        payload = {
            "success": result.success,
            "alerts": [str(alert) for alert in result.alerts],
            "channels": result.channels,
        }
        if result.success:
            # Initial aft port area for the stats panel's port/throat ratio.
            # None for an end burner (it has no port). Rebuilt here rather than
            # threaded out of run_0d -- the engine's API stays engine-shaped.
            aft = motor_config.grains[-1]
            port_area0 = regression_for(
                aft.type, aft.to_params(), aft.inhibited_ends,
                motor_config.settings.map_dim).port_area(0.0)
            payload.update(
                burn_time=result.burn_time(),
                impulse=result.impulse(),
                propellant_mass=result.propellant_mass(),
                peak_mass_flux=result.peak_mass_flux(),
                port_area0=port_area0,
            )
        self.sim0d_done.emit(payload)

    @Slot(dict)
    def configure(self, config):
        grain_defs = config.get("grain_defs")
        if grain_defs is not None and len(grain_defs) > 1:
            # Step 7.2: a stack runs the multi-grain engine, which builds one
            # grid per grain itself (main_window's single grid only feeds the
            # viz panel, which renders stacks at 7.4).
            self.sim = MotorSim3D(
                grain_defs, config["voxel_size"],
                config["At"], config["epsilon"],
                mode=config.get("mode", "dynamic"),
                ignition_mode=config.get("ignition_mode", "partial"),
                ignition_height_pct=config["ignition_height_pct"],
                propellant=config.get("propellant"),
                erosive_enabled=config.get("erosive_enabled", False),
                vc_extra=config.get("vc_extra", 0.0),
                cd=config.get("cd", 1.0),
                cstar_eff=config.get("cstar_eff", None),
                nozzle_eff=config.get("nozzle_eff", 1.0),
                div_angle_deg=config.get("div_angle_deg", 0.0),
                throat_length=config.get("throat_length", 0.0),
                igniter_mass=config.get("igniter_mass", 0.0),
                igniter_burn_time=config.get("igniter_burn_time", 0.3),
            )
        else:
            self.sim = SimulationState(
                config["shape"], config["params"], config["grid"],
                config["ignition_height_pct"], config["At"], config["epsilon"],
                mode=config.get("mode", "dynamic"),
                ignition_mode=config.get("ignition_mode", "partial"),
                propellant=config.get("propellant"),
                erosive_enabled=config.get("erosive_enabled", False),
                vc_extra=config.get("vc_extra", 0.0),
                cd=config.get("cd", 1.0),
                cstar_eff=config.get("cstar_eff", None),
                nozzle_eff=config.get("nozzle_eff", 1.0),
                div_angle_deg=config.get("div_angle_deg", 0.0),
                throat_length=config.get("throat_length", 0.0),
                igniter_mass=config.get("igniter_mass", 0.0),
                igniter_burn_time=config.get("igniter_burn_time", 0.3),
            )
        self.dt_macro = config["dt_macro"]
        # Emit the t=0 state as a regular sample: plots/history/statistics
        # then start at the true initial condition (igniter seed pressure,
        # zero thrust, the unburned grain as playback frame 0) instead of at
        # the end of the first macro step -- with full-core ignition that
        # first step is already far up the pressure rise. Arriving through
        # step_done, this sample is also what arms MainWindow's re-arm
        # stepping chain after a configure (see MainWindow.start).
        self.step_done.emit({
            "t": self.sim.t,
            "pc": self.sim.pc,
            "thrust": self.sim.thrust,
            "ab": self.sim.ab,
            "phi": self.sim.phi,
            # Step 7.4: one phi per grain (a single grain is a 1-list); the
            # legacy "phi" key stays per the append-only payload contract.
            "phis": ([p for _, p in self.sim.phis]
                     if hasattr(self.sim, "phis") else [self.sim.phi]),
            "active": True,
            "burned_out": False,
            "m_prop": self.sim.m_prop,
            "port_area0": self.sim.port_area_initial,
            "g_max": 0.0,
            "sliver_mass": 0.0,
        })

    @Slot()
    def run_step(self):
        if self.sim is None:
            return
        active = self.sim.step(self.dt_macro)
        self.step_done.emit({
            "t": self.sim.t,
            "pc": self.sim.pc,
            "thrust": self.sim.thrust,
            "ab": self.sim.ab,
            "phi": self.sim.phi,
            "phis": ([p for _, p in self.sim.phis]
                     if hasattr(self.sim, "phis") else [self.sim.phi]),
            "active": active,
            "m_prop": self.sim.m_prop,
            "port_area0": self.sim.port_area_initial,
            # peak local port mass flux this step (quasi-1D G profile), for
            # the stats panel's peak-mass-flux metric
            "g_max": float(self.sim.g_profile.max()),
            # cumulative propellant written off as failed slivers (kg) --
            # the stats panel reports it so a thin-fin grain's delivered ISP
            # is read against the mass that actually burned, not silently
            "sliver_mass": float(self.sim.sliver_mass_total),
            # burnout flag drives the frame cache: phi is static during the
            # post-burnout blowdown, so main_window stops caching duplicate
            # frames once this goes True (see MainWindow._on_step_done).
            "burned_out": self.sim._burned_out,
        })
