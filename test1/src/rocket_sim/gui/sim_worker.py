"""QObject worker that owns the simulation state and steps it off the GUI thread.

Lives on a QThread (see main_window.py). Only ever touches numpy/numba
objects (SimulationState); never touches PyVista or Matplotlib widgets --
results are marshaled back to the main thread as plain data via step_done.
"""

from PySide6.QtCore import QObject, Signal, Slot

from rocket_sim.ballistics import SimulationState


class SimWorker(QObject):
    step_done = Signal(dict)

    def __init__(self):
        super().__init__()
        self.sim = None
        self.dt_macro = 0.05

    @Slot(dict)
    def configure(self, config):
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
            "active": True,
            "burned_out": False,
            "m_prop": self.sim.m_prop,
            "port_area0": self.sim.port_area_initial,
            "g_max": 0.0,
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
            "active": active,
            "m_prop": self.sim.m_prop,
            "port_area0": self.sim.port_area_initial,
            # peak local port mass flux this step (quasi-1D G profile), for
            # the stats panel's peak-mass-flux metric
            "g_max": float(self.sim.g_profile.max()),
            # burnout flag drives the frame cache: phi is static during the
            # post-burnout blowdown, so main_window stops caching duplicate
            # frames once this goes True (see MainWindow._on_step_done).
            "burned_out": self.sim._burned_out,
        })
