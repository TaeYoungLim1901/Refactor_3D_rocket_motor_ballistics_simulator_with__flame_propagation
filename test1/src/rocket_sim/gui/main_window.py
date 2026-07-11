"""Single-window GUI (Step 5.2): motor editor on the left, results on the right.

Left: MotorPanel, a FIXED-width single column -- the grain list with a live
cross-section preview, the component list (Nozzle / Propellant / Chamber /
Ignition / Simulation, each edited in its own dialog), and the engine + run
buttons. Right: Results / Statistics / 3D View / Theory tabs. A File menu
(MotorDocument) sits over both. Deliberately no splitter: the first 5.2 layout
let the tab pane squeeze the editor until its inputs were buried (user gate
feedback -- fixed layout beats adjustable here).

Two run paths share one worker QThread:

  * engine "3d": the stepping path, VERBATIM from the tabbed window it
    replaces -- configure() emits the t=0 sample, whose arrival arms a re-arm
    chain (QTimer.singleShot from the step_done handler), so a slow step never
    causes overlapping step requests. Payload keys are append-only.
  * engines "0d_qs"/"0d_ode": the whole burn runs in one worker call
    (SimWorker.run_0d) and comes back as a channel table; there is nothing to
    pause and nothing to cache.

VTK is quarantined: this module does NOT import viz_panel. The 3D View tab
holds a placeholder until its checkbox is first ticked, and only that handler
imports viz_panel (which pulls in pyvista/VTK). A 0D user never starts VTK,
and this module now imports cleanly under QT_QPA_PLATFORM=offscreen -- which is
what makes the GUI smoke tests possible (gui/CLAUDE.md).
"""

import math

from PySide6.QtCore import Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QCheckBox, QHBoxLayout, QLabel, QMainWindow, QMessageBox, QScrollArea,
    QTabWidget, QVBoxLayout, QWidget)

from rocket_sim import geometry
from rocket_sim.alerts import AlertLevel
from rocket_sim.gui import units
from rocket_sim.gui.document import MotorDocument
from rocket_sim.gui.motor_panel import MotorPanel
from rocket_sim.gui.plot_panel import PlotPanel
from rocket_sim.gui.preferences_dialog import PreferencesDialog
from rocket_sim.gui.sim_worker import SimWorker
from rocket_sim.gui.stats_panel import StatsPanel
from rocket_sim.gui.theory_panel import TheoryPanel

STEP_RE_ARM_DELAY_MS = 10

# The live channels of a 3D run; the plot opens on pressure. Channel KEYS are
# unit-less (they are combo entries and must survive a unit switch); the unit
# lives in each series' axis label, minted per run from the preferences.
_3D_SERIES = ("Pressure", "Thrust", "Burn area", "Kn")
_DEFAULT_CHANNEL = "Pressure"


def _single(label, values=()):
    return {"label": label, "columns": [list(values)], "legend": [None]}


def _per_grain(label, samples, scale=1.0):
    """A per-grain channel (list of per-sample lists) as one column per grain."""
    grains = len(samples[0])
    return {
        "label": label,
        "columns": [[row[g] * scale for row in samples] for g in range(grains)],
        "legend": [f"grain {g + 1}" for g in range(grains)],
    }


def _series_from_channels(channels, throat_diameter):
    """The 0D channel table as display series: SI in, the user's units out.
    The burn area is reconstructed from Kn against the throat Kn was measured
    with (eroded by the previous step's dThroat), exact at zero erosion."""
    prefs = units.preferences
    pressure_unit = prefs.label("pressure")
    force_unit = prefs.label("force")
    length_unit = prefs.label("length")
    mass_unit = prefs.label("mass")
    ab_disp = [prefs.area_from_si(kn * math.pi / 4.0 * (throat_diameter + dth) ** 2)
               for kn, dth in zip(channels["kn"], channels["dThroat"])]
    return {
        "Pressure": _single(f"Pc [{pressure_unit}]",
                            [prefs.from_si("pressure", p)
                             for p in channels["pressure"]]),
        "Thrust": _single(f"F [{force_unit}]",
                          [prefs.from_si("force", f) for f in channels["force"]]),
        "Burn area": _single(f"Ab [{prefs.area_label()}]", ab_disp),
        "Kn": _single("Kn [-]", channels["kn"]),
        "Exit pressure": _single(f"Pe [{pressure_unit}]",
                                 [prefs.from_si("pressure", p)
                                  for p in channels["exitPressure"]]),
        "Throat growth": _single(f"\u0394D throat [{length_unit}]",
                                 [prefs.from_si("length", d)
                                  for d in channels["dThroat"]]),
        "Grain mass": _per_grain(f"mass [{mass_unit}]", channels["mass"],
                                 1.0 / prefs.si_per_unit("mass")),
        "Mass flow": _per_grain("\u1e41 [kg/s]", channels["massFlow"]),
        "Mass flux": _per_grain("G [kg/(m\u00b2\u00b7s)]", channels["massFlux"]),
        "Regression": _per_grain(f"web burned [{length_unit}]",
                                 channels["regression"],
                                 1.0 / prefs.si_per_unit("length")),
        "Web left": _per_grain(f"web left [{length_unit}]", channels["web"],
                               1.0 / prefs.si_per_unit("length")),
    }


def worker_config_from_motor(config):
    """The 3D worker's configure dict, derived from a MotorConfig -- the single
    config path for both engines since 5.2. Keys are the pre-5.2 contract
    (gui/CLAUDE.md: append, never rename)."""
    grain = config.grains[0]
    return {
        "shape": grain.type,
        "params": grain.to_params(),
        "ignition_height_pct": config.rsim.ignition_height_pct,
        "At": config.nozzle.throat_area,
        "epsilon": config.nozzle.expansion_ratio,
        "ignition_mode": config.rsim.ignition_mode,
        "propellant": config.propellant,
        "erosive_enabled": config.rsim.erosive_enabled,
        "vc_extra": config.rsim.vc_extra,
        "cd": config.rsim.cd,
        "cstar_eff": config.rsim.cstar_eff,
        "nozzle_eff": config.nozzle.efficiency,
        "div_angle_deg": config.nozzle.div_angle_deg,
        "throat_length": config.nozzle.throat_length,
        "igniter_mass": config.rsim.igniter_mass,
        "igniter_burn_time": config.rsim.igniter_burn_time,
        "dt_macro": config.rsim.dt_macro,
        "voxel_size": config.rsim.voxel_size,
        "max_time": config.rsim.max_time,
    }


class MainWindow(QMainWindow):
    configure_requested = Signal(dict)
    step_requested = Signal()
    run_0d_requested = Signal(object)

    def __init__(self):
        super().__init__()
        self.resize(1500, 900)   # window title is set by _update_title below

        # Unit preferences persist per user, not per motor; adopt them before
        # any LengthSpin exists so inputs are born rendering the saved unit.
        units.preferences.load()

        self.motor_panel = MotorPanel()
        self.plot_panel = PlotPanel()
        self.stats_panel = StatsPanel()
        self.theory_panel = TheoryPanel()
        # Created lazily by _enable_viz; None means VTK has never started.
        self.viz_panel = None

        # Fixed-width editor column, vertical scrolling only. Deliberately NOT
        # a splitter: the first 5.2 layout let the tab pane squeeze the editor
        # until its inputs were buried, and the user asked for less layout
        # freedom, not more (gate feedback). The width is measured off the
        # panel's OWN size hint -- a hardcoded pixel count (430) clipped the
        # column's right edge on displays with different font/DPI scaling,
        # which is exactly where a literal cannot be right for everyone.
        panel_scroll = QScrollArea()
        panel_scroll.setWidget(self.motor_panel)
        panel_scroll.setWidgetResizable(True)
        panel_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        panel_scroll.setFixedWidth(
            self.motor_panel.sizeHint().width()
            + panel_scroll.verticalScrollBar().sizeHint().width()
            + 2 * panel_scroll.frameWidth())

        # 3D View tab: placeholder until the checkbox first loads VTK.
        self._viz_tab = QWidget()
        viz_layout = QVBoxLayout(self._viz_tab)
        self.viz_enable_check = QCheckBox("Enable 3D view (loads VTK)")
        self.viz_enable_check.setToolTip(
            "The 3D burnback view needs VTK, which takes a moment to start and "
            "is useless to the 0D engines. Frames are cached only while it is "
            "enabled, so enable it BEFORE starting a 3D run.")
        self._viz_note = QLabel(
            "The 3D view is off. Enable it before starting a 3D-engine run to "
            "record the burnback playback.")
        self._viz_note.setWordWrap(True)
        viz_layout.addWidget(self.viz_enable_check)
        viz_layout.addWidget(self._viz_note)
        viz_layout.addStretch(1)
        self.viz_enable_check.toggled.connect(self._on_viz_toggled)

        # The slider's cursor drives the 3D playback; the grain-regression
        # image that briefly sat beside the plot was cut at the 5.3 gate (a 0D
        # burn finishes too fast to read as animation, and the editor column's
        # cross-section preview already answers "what shape is this").
        self.plot_panel.cursor_moved.connect(self._on_cursor_moved)

        self.tabs = QTabWidget()
        self.tabs.addTab(self.plot_panel, "Results")
        self.tabs.addTab(self.stats_panel, "Statistics")
        self.tabs.addTab(self._viz_tab, "3D View")
        self.tabs.addTab(self.theory_panel, "Theory")

        central = QWidget()
        central_layout = QHBoxLayout(central)
        central_layout.setContentsMargins(4, 4, 4, 4)
        central_layout.addWidget(panel_scroll)
        central_layout.addWidget(self.tabs, stretch=1)
        self.setCentralWidget(central)

        self._thread = QThread()
        self._worker = SimWorker()
        self._worker.moveToThread(self._thread)
        self._thread.start()

        self.configure_requested.connect(self._worker.configure)
        self.step_requested.connect(self._worker.run_step)
        self.run_0d_requested.connect(self._worker.run_0d)
        self._worker.step_done.connect(self._on_step_done)
        self._worker.sim0d_done.connect(self._on_sim0d_done)

        self.motor_panel.start_clicked.connect(self.start)
        self.motor_panel.pause_clicked.connect(self.pause)
        self.motor_panel.reset_clicked.connect(self.reset)

        self._running = False
        self._configured = False
        self._max_time = None
        self._step_count = 0
        self._cached_burnout = False
        # Raw SI per-step history (t/Pa/N/m^2) for the stats tab + CSV export.
        self._history = {"t": [], "pc": [], "thrust": [], "ab": []}
        self._g_peak = 0.0
        self._stats_meta = None
        self._run_engine = None      # engine of the run the results belong to

        self.document = MotorDocument(self.motor_panel, self)
        self.document.changed.connect(self._update_title)
        self._build_menu()
        self._update_title()

    # -- menu / document ---------------------------------------------------------

    def _build_menu(self):
        file_menu = self.menuBar().addMenu("&File")

        def add(label, slot, shortcut=None, resets=False):
            action = QAction(label, self)
            if shortcut is not None:
                action.setShortcut(shortcut)
            action.triggered.connect(
                (lambda: self._load_action(slot)) if resets else slot)
            file_menu.addAction(action)
            return action

        add("&New", self.document.new, QKeySequence.New, resets=True)
        add("&Open...", self.document.open, QKeySequence.Open, resets=True)
        add("&Save", self.document.save, QKeySequence.Save)
        add("Save &As...", self.document.save_as, QKeySequence.SaveAs)
        file_menu.addSeparator()
        add("&Import openMotor .ric...", self.document.import_ric, resets=True)
        add("&Export openMotor .ric...", self.document.export_ric)

        edit_menu = self.menuBar().addMenu("&Edit")
        preferences_action = QAction("&Preferences...", self)
        preferences_action.triggered.connect(
            lambda: PreferencesDialog(self).exec())
        edit_menu.addAction(preferences_action)
        library_action = QAction("Propellant &library...", self)
        library_action.triggered.connect(self.motor_panel.open_propellant_editor)
        edit_menu.addAction(library_action)

    def _load_action(self, operation):
        """Run a document load (New/Open/Import) and, if it actually loaded,
        drop any in-progress run so the panels start clean under the new motor."""
        if operation():
            self.reset()

    def _update_title(self):
        self.setWindowTitle(
            f"{self.document.title()} -- Solid Rocket Motor "
            "Internal Ballistics Simulator")

    # -- lazy 3D view --------------------------------------------------------------

    def _on_viz_toggled(self, checked):
        if checked and self.viz_panel is None:
            self._enable_viz()
        note = ("3D view active. It records frames for runs STARTED while "
                "enabled." if checked else
                "The 3D view is off. Enable it before starting a 3D-engine "
                "run to record the burnback playback.")
        self._viz_note.setText(note)

    def _enable_viz(self):
        """First activation: import VTK (via viz_panel) and swap the real panel
        into the tab. Import cost lives here so 0D users and offscreen tests
        never pay it."""
        from rocket_sim.gui.viz_panel import VizPanel   # noqa: PLC0415 -- lazy on purpose
        self.viz_panel = VizPanel()
        layout = self._viz_tab.layout()
        layout.insertWidget(2, self.viz_panel, stretch=1)

    # -- run control ----------------------------------------------------------------

    def _confirm_grid_cost(self):
        cost = self.motor_panel.grid_cost()
        if not cost.over_soft_limit:
            return True
        nx, ny, nz = cost.dims
        answer = QMessageBox.question(
            self, "Large grid",
            f"This voxel size gives a {nx} x {ny} x {nz} grid "
            f"({cost.cells:,} cells).\n\n"
            f"Estimated peak memory: ~{cost.total_gb:.1f} GB, and the run will "
            "be slow. If that exceeds your free RAM the simulation may be "
            "killed mid-run.\n\nRun it anyway?",
            QMessageBox.Yes | QMessageBox.No, QMessageBox.No)
        return answer == QMessageBox.Yes

    def _validated_config(self):
        """MotorConfig from the panel, with ERROR alerts shown and blocking.
        Returns None when the run must not start."""
        config = self.motor_panel.to_motor_config()
        if config is None:
            return None
        errors = [a for a in config.validate() if a.level is AlertLevel.ERROR]
        if errors:
            QMessageBox.warning(
                self, "Cannot run",
                "\n".join(str(a) for a in errors))
            return None
        return config

    def start(self):
        if self.motor_panel.engine() == "3d":
            self._start_3d()
        else:
            self._start_0d()

    def _start_0d(self):
        """The whole burn in one worker call. Start is re-enabled by
        _on_sim0d_done; there is no pause and no re-arm chain."""
        config = self._validated_config()
        if config is None:
            return
        self.reset()
        self.motor_panel.start_button.setEnabled(False)
        self._run_engine = config.rsim.engine
        envelope = sum(
            math.pi * g.to_params().outer_radius**2 * g.to_params().length
            for g in config.grains)
        self._stats_meta = {
            "at": config.nozzle.throat_area,
            "epsilon": config.nozzle.expansion_ratio,
            "grain_length": sum(g.to_params().length for g in config.grains),
            "chamber_volume": envelope + config.rsim.vc_extra,
            "propellant": config.propellant,
        }
        self.run_0d_requested.emit(config)

    def _on_sim0d_done(self, payload):
        self.motor_panel.start_button.setEnabled(True)
        if not payload["success"]:
            QMessageBox.warning(
                self, "Simulation failed", "\n".join(payload["alerts"]))
            return

        channels = payload["channels"]
        at = self._stats_meta["at"] if self._stats_meta else 0.0
        throat_diameter = math.sqrt(4.0 * at / math.pi) if at else 0.0
        series = _series_from_channels(channels, throat_diameter)
        self.plot_panel.set_data(channels["time"], series, _DEFAULT_CHANNEL)

        # The stats panel keeps its SI history contract; rebuild Ab in SI
        # rather than un-converting the display series.
        ab_si = [kn * math.pi / 4.0 * (throat_diameter + dth) ** 2
                 for kn, dth in zip(channels["kn"], channels["dThroat"])]
        self._history = {
            "t": list(channels["time"]),
            "pc": list(channels["pressure"]),
            "thrust": list(channels["force"]),
            "ab": ab_si,
        }

        meta = dict(self._stats_meta or {})
        meta["port_area0"] = payload.get("port_area0")
        meta["g_peak"] = payload.get("peak_mass_flux", 0.0)
        self.stats_panel.update_stats(
            self._history, m_prop=payload.get("propellant_mass"), meta=meta)
        if payload["alerts"]:
            QMessageBox.information(
                self, "Simulation notes", "\n".join(payload["alerts"]))

    def _on_cursor_moved(self, index):
        """The results slider parks a finished 3D run's playback on the frame
        nearest the selected time."""
        if (self._run_engine == "3d" and self.viz_panel is not None
                and index < len(self._history["t"])):
            self.viz_panel.show_time(self._history["t"][index])

    def _start_3d(self):
        if self.motor_panel.is_modified() or not self._configured:
            self.reset()
            if not self._configure_3d():
                return
            self.motor_panel.clear_modified()
            # The worker answers configure with the t=0 initial sample; its
            # arrival in _on_step_done arms the stepping chain. Requesting a
            # step here as well would interleave TWO re-arm chains.
            self._running = True
            return
        self._running = True
        self._request_step()

    def _configure_3d(self):
        """Returns True on success, False if validation failed (dialog already
        shown) or the user declined an oversized grid."""
        config = self._validated_config()
        if config is None:
            return False
        if not self._confirm_grid_cost():
            return False
        cfg = worker_config_from_motor(config)
        grid = geometry.make_grid_isotropic(
            cfg["params"].outer_radius, cfg["params"].length, cfg["voxel_size"],
            warn_over_soft_limit=False,   # _confirm_grid_cost already asked
        )
        if self.viz_panel is not None:
            self.viz_panel.set_grid(grid, outer_radius=cfg["params"].outer_radius)
        prefs = units.preferences
        labels = (f"Pc [{prefs.label('pressure')}]",
                  f"F [{prefs.label('force')}]",
                  f"Ab [{prefs.area_label()}]", "Kn [-]")
        self.plot_panel.begin_run(
            {name: _single(label) for name, label in zip(_3D_SERIES, labels)},
            _DEFAULT_CHANNEL)
        self.stats_panel.clear()
        self._run_engine = "3d"
        self._max_time = cfg["max_time"]
        self._cached_burnout = False
        self._history = {"t": [], "pc": [], "thrust": [], "ab": []}
        self._g_peak = 0.0
        params = cfg["params"]
        self._stats_meta = {
            "at": cfg["At"],
            "epsilon": cfg["epsilon"],
            "grain_length": params.length,
            "chamber_volume": cfg["vc_extra"] + math.pi * params.outer_radius**2 * params.length,
            "propellant": cfg["propellant"],
        }

        worker_cfg = dict(cfg)
        worker_cfg["grid"] = grid
        self.configure_requested.emit(worker_cfg)
        self._configured = True
        return True

    def pause(self):
        self._running = False

    def reset(self):
        self._running = False
        self._configured = False
        self._max_time = None
        self._step_count = 0
        self._cached_burnout = False
        self._history = {"t": [], "pc": [], "thrust": [], "ab": []}
        self._g_peak = 0.0
        self._stats_meta = None
        self._run_engine = None
        self.motor_panel.start_button.setEnabled(True)
        self.plot_panel.reset()
        if self.viz_panel is not None:
            self.viz_panel.clear()
        self.stats_panel.clear()

    def _request_step(self):
        if self._running:
            self.step_requested.emit()

    def _on_step_done(self, result):
        self._step_count += 1
        at = self._stats_meta["at"] if self._stats_meta else 0.0
        prefs = units.preferences
        self.plot_panel.append_sample(result["t"], {
            "Pressure": prefs.from_si("pressure", result["pc"]),
            "Thrust": prefs.from_si("force", result["thrust"]),
            "Burn area": prefs.area_from_si(result["ab"]),
            "Kn": result["ab"] / at if at else 0.0,
        })
        for key in ("t", "pc", "thrust", "ab"):
            self._history[key].append(result[key])
        self._g_peak = max(self._g_peak, result.get("g_max", 0.0))

        # Cache the geometry, do NOT render it (compute/visualise decoupling).
        # Only when the 3D view has been enabled -- otherwise VTK never starts.
        # phi is static through the post-burnout blowdown tail, so cache only
        # while still burning, plus one final frame at the burnout instant.
        if self.viz_panel is not None:
            if not result["burned_out"]:
                self.viz_panel.cache_frame(result["phi"], result["t"])
            elif not self._cached_burnout:
                self.viz_panel.cache_frame(result["phi"], result["t"])
                self._cached_burnout = True

        finished = (not result["active"]) or (
            self._max_time is not None and result["t"] >= self._max_time
        )
        if finished:
            self._running = False
            # The solver is spent: the next Start must reconfigure -- a fresh
            # run -- even with a clean dirty flag. Leaving _configured True
            # here sent Start down the resume branch, where it stepped the
            # exhausted solver once and stopped; any legitimate edit that does
            # NOT touch the dirty flag (unit preferences, a propellant-library
            # data edit) then looked like a dead Start button. Pause is not
            # finished, so pause/resume still skips the reconfigure.
            self._configured = False
            if self.viz_panel is not None:
                self.viz_panel.build_playback()
            meta = dict(self._stats_meta or {})
            meta["port_area0"] = result.get("port_area0")
            meta["g_peak"] = self._g_peak
            self.stats_panel.update_stats(
                self._history, m_prop=result.get("m_prop"), meta=meta)
            return
        if self._running:
            QTimer.singleShot(STEP_RE_ARM_DELAY_MS, self._request_step)

    def closeEvent(self, event):
        self._running = False
        self._thread.quit()
        self._thread.wait()
        super().closeEvent(event)
