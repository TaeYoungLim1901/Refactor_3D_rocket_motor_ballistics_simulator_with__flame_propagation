"""Main GUI window: a File menu over four tabs -- Parameters / 3D View /
Graphs / Motor Statistics.

The simulation runs on a worker QThread. main_window uses a re-arm pattern
(QTimer.singleShot scheduled from the step_done handler) rather than a raw
repeating QTimer, so a slow step never causes overlapping step requests.

Compute and visualisation are decoupled (requirement 4): during the run the
3D view is never rendered -- each step's phi is only cached (viz_panel.cache_
frame). When the run finishes, viz_panel.build_playback() turns the cache into
a smooth, scrubbable animation. The Pc/F/Ab plots still update live every step
(they are cheap).

The File menu (New/Open/Save/Save As, Import/Export .ric) is a MotorDocument
(gui/document.py) driving the ParamPanel through its motor-config adapters;
main_window only owns the menu wiring and the window title.
"""

import math

from PySide6.QtCore import QThread, QTimer, Signal
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QHBoxLayout, QMainWindow, QMessageBox, QTabWidget, QWidget)

from rocket_sim import geometry
from rocket_sim.gui.document import MotorDocument
from rocket_sim.gui.param_panel import ParamPanel
from rocket_sim.gui.plot_panel import PlotPanel
from rocket_sim.gui.sim_worker import SimWorker
from rocket_sim.gui.stats_panel import StatsPanel
from rocket_sim.gui.theory_panel import TheoryPanel
from rocket_sim.gui.viz_panel import VizPanel

STEP_RE_ARM_DELAY_MS = 10


class MainWindow(QMainWindow):
    configure_requested = Signal(dict)
    step_requested = Signal()

    def __init__(self):
        super().__init__()
        self.resize(1400, 900)   # window title is set by _update_title below

        self.param_panel = ParamPanel()
        self.viz_panel = VizPanel()
        self.plot_panel = PlotPanel()
        self.stats_panel = StatsPanel()

        # Parameters live in their own tab (4 tabs total, user request):
        # fullscreen no longer buries the nozzle sketch in a squeezed side
        # pane. The panel lays its groups out in columns; left-aligned.
        param_tab = QWidget()
        param_layout = QHBoxLayout(param_tab)
        param_layout.addWidget(self.param_panel)
        param_layout.addStretch(1)

        self.theory_panel = TheoryPanel()

        tabs = QTabWidget()
        tabs.addTab(param_tab, "Parameters")
        tabs.addTab(self.viz_panel, "3D View")
        tabs.addTab(self.plot_panel, "Graphs")
        tabs.addTab(self.stats_panel, "Motor Statistics")
        tabs.addTab(self.theory_panel, "Theory")
        self.setCentralWidget(tabs)

        # File menu over the tabs: the document drives the ParamPanel through
        # its motor-config adapters. Opening a document resets any run in
        # progress so stale plots/frames do not linger under the new motor.
        self.document = MotorDocument(self.param_panel, self)
        self.document.changed.connect(self._update_title)
        self._build_menu()
        self._update_title()

        self._thread = QThread()
        self._worker = SimWorker()
        self._worker.moveToThread(self._thread)
        self._thread.start()

        self.configure_requested.connect(self._worker.configure)
        self.step_requested.connect(self._worker.run_step)
        self._worker.step_done.connect(self._on_step_done)

        self.param_panel.start_clicked.connect(self.start)
        self.param_panel.pause_clicked.connect(self.pause)
        self.param_panel.reset_clicked.connect(self.reset)

        self._running = False
        self._configured = False
        self._max_time = None
        self._step_count = 0
        self._cached_burnout = False
        # Raw SI per-step history (t/Pa/N/m^2) for the stats tab + CSV export.
        # Kept separate from PlotPanel's lists, which store display-converted
        # values (MPa, cm^2).
        self._history = {"t": [], "pc": [], "thrust": [], "ab": []}
        self._g_peak = 0.0
        self._stats_meta = None

    def _build_menu(self):
        """A File menu whose load actions (New/Open/Import) reset the running
        simulation on success, so a stale playback never sits under a new
        motor. Save/Export do not touch the run."""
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

    def _load_action(self, operation):
        """Run a document load (New/Open/Import) and, if it actually loaded,
        drop any in-progress run so the panels start clean under the new motor.
        """
        if operation():
            self.reset()

    def _update_title(self):
        self.setWindowTitle(
            f"{self.document.title()} -- Solid Rocket Motor "
            "Internal Ballistics Simulator")

    def _confirm_grid_cost(self):
        """Large grids are permitted -- the user is told what one will cost and
        decides. Returns False only if they decline. Nothing is allocated here.
        """
        cost = self.param_panel.grid_cost()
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

    def _configure(self):
        """Returns True on success, False if the params failed validation
        (get_config already showed the warning dialog) or the user declined an
        oversized grid."""
        cfg = self.param_panel.get_config()
        if cfg is None:
            return False
        if not self._confirm_grid_cost():
            return False
        # Cubic-voxel grid derived from the target voxel edge length (dx == dy
        # == dz), not a single shared grid count -- see geometry.make_grid_
        # isotropic and param_panel's "Target voxel size" input.
        grid = geometry.make_grid_isotropic(
            cfg["params"].outer_radius, cfg["params"].length, cfg["voxel_size"],
            warn_over_soft_limit=False,   # _confirm_grid_cost already asked
        )
        self.viz_panel.set_grid(grid, outer_radius=cfg["params"].outer_radius)
        self.plot_panel.reset()
        self.plot_panel.set_throat_area(cfg["At"])
        self.stats_panel.clear()
        self._max_time = cfg["max_time"]
        self._cached_burnout = False
        self._history = {"t": [], "pc": [], "thrust": [], "ab": []}
        self._g_peak = 0.0
        # Static config facts the stats panel needs alongside the history
        # (chamber volume = grain envelope + extra free volume, both known
        # exactly at configure time).
        p = cfg["params"]
        self._stats_meta = {
            "at": cfg["At"],
            "epsilon": cfg["epsilon"],
            "grain_length": p.length,
            "chamber_volume": cfg["vc_extra"] + math.pi * p.outer_radius**2 * p.length,
            # volume loading and the ideal Cf depend on the propellant, not on
            # the KNSB constants the stats panel used to hardcode.
            "propellant": cfg["propellant"],
        }

        worker_cfg = dict(cfg)
        worker_cfg["grid"] = grid
        self.configure_requested.emit(worker_cfg)
        self._configured = True
        return True

    def start(self):
        if self.param_panel.is_modified() or not self._configured:
            self.reset()
            if not self._configure():
                return
            self.param_panel.clear_modified()
            # The worker answers configure with the t=0 initial sample;
            # its arrival in _on_step_done arms the stepping chain.
            # Requesting a step here as well would interleave TWO re-arm
            # chains (overlapping step requests -- exactly what the re-arm
            # pattern exists to prevent).
            self._running = True
            return
        self._running = True
        self._request_step()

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
        self.plot_panel.reset()
        self.viz_panel.clear()
        self.stats_panel.clear()

    def _request_step(self):
        if self._running:
            self.step_requested.emit()

    def _on_step_done(self, result):
        self._step_count += 1
        self.plot_panel.append(result["t"], result["pc"], result["thrust"], result["ab"])
        for key in ("t", "pc", "thrust", "ab"):
            self._history[key].append(result[key])
        self._g_peak = max(self._g_peak, result.get("g_max", 0.0))

        # Cache the geometry, do NOT render it (compute/visualise decoupling).
        # phi is static through the post-burnout blowdown tail, so cache only
        # while still burning -- plus one final frame at the burnout instant so
        # the fully-hollowed shape is the animation's last frame.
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
            # Build the scrubbable, exportable playback from the cached frames.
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
