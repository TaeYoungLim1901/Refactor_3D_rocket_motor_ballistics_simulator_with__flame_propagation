"""Main GUI window: param panel (left) + 3D view (right) + P-t/F-t plots (bottom).

The simulation runs on a worker QThread. main_window uses a re-arm pattern
(QTimer.singleShot scheduled from the step_done handler) rather than a raw
repeating QTimer, so a slow step never causes overlapping step requests.
"""

from PySide6.QtCore import QThread, QTimer, Qt, Signal
from PySide6.QtWidgets import QMainWindow, QSplitter, QWidget

from rocket_sim import geometry
from rocket_sim.gui.param_panel import ParamPanel
from rocket_sim.gui.plot_panel import PlotPanel
from rocket_sim.gui.sim_worker import SimWorker
from rocket_sim.gui.viz_panel import VizPanel

STEP_RE_ARM_DELAY_MS = 10
# Volumetric rendering (clip_scalar on the phi field, see viz_panel.py) is
# materially more expensive than the old isosurface contour, especially at
# the higher grid resolutions requirement 4 targets (~0.1-0.2s/frame at
# 128 voxels/axis, benchmarked) -- so the 3D view is refreshed only every
# Nth physics step, decoupling render cadence from the (much cheaper,
# narrow-band) physics step cadence. The P-t/F-t plots still update every
# step, since those are cheap.
RENDER_EVERY_N_STEPS = 3


class MainWindow(QMainWindow):
    configure_requested = Signal(dict)
    step_requested = Signal()

    def __init__(self):
        super().__init__()
        self.setWindowTitle("KNSB Solid Rocket Motor Internal Ballistics Simulator")
        self.resize(1400, 900)

        self.param_panel = ParamPanel()
        self.viz_panel = VizPanel()
        self.plot_panel = PlotPanel()

        right_splitter = QSplitter(Qt.Orientation.Vertical)
        right_splitter.addWidget(self.viz_panel)
        right_splitter.addWidget(self.plot_panel)
        right_splitter.setStretchFactor(0, 3)
        right_splitter.setStretchFactor(1, 1)

        main_splitter = QSplitter(Qt.Orientation.Horizontal)
        main_splitter.addWidget(self.param_panel)
        main_splitter.addWidget(right_splitter)
        main_splitter.setStretchFactor(0, 1)
        main_splitter.setStretchFactor(1, 3)
        self.setCentralWidget(main_splitter)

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

    def _configure(self):
        cfg = self.param_panel.get_config()
        grid = geometry.make_grid(
            cfg["params"].outer_radius, cfg["params"].length,
            cfg["resolution"], cfg["resolution"], cfg["resolution"],
        )
        self.viz_panel.set_grid(grid, outer_radius=cfg["params"].outer_radius)
        self.plot_panel.reset()
        self._max_time = cfg["max_time"]

        worker_cfg = dict(cfg)
        worker_cfg["grid"] = grid
        self.configure_requested.emit(worker_cfg)
        self._configured = True

    def start(self):
        if not self._configured:
            self._configure()
        self._running = True
        self._request_step()

    def pause(self):
        self._running = False

    def reset(self):
        self._running = False
        self._configured = False
        self._max_time = None
        self._step_count = 0
        self.plot_panel.reset()
        self.viz_panel.clear()

    def _request_step(self):
        if self._running:
            self.step_requested.emit()

    def _on_step_done(self, result):
        self._step_count += 1
        self.plot_panel.append(result["t"], result["pc"], result["thrust"])

        finished = (not result["active"]) or (
            self._max_time is not None and result["t"] >= self._max_time
        )
        # Volumetric re-render is throttled (RENDER_EVERY_N_STEPS) since it's
        # materially more expensive than the plots at the higher grid
        # resolutions requirement 4 targets; always render on the final
        # step so the finished (or fully hollowed-out) state is shown.
        if finished or self._step_count % RENDER_EVERY_N_STEPS == 0:
            self.viz_panel.update_solid_volume(result["phi"])

        if finished:
            self._running = False
            return
        if self._running:
            QTimer.singleShot(STEP_RE_ARM_DELAY_MS, self._request_step)

    def closeEvent(self, event):
        self._running = False
        self._thread.quit()
        self._thread.wait()
        super().closeEvent(event)
