"""Results area (Step 5.3, revised at the user gate): ONE channel-selectable
plot over a time slider.

The 2x2 grid is gone -- with a channel combo, four fixed panes were redundant
and each was a quarter the size it could be (user feedback). One large plot,
one combo choosing the channel, and the slider scrubbing a cursor line.

The panel is deliberately dumb about physics: main_window prepares every
series -- values, labels, one column per grain -- and this module only stores,
selects and draws them. Two feeds, matching the two run styles:

    set_data(time, series, default)     -- 0D: the whole burn at once
    begin_run(series, default)          -- 3D: declare the channels, then
    append_sample(t, {name: value})        append one sample per macro step

Live axis behavior: autoscaling every appended sample re-fit the axes each
step, so the whole plot visibly wobbled through a 3D run (user feedback).
Live limits now only ever EXPAND, and expand with 25% headroom, so a rescale
happens a handful of times per run instead of every step; the final
set-or-finish redraw snaps to a tight fit.
"""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox, QHBoxLayout, QLabel, QPushButton, QSlider, QVBoxLayout,
    QWidget)


class PlotPanel(QWidget):
    cursor_moved = Signal(int)      # sample index under the slider
    overlay_requested = Signal()    # "Overlay test data..." (main_window loads)
    overlay_clear_requested = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        combo_row = QHBoxLayout()
        combo_row.addWidget(QLabel("Channel"))
        self.combo = QComboBox()
        self.combo.currentIndexChanged.connect(lambda *_: self._redraw(live=False))
        combo_row.addWidget(self.combo, stretch=1)
        self.overlay_button = QPushButton("Overlay test data...")
        self.overlay_button.clicked.connect(self.overlay_requested)
        self.clear_overlay_button = QPushButton("Clear overlay")
        self.clear_overlay_button.clicked.connect(self.overlay_clear_requested)
        self.clear_overlay_button.setEnabled(False)
        combo_row.addWidget(self.overlay_button)
        combo_row.addWidget(self.clear_overlay_button)
        layout.addLayout(combo_row)

        self._figure = Figure(figsize=(7.5, 5.0))
        self.canvas = FigureCanvasQTAgg(self._figure)
        self.ax = self._figure.add_subplot(111)
        layout.addWidget(self.canvas, stretch=1)

        slider_row = QHBoxLayout()
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setRange(0, 0)
        self.slider.setEnabled(False)
        self.time_label = QLabel("-")
        self.time_label.setMinimumWidth(110)
        slider_row.addWidget(QLabel("Time"))
        slider_row.addWidget(self.slider, stretch=1)
        slider_row.addWidget(self.time_label)
        layout.addLayout(slider_row)
        self.slider.valueChanged.connect(self._on_slider)

        self._time = []
        self._series = {}
        self._cursor = None
        self._live_xmax = 0.0
        self._live_ymin = 0.0
        self._live_ymax = 0.0
        # Measured test-stand series, {channel: {"time", "values", "label"}}
        # in DISPLAY units (main_window re-pushes them per run, when units are
        # minted). Deliberately SURVIVES reset/begin_run/set_data: the whole
        # point of an overlay is comparing it against the next run.
        self._overlays = {}

    # -- overlay ------------------------------------------------------------------

    def set_overlay(self, overlays):
        self._overlays = dict(overlays)
        self.clear_overlay_button.setEnabled(bool(self._overlays))
        # Before any run the combo is empty; offer the overlay's channels so
        # freshly loaded test data is visible immediately.
        if self.combo.count() == 0 and self._overlays:
            self._set_options(list(self._overlays), next(iter(self._overlays)))
        self._redraw(live=False)

    def clear_overlay(self):
        self._overlays = {}
        self.clear_overlay_button.setEnabled(False)
        self._redraw(live=False)

    def overlay(self, name):
        return self._overlays[name]

    # -- data feeds -------------------------------------------------------------

    def reset(self):
        self._time = []
        self._series = {}
        self.combo.blockSignals(True)
        self.combo.clear()
        self.combo.blockSignals(False)
        if self._overlays:      # the overlay outlives the run it compared to
            self._set_options(list(self._overlays), next(iter(self._overlays)))
        self.slider.blockSignals(True)
        self.slider.setRange(0, 0)
        self.slider.setEnabled(False)
        self.slider.blockSignals(False)
        self.time_label.setText("-")
        self._redraw(live=False)

    def set_data(self, time, series, default):
        """The whole run at once (the 0D path). `series` maps a display name to
        {"label": axis label, "columns": [[...], ...], "legend": [...]}."""
        self._time = list(time)
        self._series = series
        self._set_options(list(series), default)
        self._redraw(live=False)
        self._arm_slider()

    def begin_run(self, series, default):
        """Declare the channels of a stepped (3D) run; samples arrive through
        append_sample. Columns in `series` start empty."""
        self._time = []
        self._series = series
        self._live_xmax = 0.0
        self._live_ymin = 0.0
        self._live_ymax = 0.0
        self._set_options(list(series), default)
        self._redraw(live=False)
        self.slider.blockSignals(True)
        self.slider.setRange(0, 0)
        self.slider.setEnabled(False)
        self.slider.blockSignals(False)

    def append_sample(self, t, values):
        """One live sample: values maps series name -> scalar (single-column
        series only; the 3D path has no per-grain channels)."""
        self._time.append(t)
        for name, value in values.items():
            self._series[name]["columns"][0].append(value)
        self._redraw(live=True)
        self._arm_slider()

    def _set_options(self, names, default):
        self.combo.blockSignals(True)
        self.combo.clear()
        self.combo.addItems(names)
        if default in names:
            self.combo.setCurrentText(default)
        self.combo.blockSignals(False)

    def _arm_slider(self):
        last = len(self._time) - 1
        self.slider.blockSignals(True)
        self.slider.setRange(0, max(0, last))
        self.slider.setValue(max(0, last))
        self.slider.setEnabled(last > 0)
        self.slider.blockSignals(False)
        if self._time:
            self.time_label.setText(f"t = {self._time[-1]:.3f} s")

    # -- introspection (tests, main_window) --------------------------------------

    def selected(self):
        return self.combo.currentText()

    def sample_count(self):
        return len(self._time)

    def series(self, name):
        return self._series[name]["columns"]

    def time_at(self, index):
        return self._time[index]

    # -- drawing ------------------------------------------------------------------

    def _redraw(self, live):
        ax = self.ax
        ax.clear()
        self._cursor = None
        ax.set_xlabel("t [s]")
        entry = self._series.get(self.selected())
        overlay = self._overlays.get(self.selected())
        if overlay is not None and overlay["time"]:
            ax.plot(overlay["time"], overlay["values"], linestyle="--",
                    linewidth=1.2, color="tab:orange", label=overlay["label"])
            if entry is None or not self._time:
                ax.set_ylabel(overlay["label"])
                ax.legend(fontsize=8, loc="best")
                ax.relim()
                ax.autoscale_view()
        if entry is not None and self._time:
            for column, name in zip(entry["columns"], entry["legend"]):
                ax.plot(self._time[:len(column)], column,
                        label=name or "simulated", linewidth=1.4)
            ax.set_ylabel(entry["label"])
            if len(entry["columns"]) > 1 or overlay is not None:
                ax.legend(fontsize=8, loc="best")
            if live:
                self._expand_only_limits(ax, entry)
            else:
                self._live_xmax = 0.0
                self._live_ymin = 0.0
                self._live_ymax = 0.0
                ax.relim()
                ax.autoscale_view()
        self._figure.tight_layout()
        self.canvas.draw_idle()

    def _expand_only_limits(self, ax, entry):
        """Live runs: never shrink, expand with 25% headroom -- the axes jump a
        few times per run instead of wobbling on every sample."""
        data_xmax = self._time[-1]
        if data_xmax > self._live_xmax:
            self._live_xmax = 1.25 * data_xmax
        latest = [column[-1] for column in entry["columns"] if column]
        if latest:
            low, high = min(latest), max(latest)
            if high > self._live_ymax:
                self._live_ymax = 1.25 * high
            if low < self._live_ymin:
                self._live_ymin = 1.25 * low
        ax.set_xlim(0.0, max(self._live_xmax, 1e-9))
        span = self._live_ymax - self._live_ymin
        ax.set_ylim(self._live_ymin, self._live_ymax + 0.02 * max(span, 1e-9))

    # -- cursor -------------------------------------------------------------------

    def _on_slider(self, index):
        if not self._time:
            return
        index = max(0, min(index, len(self._time) - 1))
        t = self._time[index]
        self.time_label.setText(f"t = {t:.3f} s  [{index + 1}/{len(self._time)}]")
        if self._cursor is not None:
            self._cursor.remove()
        self._cursor = self.ax.axvline(t, color="0.4", linewidth=0.9,
                                       linestyle="--")
        self.canvas.draw_idle()
        self.cursor_moved.emit(index)
