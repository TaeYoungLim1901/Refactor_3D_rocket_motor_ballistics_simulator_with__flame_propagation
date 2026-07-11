"""Results area (Step 5.3): four channel-selectable subplots + a time slider.

The 2x2 arrangement survives from the first GUI, but each cell now owns its
own canvas and a combo choosing WHICH channel it shows, because the 0D engines
brought a channel table (per-grain mass/flux/regression/web, exit pressure,
throat growth) where the 3D path has four series. The panel is deliberately
dumb about physics: main_window prepares every series -- values, labels, one
column per grain -- and this module only stores, selects and draws them.

Two feeds, matching the two run styles:

    set_data(time, series, defaults)    -- 0D: the whole burn at once
    begin_run(series, defaults)         -- 3D: declare the channels, then
    append_sample(t, {name: value})        append one sample per macro step

The slider under the grid scrubs a cursor line across all four plots and emits
`cursor_moved(index)`; main_window routes that to the grain-regression image
(0D) and the 3D playback (nearest frame by time).
"""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox, QGridLayout, QHBoxLayout, QLabel, QSlider, QVBoxLayout, QWidget)


class _PlotCell(QWidget):
    """One subplot: a channel combo over its own canvas."""

    def __init__(self, on_change, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        self.combo = QComboBox()
        self.combo.currentIndexChanged.connect(lambda *_: on_change(self))
        layout.addWidget(self.combo)

        self._figure = Figure(figsize=(4.2, 2.8))
        self.canvas = FigureCanvasQTAgg(self._figure)
        self.ax = self._figure.add_subplot(111)
        self.ax.set_box_aspect(2.0 / 3.0)
        layout.addWidget(self.canvas, stretch=1)
        self._cursor = None

    def selected(self):
        return self.combo.currentText()

    def set_options(self, names, selected):
        self.combo.blockSignals(True)
        self.combo.clear()
        self.combo.addItems(names)
        if selected in names:
            self.combo.setCurrentText(selected)
        self.combo.blockSignals(False)

    def redraw(self, time, series):
        ax = self.ax
        ax.clear()
        ax.set_box_aspect(2.0 / 3.0)
        ax.set_xlabel("t [s]")
        self._cursor = None
        entry = series.get(self.selected())
        if entry is not None and time:
            for column, name in zip(entry["columns"], entry["legend"]):
                ax.plot(time[:len(column)], column,
                        label=name, linewidth=1.2)
            ax.set_ylabel(entry["label"])
            if len(entry["columns"]) > 1:
                ax.legend(fontsize=7, loc="best")
            ax.relim()
            ax.autoscale_view()
        self._figure.tight_layout()
        self.canvas.draw_idle()

    def draw_cursor(self, t):
        if self._cursor is not None:
            self._cursor.remove()
            self._cursor = None
        if t is not None:
            self._cursor = self.ax.axvline(t, color="0.4", linewidth=0.9,
                                           linestyle="--")
        self.canvas.draw_idle()


class PlotPanel(QWidget):
    cursor_moved = Signal(int)      # sample index under the slider

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        grid = QGridLayout()
        grid.setSpacing(4)
        self._cells = [_PlotCell(self._on_cell_changed) for _ in range(4)]
        for i, cell in enumerate(self._cells):
            grid.addWidget(cell, i // 2, i % 2)
        layout.addLayout(grid, stretch=1)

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

    # -- data feeds -------------------------------------------------------------

    def reset(self):
        self._time = []
        self._series = {}
        self.slider.blockSignals(True)
        self.slider.setRange(0, 0)
        self.slider.setEnabled(False)
        self.slider.blockSignals(False)
        self.time_label.setText("-")
        for cell in self._cells:
            cell.set_options([], "")
            cell.redraw([], {})

    def set_data(self, time, series, defaults):
        """The whole run at once (the 0D path). `series` maps a display name to
        {"label": axis label, "columns": [[...], ...], "legend": [...]};
        `defaults` are the four initial combo selections."""
        self._time = list(time)
        self._series = series
        names = list(series)
        for cell, default in zip(self._cells, defaults):
            cell.set_options(names, default)
            cell.redraw(self._time, self._series)
        self._arm_slider()

    def begin_run(self, series, defaults):
        """Declare the channels of a stepped (3D) run; samples arrive through
        append_sample. Columns in `series` start empty."""
        self._time = []
        self._series = series
        names = list(series)
        for cell, default in zip(self._cells, defaults):
            cell.set_options(names, default)
            cell.redraw(self._time, self._series)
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
        for cell in self._cells:
            cell.redraw(self._time, self._series)
        self._arm_slider()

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

    def sample_count(self):
        return len(self._time)

    def series(self, name):
        return self._series[name]["columns"]

    def time_at(self, index):
        return self._time[index]

    # -- selection / cursor -------------------------------------------------------

    def _on_cell_changed(self, cell):
        cell.redraw(self._time, self._series)

    def _on_slider(self, index):
        if not self._time:
            return
        index = max(0, min(index, len(self._time) - 1))
        t = self._time[index]
        self.time_label.setText(f"t = {t:.3f} s  [{index + 1}/{len(self._time)}]")
        for cell in self._cells:
            cell.draw_cursor(t)
        self.cursor_moved.emit(index)
