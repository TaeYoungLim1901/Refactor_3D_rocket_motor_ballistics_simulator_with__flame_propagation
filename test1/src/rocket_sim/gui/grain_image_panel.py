"""Grain regression image (Step 5.3): the web map, with the burning front at
the slider's instant.

For a 0D run the worker ships each grain's DISPLAY web map -- the same
`skfmm.distance` field `regression2d` burns along, at a coarser display
resolution -- and this panel shows it as an image: color is the web distance a
surface element burns through, and the red contour is the front's position at
the time selected on the results slider (the level set {web_map == regression}
IS the burning outline at that regression depth, which is the whole point of
the map).

Shapes without a 2D cross-section (conical, end burner) get a caption instead;
3D runs have their own view (the 3D tab) and leave this panel at its
placeholder.
"""

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtWidgets import QComboBox, QLabel, QVBoxLayout, QWidget

_PLACEHOLDER = "0D runs show the grain\nregression map here."


class GrainImagePanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        self.grain_combo = QComboBox()
        self.grain_combo.currentIndexChanged.connect(lambda *_: self._redraw())
        layout.addWidget(self.grain_combo)

        self._figure = Figure(figsize=(2.8, 2.8))
        self.canvas = FigureCanvasQTAgg(self._figure)
        self.ax = self._figure.add_subplot(111)
        layout.addWidget(self.canvas, stretch=1)
        self.caption = QLabel("")
        self.caption.setWordWrap(True)
        layout.addWidget(self.caption)

        self._maps = []            # per grain: dict(web_map, cell, wall_web) or None
        self._regressions = []     # per sample: [reg of grain 0, reg of grain 1, ...]
        self._sample = 0
        self.clear()

    def clear(self):
        self._maps = []
        self._regressions = []
        self._sample = 0
        self.grain_combo.blockSignals(True)
        self.grain_combo.clear()
        self.grain_combo.setEnabled(False)
        self.grain_combo.blockSignals(False)
        self.caption.setText("")
        ax = self.ax
        ax.clear()
        ax.set_axis_off()
        ax.text(0.5, 0.5, _PLACEHOLDER, ha="center", va="center",
                fontsize=8, transform=ax.transAxes, color="0.45")
        self.canvas.draw_idle()

    def set_motor(self, maps, names, regressions):
        """`maps` per grain: None or {"web_map": 2D ndarray (NaN outside the
        grain), "cell": m/px, "wall_web": m}; `names` the combo rows;
        `regressions` the per-sample per-grain regression channel."""
        self._maps = maps
        self._regressions = regressions
        self._sample = max(0, len(regressions) - 1)
        self.grain_combo.blockSignals(True)
        self.grain_combo.clear()
        self.grain_combo.addItems(names)
        self.grain_combo.setEnabled(len(names) > 1)
        self.grain_combo.blockSignals(False)
        self._redraw()

    def set_sample(self, index):
        """Slider hook: move the front contour to sample `index`."""
        if not self._maps:
            return
        self._sample = max(0, min(index, len(self._regressions) - 1))
        self._redraw()

    def _redraw(self):
        grain = self.grain_combo.currentIndex()
        ax = self.ax
        ax.clear()
        ax.set_axis_off()
        if not self._maps or grain < 0:
            ax.text(0.5, 0.5, _PLACEHOLDER, ha="center", va="center",
                    fontsize=8, transform=ax.transAxes, color="0.45")
            self.caption.setText("")
            self.canvas.draw_idle()
            return

        entry = self._maps[grain]
        regression = (self._regressions[self._sample][grain]
                      if self._regressions else 0.0)
        if entry is None:
            ax.text(0.5, 0.5, "no 2D cross-section\n(conical / end burner)",
                    ha="center", va="center", fontsize=8,
                    transform=ax.transAxes, color="0.45")
        else:
            web_map, cell = entry["web_map"], entry["cell"]
            half = web_map.shape[0] * cell / 2.0
            extent = (-half, half, -half, half)
            # .T + origin="lower": web_map is indexed [x, y] (meshgrid "ij");
            # imshow wants rows = y.
            ax.imshow(web_map.T * 1e3, origin="lower", extent=extent,
                      cmap="viridis")
            if 0.0 < regression < entry["wall_web"]:
                ax.contour(web_map.T, levels=[regression], origin="lower",
                           extent=extent, colors="red", linewidths=1.4)
            ax.set_xlim(-half, half)
            ax.set_ylim(-half, half)
            ax.set_aspect("equal")
        consumed = (min(regression / entry["wall_web"], 1.0) * 100.0
                    if entry is not None and entry["wall_web"] > 0.0 else 0.0)
        self.caption.setText(
            f"web burned: {regression * 1e3:.2f} mm"
            + (f"  ({consumed:.0f}% of wall)" if entry is not None else ""))
        self._figure.tight_layout()
        self.canvas.draw_idle()
