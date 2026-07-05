"""Left panel: chamber/grain/nozzle parameters and ignition-region selector."""

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox, QDoubleSpinBox, QFormLayout, QGroupBox, QPushButton,
    QSpinBox, QStackedWidget, QVBoxLayout, QWidget,
)

from rocket_sim.grain_shapes import BatesGrainParams, StarGrainParams

MM = 1.0e-3


def _spin(lo, hi, default, decimals=2):
    box = QDoubleSpinBox()
    box.setRange(lo, hi)
    box.setDecimals(decimals)
    box.setValue(default)
    return box


class ParamPanel(QWidget):
    start_clicked = Signal()
    pause_clicked = Signal()
    reset_clicked = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        outer_layout = QVBoxLayout(self)

        grain_group = QGroupBox("Grain")
        grain_form = QFormLayout(grain_group)

        self.shape_combo = QComboBox()
        self.shape_combo.addItems(["bates", "star"])
        grain_form.addRow("Shape", self.shape_combo)

        self.outer_radius = _spin(1.0, 200.0, 30.0)
        self.length = _spin(1.0, 500.0, 100.0)
        grain_form.addRow("Outer radius (mm)", self.outer_radius)
        grain_form.addRow("Length (mm)", self.length)

        self.bates_stack = QWidget()
        bates_form = QFormLayout(self.bates_stack)
        self.core_radius = _spin(0.5, 190.0, 10.0)
        bates_form.addRow("Core radius (mm)", self.core_radius)

        self.star_stack = QWidget()
        star_form = QFormLayout(self.star_stack)
        self.inner_radius = _spin(0.5, 190.0, 8.0)
        self.point_depth = _spin(0.5, 190.0, 10.0)
        self.star_points = QSpinBox()
        self.star_points.setRange(3, 12)
        self.star_points.setValue(5)
        star_form.addRow("Inner (root) radius (mm)", self.inner_radius)
        star_form.addRow("Point depth (mm)", self.point_depth)
        star_form.addRow("Star points", self.star_points)

        self.shape_stack = QStackedWidget()
        self.shape_stack.addWidget(self.bates_stack)
        self.shape_stack.addWidget(self.star_stack)
        grain_form.addRow(self.shape_stack)
        self.shape_combo.currentIndexChanged.connect(self.shape_stack.setCurrentIndex)

        self.ignition_mode_combo = QComboBox()
        self.ignition_mode_combo.addItem("Partial Ignition", "partial")
        self.ignition_mode_combo.addItem("All Surfaces (Full Core)", "full_core")
        grain_form.addRow("Ignition mode", self.ignition_mode_combo)

        self.ignition_height_pct = _spin(0.0, 100.0, 0.0, decimals=1)
        grain_form.addRow("Ignition start height (%)", self.ignition_height_pct)

        # Height only means anything in partial (flame-spread) mode -- full
        # core ignition ignites every surface simultaneously at t=0.
        def _on_ignition_mode_changed(index):
            self.ignition_height_pct.setEnabled(self.ignition_mode_combo.itemData(index) == "partial")
        self.ignition_mode_combo.currentIndexChanged.connect(_on_ignition_mode_changed)

        outer_layout.addWidget(grain_group)

        nozzle_group = QGroupBox("Nozzle")
        nozzle_form = QFormLayout(nozzle_group)
        self.throat_area = _spin(1.0, 500.0, 30.0)
        self.expansion_ratio = _spin(1.5, 20.0, 6.0)
        nozzle_form.addRow("Throat area (mm^2)", self.throat_area)
        nozzle_form.addRow("Expansion ratio", self.expansion_ratio)
        outer_layout.addWidget(nozzle_group)

        sim_group = QGroupBox("Simulation")
        sim_form = QFormLayout(sim_group)
        self.resolution = QSpinBox()
        self.resolution.setRange(16, 200)
        self.resolution.setValue(100)
        self.dt_macro = _spin(0.001, 1.0, 0.05, decimals=3)
        self.max_time = _spin(0.1, 30.0, 5.0)
        sim_form.addRow("Grid resolution", self.resolution)
        sim_form.addRow("dt macro (s)", self.dt_macro)
        sim_form.addRow("Max time (s)", self.max_time)
        outer_layout.addWidget(sim_group)

        self.start_button = QPushButton("Start")
        self.pause_button = QPushButton("Pause")
        self.reset_button = QPushButton("Reset")
        outer_layout.addWidget(self.start_button)
        outer_layout.addWidget(self.pause_button)
        outer_layout.addWidget(self.reset_button)
        outer_layout.addStretch(1)

        self.start_button.clicked.connect(self.start_clicked)
        self.pause_button.clicked.connect(self.pause_clicked)
        self.reset_button.clicked.connect(self.reset_clicked)

    def get_config(self):
        shape = self.shape_combo.currentText()
        if shape == "bates":
            params = BatesGrainParams(
                outer_radius=self.outer_radius.value() * MM,
                core_radius=self.core_radius.value() * MM,
                length=self.length.value() * MM,
            )
        else:
            params = StarGrainParams(
                outer_radius=self.outer_radius.value() * MM,
                inner_radius=self.inner_radius.value() * MM,
                point_depth=self.point_depth.value() * MM,
                star_points=self.star_points.value(),
                length=self.length.value() * MM,
            )
        return {
            "shape": shape,
            "params": params,
            "ignition_mode": self.ignition_mode_combo.currentData(),
            "ignition_height_pct": self.ignition_height_pct.value(),
            "resolution": self.resolution.value(),
            "dt_macro": self.dt_macro.value(),
            "max_time": self.max_time.value(),
            "At": self.throat_area.value() * MM * MM,
            "epsilon": self.expansion_ratio.value(),
        }
