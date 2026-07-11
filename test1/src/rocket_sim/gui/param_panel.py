"""Left panel: chamber/grain/nozzle parameters and ignition-region selector.

All bore/OD inputs are DIAMETERS (mm), the convention every motor drawing
uses; get_config() halves them once at the GUI boundary -- the backend
dataclasses stay radius-based (plan Step 4).
"""

import math
import os

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGroupBox,
    QHBoxLayout, QLabel, QMessageBox, QPushButton, QSpinBox, QStackedWidget,
    QVBoxLayout, QWidget,
)

from rocket_sim import geometry
from rocket_sim.grain_shapes import (
    BatesGrainParams,
    CGrainParams,
    ConicalGrainParams,
    DGrainParams,
    DxfGrainParams,
    FinocylGrainParams,
    MoonGrainParams,
    RodTubeGrainParams,
    StarGrainParams,
    XCoreGrainParams,
    core_boundary_polylines,
    load_dxf_core_polygon,
    validate_bates_params,
    validate_cgrain_params,
    validate_conical_params,
    validate_dgrain_params,
    validate_dxf_params,
    validate_finocyl_params,
    validate_moon_params,
    validate_rodtube_params,
    validate_star_params,
    validate_xcore_params,
)
from rocket_sim.motor import GrainSpec, MotorConfig, NozzleSpec, RsimExtras
from rocket_sim.propellant import (
    BUILTIN_PROPELLANTS, DEFAULT_PROPELLANT_NAME, get_propellant)

# get_config() runs the matching validator after building the params
# dataclass; a ValueError becomes a warning dialog + aborted configure.
_GRAIN_VALIDATORS = {
    "bates": validate_bates_params,
    "star": validate_star_params,
    "finocyl": validate_finocyl_params,
    "moon": validate_moon_params,
    "xcore": validate_xcore_params,
    "cgrain": validate_cgrain_params,
    "dgrain": validate_dgrain_params,
    "rodtube": validate_rodtube_params,
    "dxf": validate_dxf_params,
    "conical": validate_conical_params,
}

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
    # Any edit to a config widget. The document controller listens to this to
    # track unsaved changes -- a concern separate from `_is_modified`, which
    # only asks whether the next Start must reconfigure the solver.
    config_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        # Groups are laid out in three side-by-side columns (assembled at
        # the end of __init__): one tall vertical stack overflowed a typical
        # fullscreen height, clipping the lower groups.
        outer_layout = QHBoxLayout(self)

        grain_group = QGroupBox("Grain")
        grain_form = QFormLayout(grain_group)

        self.shape_combo = QComboBox()
        self.shape_combo.addItems(
            ["bates", "star", "finocyl", "moon", "xcore",
             "cgrain", "dgrain", "rodtube", "conical", "dxf"])
        grain_form.addRow("Shape", self.shape_combo)

        self.outer_diameter = _spin(2.0, 400.0, 60.0)
        self.length = _spin(1.0, 500.0, 100.0)
        grain_form.addRow("Outer diameter (mm)", self.outer_diameter)
        grain_form.addRow("Length (mm)", self.length)

        self.bates_stack = QWidget()
        bates_form = QFormLayout(self.bates_stack)
        self.core_diameter = _spin(1.0, 380.0, 20.0)
        bates_form.addRow("Core diameter (mm)", self.core_diameter)

        self.star_stack = QWidget()
        star_form = QFormLayout(self.star_stack)
        self.star_core_diameter = _spin(1.0, 380.0, 16.0)
        self.star_point_diameter = _spin(1.0, 390.0, 36.0)
        self.star_points = QSpinBox()
        self.star_points.setRange(3, 12)
        self.star_points.setValue(5)
        self.star_fillet_radius = _spin(0.0, 50.0, 0.0)
        star_form.addRow("Core diameter (mm)", self.star_core_diameter)
        star_form.addRow("Star point diameter (mm)", self.star_point_diameter)
        star_form.addRow("Number of points", self.star_points)
        star_form.addRow("Fillet radius (mm)", self.star_fillet_radius)

        # openMotor-style parameter sets for the additional shapes (G1:
        # star-shaped-about-the-axis ports; C/D/rod-tube/conical need the
        # mask/ignition generalization and come later).
        self.finocyl_stack = QWidget()
        finocyl_form = QFormLayout(self.finocyl_stack)
        self.fin_core_diameter = _spin(1.0, 380.0, 20.0)
        self.fin_count = QSpinBox()
        self.fin_count.setRange(1, 16)
        self.fin_count.setValue(6)
        self.fin_width = _spin(0.5, 100.0, 4.0)
        self.fin_length = _spin(0.5, 190.0, 10.0)
        finocyl_form.addRow("Core diameter (mm)", self.fin_core_diameter)
        finocyl_form.addRow("Fin count", self.fin_count)
        finocyl_form.addRow("Fin width (mm)", self.fin_width)
        finocyl_form.addRow("Fin length (mm)", self.fin_length)

        self.moon_stack = QWidget()
        moon_form = QFormLayout(self.moon_stack)
        self.moon_core_diameter = _spin(1.0, 380.0, 20.0)
        self.moon_core_offset = _spin(0.0, 190.0, 4.0)
        moon_form.addRow("Core diameter (mm)", self.moon_core_diameter)
        moon_form.addRow("Core offset (mm)", self.moon_core_offset)

        self.xcore_stack = QWidget()
        xcore_form = QFormLayout(self.xcore_stack)
        self.xcore_slot_width = _spin(0.5, 100.0, 8.0)
        self.xcore_slot_length = _spin(1.0, 390.0, 40.0)
        xcore_form.addRow("Slot width (mm)", self.xcore_slot_width)
        xcore_form.addRow("Slot length (mm)", self.xcore_slot_length)

        # G2 mask-only shapes (port not star-shaped about the axis): built as
        # a direct 2D mask. Partial (flame-spread) ignition uses the exact
        # cross-section SDF as the core-wall distance (ignition._core_wall_
        # distance), so these support both ignition modes like any shape.
        self.cgrain_stack = QWidget()
        cgrain_form = QFormLayout(self.cgrain_stack)
        self.cgrain_slot_width = _spin(0.5, 100.0, 8.0)
        self.cgrain_slot_offset = _spin(-190.0, 190.0, 0.0)
        cgrain_form.addRow("Slot width (mm)", self.cgrain_slot_width)
        cgrain_form.addRow("Slot offset (mm)", self.cgrain_slot_offset)

        self.dgrain_stack = QWidget()
        dgrain_form = QFormLayout(self.dgrain_stack)
        self.dgrain_slot_offset = _spin(0.5, 190.0, 15.0)
        dgrain_form.addRow("Flat face offset (mm)", self.dgrain_slot_offset)

        self.rodtube_stack = QWidget()
        rodtube_form = QFormLayout(self.rodtube_stack)
        self.rod_diameter = _spin(1.0, 380.0, 16.0)
        self.tube_bore_diameter = _spin(2.0, 390.0, 32.0)
        rodtube_form.addRow("Rod diameter (mm)", self.rod_diameter)
        rodtube_form.addRow("Tube bore diameter (mm)", self.tube_bore_diameter)

        self.conical_stack = QWidget()
        conical_form = QFormLayout(self.conical_stack)
        self.conical_fwd_diameter = _spin(1.0, 380.0, 16.0)
        self.conical_aft_diameter = _spin(1.0, 380.0, 28.0)
        conical_form.addRow("Forward core diameter (mm)", self.conical_fwd_diameter)
        conical_form.addRow("Aft core diameter (mm)", self.conical_aft_diameter)

        # DXF core: the loaded polygon (meters, centered) is carved as the
        # port. Stored on the panel; None until a file loads.
        self._dxf_polygon = None
        self._dxf_path = None
        self.dxf_stack = QWidget()
        dxf_form = QFormLayout(self.dxf_stack)
        self.dxf_load_button = QPushButton("Load DXF core...")
        self.dxf_remove_button = QPushButton("Remove DXF")
        self.dxf_status = QLabel("No DXF loaded")
        self.dxf_status.setWordWrap(True)
        self.dxf_load_button.clicked.connect(self._load_dxf)
        self.dxf_remove_button.clicked.connect(self._remove_dxf)
        dxf_form.addRow(self.dxf_load_button)
        dxf_form.addRow(self.dxf_remove_button)
        dxf_form.addRow(self.dxf_status)
        self._update_dxf_status()

        self.shape_stack = QStackedWidget()
        self.shape_stack.addWidget(self.bates_stack)
        self.shape_stack.addWidget(self.star_stack)
        self.shape_stack.addWidget(self.finocyl_stack)
        self.shape_stack.addWidget(self.moon_stack)
        self.shape_stack.addWidget(self.xcore_stack)
        self.shape_stack.addWidget(self.cgrain_stack)
        self.shape_stack.addWidget(self.dgrain_stack)
        self.shape_stack.addWidget(self.rodtube_stack)
        self.shape_stack.addWidget(self.conical_stack)
        self.shape_stack.addWidget(self.dxf_stack)
        grain_form.addRow(self.shape_stack)
        self.shape_combo.currentIndexChanged.connect(self.shape_stack.setCurrentIndex)

        self.ignition_mode_combo = QComboBox()
        self.ignition_mode_combo.addItem("Partial Ignition", "partial")
        self.ignition_mode_combo.addItem("All Surfaces (Full Core)", "full_core")
        grain_form.addRow("Ignition mode", self.ignition_mode_combo)

        self.ignition_height_pct = _spin(0.0, 100.0, 0.0, decimals=1)
        grain_form.addRow("Ignition start height (%)", self.ignition_height_pct)

        # End-burning igniter model: constant mass release m_ig/t_ig while
        # t < t_ig, sustaining chamber pressure during flame spread (a
        # seed-pressure-only bootstrap blows down first -- the V-shaped
        # startup dip). 3 g / 0.3 s is a typical BP igniter for this motor
        # class; set mass to 0 to disable (pre-igniter behavior exactly).
        self.igniter_mass = _spin(0.0, 100.0, 3.0, decimals=1)
        self.igniter_burn_time = _spin(0.01, 5.0, 0.3)
        grain_form.addRow("Igniter mass (g)", self.igniter_mass)
        grain_form.addRow("Igniter burn time (s)", self.igniter_burn_time)

        # Height only means anything in partial (flame-spread) mode -- full
        # core ignition ignites every surface simultaneously at t=0.
        def _on_ignition_mode_changed(index):
            self.ignition_height_pct.setEnabled(self.ignition_mode_combo.itemData(index) == "partial")
        self.ignition_mode_combo.currentIndexChanged.connect(_on_ignition_mode_changed)

        # Export the actual initial core outline (any shape) to CSV.
        self.export_core_button = QPushButton("Export core outline (CSV)...")
        self.export_core_button.clicked.connect(self._export_core)
        grain_form.addRow(self.export_core_button)

        # Propellant: a tabbed (pressure-ranged) Saint-Robert model. The
        # built-ins carry openMotor's data verbatim; "KNSB (legacy)" is this
        # project's original single-coefficient constants, kept so pre-refactor
        # results stay reproducible.
        propellant_group = QGroupBox("Propellant")
        propellant_form = QFormLayout(propellant_group)
        self.propellant_combo = QComboBox()
        self.propellant_combo.addItems(sorted(BUILTIN_PROPELLANTS))
        self.propellant_combo.setCurrentText(DEFAULT_PROPELLANT_NAME)
        self.propellant_summary = QLabel("-")
        self.propellant_summary.setWordWrap(True)
        propellant_form.addRow("Propellant", self.propellant_combo)
        propellant_form.addRow(self.propellant_summary)
        self.propellant_combo.currentTextChanged.connect(self._update_propellant_summary)
        self._update_propellant_summary()

        # Chamber envelope (Step 4): free volume beyond the grain envelope
        # slows pressurization/blowdown; must at least enclose the grain.
        chamber_group = QGroupBox("Chamber")
        chamber_form = QFormLayout(chamber_group)
        self.chamber_inner_diameter = _spin(2.0, 500.0, 60.0)
        self.chamber_length = _spin(1.0, 1000.0, 100.0)
        chamber_form.addRow("Inner diameter (mm)", self.chamber_inner_diameter)
        chamber_form.addRow("Length (mm)", self.chamber_length)

        # Nozzle geometry + efficiency knobs (Step 6). Defaults are chosen to
        # be equivalent to the old At = 30 mm^2 / epsilon = 6 inputs:
        # Dt = sqrt(4*30/pi) = 6.18 mm, De = Dt*sqrt(6) = 15.14 mm.
        nozzle_group = QGroupBox("Nozzle")
        nozzle_form = QFormLayout(nozzle_group)
        self.throat_diameter = _spin(1.0, 100.0, 6.18)
        self.exit_diameter = _spin(1.0, 300.0, 15.14)
        self.throat_length = _spin(0.0, 100.0, 0.0)
        self.conv_half_angle = _spin(10.0, 80.0, 45.0, decimals=1)
        self.div_half_angle = _spin(1.0, 45.0, 12.0, decimals=1)
        self.nozzle_efficiency = _spin(0.50, 1.00, 1.00)
        self.discharge_coeff = _spin(0.50, 1.20, 1.00)
        self.cstar_eff = _spin(0.50, 1.00, 0.976, decimals=3)
        nozzle_form.addRow("Throat diameter (mm)", self.throat_diameter)
        nozzle_form.addRow("Exit diameter (mm)", self.exit_diameter)
        nozzle_form.addRow("Throat length (mm)", self.throat_length)
        nozzle_form.addRow("Convergence half angle (deg)", self.conv_half_angle)
        nozzle_form.addRow("Divergence half angle (deg)", self.div_half_angle)
        nozzle_form.addRow("Nozzle efficiency", self.nozzle_efficiency)
        nozzle_form.addRow("Discharge coeff C_d", self.discharge_coeff)
        nozzle_form.addRow("c* efficiency", self.cstar_eff)

        # Live 2D meridional nozzle profile: convergent cone from the chamber
        # wall to the throat, throat cylinder, divergent cone to the exit.
        self._nozzle_fig = Figure(figsize=(3.0, 1.6))
        self.nozzle_canvas = FigureCanvasQTAgg(self._nozzle_fig)
        self.nozzle_canvas.setFixedHeight(160)
        self._nozzle_ax = self._nozzle_fig.add_subplot(111)
        self._nozzle_ax.set_aspect("equal")
        self._nozzle_ax.set_axis_off()
        nozzle_form.addRow(self.nozzle_canvas)

        sim_group = QGroupBox("Simulation")
        sim_form = QFormLayout(sim_group)
        # Target *voxel edge length* (mm), not a total grid count: the grid is
        # sized to keep dx == dy == dz cubic regardless of the motor's L/D
        # (see geometry.make_grid_isotropic). A single grid count applied to
        # all three axes produced elongated, anisotropic voxels on high-L/D
        # motors, biasing the level-set gradient.
        self.voxel_size = _spin(0.2, 10.0, 1.0, decimals=2)
        self.voxel_size.setSuffix(" mm")
        self.grid_dims_label = QLabel("-")
        self.dt_macro = _spin(0.001, 1.0, 0.05, decimals=3)
        self.max_time = _spin(0.1, 30.0, 5.0)
        # Lenoir-Robillard erosive burning. Off by default: its alpha/beta are
        # uncalibrated placeholders (no published KNSB fit), and turning it on
        # raises peak Pc ~7% and shortens the burn ~13%.
        self.erosive_check = QCheckBox("Erosive burning (uncalibrated)")
        self.erosive_check.setChecked(False)
        self.erosive_check.setToolTip(
            "Adds the quasi-1D Lenoir-Robillard erosive term. Its coefficients "
            "are placeholders, not a KNSB calibration; openMotor models no "
            "erosive burning. Reference BATES: peak Pc +7.1%, burn time -13.4%.")
        sim_form.addRow("Target voxel size", self.voxel_size)
        sim_form.addRow("Resulting grid", self.grid_dims_label)
        sim_form.addRow("dt macro (s)", self.dt_macro)
        sim_form.addRow("Max time (s)", self.max_time)
        sim_form.addRow(self.erosive_check)

        # Live "resulting grid" read-out so the user can see the Nx*Ny*Nz the
        # chosen voxel size implies, and its memory cost, before committing to
        # a run. dt_macro/max_time enter through the playback frame cache.
        for widget in (self.outer_diameter, self.length, self.voxel_size,
                       self.dt_macro, self.max_time):
            widget.valueChanged.connect(self._update_grid_readout)
        self._update_grid_readout()

        # Nozzle/chamber dimensions drive the live meridional profile sketch.
        for widget in (self.throat_diameter, self.exit_diameter, self.throat_length,
                       self.conv_half_angle, self.div_half_angle,
                       self.chamber_inner_diameter):
            widget.valueChanged.connect(self._redraw_nozzle_profile)
        self._redraw_nozzle_profile()

        self.start_button = QPushButton("Start")
        self.pause_button = QPushButton("Pause")
        self.reset_button = QPushButton("Reset")

        # Column assembly: heights balanced so no column exceeds a normal
        # display -- Grain | Chamber+Simulation+run buttons | Nozzle+sketch.
        col_grain = QVBoxLayout()
        col_grain.addWidget(grain_group)
        col_grain.addStretch(1)
        col_run = QVBoxLayout()
        col_run.addWidget(propellant_group)
        col_run.addWidget(chamber_group)
        col_run.addWidget(sim_group)
        col_run.addWidget(self.start_button)
        col_run.addWidget(self.pause_button)
        col_run.addWidget(self.reset_button)
        col_run.addStretch(1)
        col_nozzle = QVBoxLayout()
        col_nozzle.addWidget(nozzle_group)
        col_nozzle.addStretch(1)
        outer_layout.addLayout(col_grain)
        outer_layout.addLayout(col_run)
        outer_layout.addLayout(col_nozzle)

        self.start_button.clicked.connect(self.start_clicked)
        self.pause_button.clicked.connect(self.pause_clicked)
        self.reset_button.clicked.connect(self.reset_clicked)

        # Dirty-flag: any change to a config input marks the panel modified so
        # the next Start knows to reset + reconfigure the sim from scratch.
        self._is_modified = False
        self._config_widgets = []
        self._watch(
            self.shape_combo, self.ignition_mode_combo, self.star_points,
            self.outer_diameter, self.length, self.core_diameter,
            self.star_core_diameter, self.star_point_diameter,
            self.star_fillet_radius, self.ignition_height_pct,
            self.fin_core_diameter, self.fin_count, self.fin_width, self.fin_length,
            self.moon_core_diameter, self.moon_core_offset,
            self.xcore_slot_width, self.xcore_slot_length,
            self.cgrain_slot_width, self.cgrain_slot_offset,
            self.dgrain_slot_offset, self.rod_diameter, self.tube_bore_diameter,
            self.conical_fwd_diameter, self.conical_aft_diameter,
            self.igniter_mass, self.igniter_burn_time,
            self.throat_diameter, self.exit_diameter, self.throat_length,
            self.conv_half_angle, self.div_half_angle, self.nozzle_efficiency,
            self.discharge_coeff, self.cstar_eff,
            self.voxel_size, self.dt_macro, self.max_time,
            self.chamber_inner_diameter, self.chamber_length,
            self.propellant_combo, self.erosive_check,
        )

    def _update_propellant_summary(self):
        """Density, tab count and the pressure band the tabs actually cover --
        outside it the burn rate is an extrapolation of the nearest fit."""
        prop = get_propellant(self.propellant_combo.currentText())
        lo = min(t.min_pressure for t in prop.tabs) / 1e6
        hi = max(t.max_pressure for t in prop.tabs) / 1e6
        tabs = "1 tab" if len(prop.tabs) == 1 else f"{len(prop.tabs)} tabs"
        self.propellant_summary.setText(
            f"ρ = {prop.density:.0f} kg/m³ · {tabs} · valid {lo:.2f}–{hi:.2f} MPa\n"
            f"c*_ideal = {prop.tabs[0].c_star_ideal:.1f} m/s "
            f"(γ = {prop.tabs[0].k}, T₀ = {prop.tabs[0].t:.0f} K)")

    def _update_dxf_status(self):
        """Reflect the current DXF state (name + size, or a clear message)
        and enable Remove only when something is loaded."""
        loaded = self._dxf_polygon is not None
        self.dxf_remove_button.setEnabled(loaded)
        if not loaded:
            self.dxf_status.setText("No DXF loaded")
            return
        r_max = float(np.hypot(self._dxf_polygon[:, 0],
                               self._dxf_polygon[:, 1]).max()) * 1e3
        name = os.path.basename(self._dxf_path) if self._dxf_path else "(polygon)"
        self.dxf_status.setText(
            f"Loaded: {name}\n{len(self._dxf_polygon)} pts, "
            f"max radius {r_max:.1f} mm (set outer diameter > {2 * r_max:.0f} mm)")

    def _load_dxf(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load DXF core outline", "", "DXF files (*.dxf)")
        if not path:
            return
        try:
            poly = load_dxf_core_polygon(path)
        except Exception as exc:  # noqa: BLE001 -- ezdxf raises many parse errors
            QMessageBox.warning(self, "DXF load failed", str(exc))
            return
        self._dxf_polygon = poly
        self._dxf_path = path
        self._update_dxf_status()
        self._mark_modified()

    def _remove_dxf(self):
        self._dxf_polygon = None
        self._dxf_path = None
        self._update_dxf_status()
        self._mark_modified()

    def _export_core(self):
        cfg = self.get_config()   # validates; shows its own dialog on error
        if cfg is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export core outline", "core_outline.csv", "CSV files (*.csv)")
        if not path:
            return
        try:
            polylines = core_boundary_polylines(
                cfg["shape"], cfg["params"], cfg["voxel_size"])
            rows = []
            for i, pl in enumerate(polylines):
                for x, y in pl:
                    rows.append((i, x, y))
            np.savetxt(path, np.array(rows), delimiter=",",
                       header="loop_index,x_m,y_m", comments="",
                       fmt=["%d", "%.9e", "%.9e"])
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "Export failed", str(exc))
            return
        QMessageBox.information(
            self, "Core exported",
            f"Wrote {len(polylines)} boundary loop(s) to\n{path}")

    def _watch(self, *widgets):
        for w in widgets:
            self._config_widgets.append(w)
            if isinstance(w, QComboBox):
                w.currentIndexChanged.connect(self._mark_modified)
            elif isinstance(w, QCheckBox):
                w.toggled.connect(self._mark_modified)
            else:
                w.valueChanged.connect(self._mark_modified)

    def _mark_modified(self, *args):
        self._is_modified = True
        self.config_changed.emit()

    def is_modified(self):
        return self._is_modified

    def clear_modified(self):
        self._is_modified = False

    def grid_cost(self):
        """Cell count + peak-memory estimate for the current inputs, including
        the 3D playback frame cache (bounded by max_time/dt_macro steps)."""
        return geometry.estimate_grid_cost(
            self.outer_diameter.value() * MM / 2.0, self.length.value() * MM,
            self.voxel_size.value() * MM,
            frame_count=int(self.max_time.value() / self.dt_macro.value()) + 1,
        )

    def _update_grid_readout(self):
        cost = self.grid_cost()
        nx, ny, nz = cost.dims
        text = f"{nx} x {ny} x {nz}  ({cost.cells:,} cells)"
        if cost.over_soft_limit:
            # Not an error anymore -- large grids are allowed on a machine
            # with the RAM, and Start asks for confirmation before running one.
            text += f"  -- large, up to ~{cost.total_gb:.1f} GB"
        self.grid_dims_label.setText(text)

    def _redraw_nozzle_profile(self):
        """SCHEMATIC meridional nozzle sketch -- deliberately not to scale.

        Purpose (user request): a qualitative shape check, not a dimensioned
        drawing. So: the throat is pinned at the horizontal center with a
        fixed drawn half-gap of 1 unit (about two text lines on the 160 px
        canvas), chamber/exit radii are compressed into a clamped 1.2-2.8x
        band so extreme ratios can never shrink the throat out of view, and
        only the convergence/divergence half angles are drawn true -- cone
        lengths follow from the drawn radii and the true angles."""
        r_t = self.throat_diameter.value() / 2.0
        r_e = self.exit_diameter.value() / 2.0
        r_ch = self.chamber_inner_diameter.value() / 2.0
        ax = self._nozzle_ax
        ax.clear()
        ax.set_axis_off()
        if r_t < r_ch and r_t < r_e:  # geometrically drawable
            rd_ch = min(max(r_ch / r_t, 1.3), 2.8)
            rd_e = min(max(r_e / r_t, 1.2), 2.8)
            # drawn throat cylinder: proportional but bounded, 0 stays 0
            ld_t = min(self.throat_length.value() / r_t, 2.0)
            l_conv = (rd_ch - 1.0) / math.tan(math.radians(self.conv_half_angle.value()))
            l_div = (rd_e - 1.0) / math.tan(math.radians(self.div_half_angle.value()))
            x = [-ld_t / 2.0 - l_conv, -ld_t / 2.0, ld_t / 2.0, ld_t / 2.0 + l_div]
            r = [rd_ch, 1.0, 1.0, rd_e]
            ax.plot(x, r, color="tab:blue")
            ax.plot(x, [-v for v in r], color="tab:blue")
            ax.axhline(0.0, color="gray", linewidth=0.6, linestyle="--")
            # symmetric x-limits keep the throat visually centered no matter
            # how asymmetric the cone lengths are
            half = max(l_conv, l_div) + ld_t / 2.0
            ax.set_xlim(-1.05 * half, 1.05 * half)
            ax.set_ylim(-3.0, 3.0)
            ax.set_aspect("equal")
        else:
            ax.text(0.5, 0.5, "invalid nozzle", ha="center", va="center",
                    transform=ax.transAxes)
        self.nozzle_canvas.draw_idle()

    def get_config(self):
        """Returns the worker config dict, or None (after a warning dialog)
        if the chamber does not enclose the grain or the nozzle geometry is
        inconsistent. Diameter widgets are halved HERE, once -- the backend
        dataclasses stay radius-based."""
        outer_radius = self.outer_diameter.value() * MM / 2.0
        grain_length = self.length.value() * MM
        chamber_d = self.chamber_inner_diameter.value() * MM
        chamber_l = self.chamber_length.value() * MM
        if chamber_d < 2.0 * outer_radius or chamber_l < grain_length:
            QMessageBox.warning(
                self, "Invalid chamber",
                "Chamber must enclose the grain:\n"
                "inner diameter >= grain outer diameter, length >= grain length.")
            return None
        d_throat = self.throat_diameter.value()
        d_exit = self.exit_diameter.value()
        if d_exit <= d_throat:
            QMessageBox.warning(
                self, "Invalid nozzle",
                "Exit diameter must be larger than throat diameter.")
            return None
        if self.igniter_mass.value() == 0.0:
            # Non-blocking by design: ignition itself comes from the seed-
            # pressure initial condition, so 0 g is the idealized impulse-
            # igniter limit -- and the documented switch for regression
            # comparisons against the pre-igniter baseline CSV.
            QMessageBox.warning(
                self, "No igniter charge",
                "Igniter mass is 0: the run starts from an idealized seed-"
                "pressure impulse with no sustained igniter flow.\n"
                "Expect a deep startup pressure dip while the flame spreads.\n"
                "(This setting is kept for regression comparisons.)")
        # Chamber free volume beyond the grain envelope, m^3 (0 when the
        # chamber exactly hugs the grain -- preserves pre-Step-4 behavior).
        vc_extra = (math.pi / 4.0 * chamber_d**2 * chamber_l
                    - math.pi * outer_radius**2 * grain_length)

        shape = self.shape_combo.currentText()
        if shape == "bates":
            params = BatesGrainParams(
                outer_radius=outer_radius,
                core_radius=self.core_diameter.value() * MM / 2.0,
                length=grain_length,
            )
        elif shape == "star":
            params = StarGrainParams(
                outer_radius=outer_radius,
                core_radius=self.star_core_diameter.value() * MM / 2.0,
                point_radius=self.star_point_diameter.value() * MM / 2.0,
                star_points=self.star_points.value(),
                fillet_radius=self.star_fillet_radius.value() * MM,
                length=grain_length,
            )
        elif shape == "finocyl":
            params = FinocylGrainParams(
                outer_radius=outer_radius,
                core_radius=self.fin_core_diameter.value() * MM / 2.0,
                fin_count=self.fin_count.value(),
                fin_width=self.fin_width.value() * MM,
                fin_length=self.fin_length.value() * MM,
                length=grain_length,
            )
        elif shape == "moon":
            params = MoonGrainParams(
                outer_radius=outer_radius,
                core_radius=self.moon_core_diameter.value() * MM / 2.0,
                core_offset=self.moon_core_offset.value() * MM,
                length=grain_length,
            )
        elif shape == "xcore":
            params = XCoreGrainParams(
                outer_radius=outer_radius,
                slot_width=self.xcore_slot_width.value() * MM,
                slot_length=self.xcore_slot_length.value() * MM,
                length=grain_length,
            )
        elif shape == "cgrain":
            params = CGrainParams(
                outer_radius=outer_radius,
                slot_width=self.cgrain_slot_width.value() * MM,
                slot_offset=self.cgrain_slot_offset.value() * MM,
                length=grain_length,
            )
        elif shape == "dgrain":
            params = DGrainParams(
                outer_radius=outer_radius,
                slot_offset=self.dgrain_slot_offset.value() * MM,
                length=grain_length,
            )
        elif shape == "rodtube":
            params = RodTubeGrainParams(
                outer_radius=outer_radius,
                rod_radius=self.rod_diameter.value() * MM / 2.0,
                core_radius=self.tube_bore_diameter.value() * MM / 2.0,
                length=grain_length,
            )
        elif shape == "conical":
            params = ConicalGrainParams(
                outer_radius=outer_radius,
                forward_core_radius=self.conical_fwd_diameter.value() * MM / 2.0,
                aft_core_radius=self.conical_aft_diameter.value() * MM / 2.0,
                length=grain_length,
            )
        else:  # dxf
            if self._dxf_polygon is None:
                QMessageBox.warning(self, "No DXF loaded",
                                    "Load a DXF core outline first.")
                return None
            params = DxfGrainParams(
                outer_radius=outer_radius,
                length=grain_length,
                polygon=self._dxf_polygon,
            )
        validator = _GRAIN_VALIDATORS.get(shape)
        if validator is not None:
            try:
                validator(params)
            except ValueError as exc:
                QMessageBox.warning(self, f"Invalid {shape} grain", str(exc))
                return None
        return {
            "shape": shape,
            "params": params,
            "propellant": get_propellant(self.propellant_combo.currentText()),
            "erosive_enabled": self.erosive_check.isChecked(),
            "ignition_mode": self.ignition_mode_combo.currentData(),
            "ignition_height_pct": self.ignition_height_pct.value(),
            "voxel_size": self.voxel_size.value() * MM,
            "dt_macro": self.dt_macro.value(),
            "max_time": self.max_time.value(),
            # Same backend keys as the old At/expansion-ratio inputs -- the
            # ballistics/nozzle contract is unchanged, only the GUI now
            # derives them from diameters.
            "At": math.pi / 4.0 * (d_throat * MM) ** 2,
            "epsilon": (d_exit / d_throat) ** 2,
            "vc_extra": vc_extra,
            "igniter_mass": self.igniter_mass.value() * 1e-3,   # g -> kg
            "igniter_burn_time": self.igniter_burn_time.value(),
            "cd": self.discharge_coeff.value(),
            "cstar_eff": self.cstar_eff.value(),
            "nozzle_eff": self.nozzle_efficiency.value(),
            "div_angle_deg": self.div_half_angle.value(),
            "throat_length": self.throat_length.value() * MM,
        }

    # -- Motor document adapters (Step 5.1) ------------------------------------
    #
    # `get_config()` produces the WORKER dict (params + At/epsilon + run knobs).
    # A MotorConfig is the serializable DOCUMENT. to_motor_config builds one by
    # reusing get_config -- so a save runs exactly the validation a run does,
    # and there is a single source for the shape -> params construction -- then
    # adds the fields the worker dict derives away (the throat/exit diameters
    # behind At/epsilon, and the chamber bore behind vc_extra).

    def to_motor_config(self):
        """The current panel state as a MotorConfig, or None if it failed
        validation (get_config already showed the dialog). engine is always
        "3d": this panel drives the 3D solver."""
        cfg = self.get_config()
        if cfg is None:
            return None
        grain = GrainSpec.from_params(cfg["shape"], cfg["params"])
        nozzle = NozzleSpec(
            throat_diameter=self.throat_diameter.value() * MM,
            exit_diameter=self.exit_diameter.value() * MM,
            throat_length=cfg["throat_length"],
            div_angle_deg=cfg["div_angle_deg"],
            conv_angle_deg=self.conv_half_angle.value(),
            efficiency=cfg["nozzle_eff"],
        )
        rsim = RsimExtras(
            engine="3d",
            cd=cfg["cd"], cstar_eff=cfg["cstar_eff"],
            igniter_mass=cfg["igniter_mass"],
            igniter_burn_time=cfg["igniter_burn_time"],
            erosive_enabled=cfg["erosive_enabled"],
            vc_extra=cfg["vc_extra"],
            voxel_size=cfg["voxel_size"],
            dt_macro=cfg["dt_macro"], max_time=cfg["max_time"],
            ignition_mode=cfg["ignition_mode"],
            ignition_height_pct=cfg["ignition_height_pct"],
            chamber_diameter=self.chamber_inner_diameter.value() * MM,
            chamber_length=self.chamber_length.value() * MM,
        )
        return MotorConfig(grains=[grain], nozzle=nozzle, rsim=rsim,
                           propellant=cfg["propellant"])

    def apply_motor_config(self, config):
        """Set every widget from `config`. Returns a list of human-readable
        warnings for what could not be shown exactly (extra grains, a non
        built-in propellant); raises ValueError only when the grain itself
        cannot be displayed (an end burner has no tab here). Setting the widgets
        fires config_changed, so the caller resets its own dirty state after."""
        warnings = []
        if not config.grains:
            raise ValueError("the document has no grains")
        if len(config.grains) > 1:
            warnings.append(
                f"the document has {len(config.grains)} grains; the 3D view "
                "shows only the first (multi-grain 3D is Phase 7)")
        grain = config.grains[0]
        index = self.shape_combo.findText(grain.type)
        if index < 0:
            raise ValueError(
                f"the 3D GUI cannot display a {grain.type!r} grain")
        self.shape_combo.setCurrentIndex(index)   # also switches shape_stack
        params = grain.to_params()
        self.outer_diameter.setValue(params.outer_radius * 2.0 / MM)
        self.length.setValue(params.length / MM)
        self._apply_grain_params(grain.type, params)

        nozzle = config.nozzle
        self.throat_diameter.setValue(nozzle.throat_diameter / MM)
        self.exit_diameter.setValue(nozzle.exit_diameter / MM)
        self.throat_length.setValue(nozzle.throat_length / MM)
        self.div_half_angle.setValue(nozzle.div_angle_deg)
        self.conv_half_angle.setValue(nozzle.conv_angle_deg)
        self.nozzle_efficiency.setValue(nozzle.efficiency)

        rsim = config.rsim
        self.discharge_coeff.setValue(rsim.cd)
        self.cstar_eff.setValue(rsim.cstar_eff)
        self.igniter_mass.setValue(rsim.igniter_mass / 1.0e-3)   # kg -> g
        self.igniter_burn_time.setValue(rsim.igniter_burn_time)
        self.erosive_check.setChecked(rsim.erosive_enabled)
        self.voxel_size.setValue(rsim.voxel_size / MM)
        self.dt_macro.setValue(rsim.dt_macro)
        self.max_time.setValue(rsim.max_time)
        mode_index = self.ignition_mode_combo.findData(rsim.ignition_mode)
        if mode_index >= 0:
            self.ignition_mode_combo.setCurrentIndex(mode_index)
        self.ignition_height_pct.setValue(rsim.ignition_height_pct)

        if config.propellant.name in BUILTIN_PROPELLANTS:
            self.propellant_combo.setCurrentText(config.propellant.name)
        else:
            warnings.append(
                f"propellant {config.propellant.name!r} is not built in; the "
                f"combo still shows {self.propellant_combo.currentText()!r} "
                "(user propellants arrive in Phase 5.4)")

        self._apply_chamber(config, params)
        return warnings

    def _apply_grain_params(self, shape, params):
        """Set the per-shape widgets. Inverse of the if/elif in get_config;
        every diameter widget is the matching radius doubled."""
        if shape == "bates":
            self.core_diameter.setValue(params.core_radius * 2.0 / MM)
        elif shape == "star":
            self.star_core_diameter.setValue(params.core_radius * 2.0 / MM)
            self.star_point_diameter.setValue(params.point_radius * 2.0 / MM)
            self.star_points.setValue(params.star_points)
            self.star_fillet_radius.setValue(params.fillet_radius / MM)
        elif shape == "finocyl":
            self.fin_core_diameter.setValue(params.core_radius * 2.0 / MM)
            self.fin_count.setValue(params.fin_count)
            self.fin_width.setValue(params.fin_width / MM)
            self.fin_length.setValue(params.fin_length / MM)
        elif shape == "moon":
            self.moon_core_diameter.setValue(params.core_radius * 2.0 / MM)
            self.moon_core_offset.setValue(params.core_offset / MM)
        elif shape == "xcore":
            self.xcore_slot_width.setValue(params.slot_width / MM)
            self.xcore_slot_length.setValue(params.slot_length / MM)
        elif shape == "cgrain":
            self.cgrain_slot_width.setValue(params.slot_width / MM)
            self.cgrain_slot_offset.setValue(params.slot_offset / MM)
        elif shape == "dgrain":
            self.dgrain_slot_offset.setValue(params.slot_offset / MM)
        elif shape == "rodtube":
            self.rod_diameter.setValue(params.rod_radius * 2.0 / MM)
            self.tube_bore_diameter.setValue(params.core_radius * 2.0 / MM)
        elif shape == "conical":
            self.conical_fwd_diameter.setValue(params.forward_core_radius * 2.0 / MM)
            self.conical_aft_diameter.setValue(params.aft_core_radius * 2.0 / MM)
        elif shape == "dxf":
            self._dxf_polygon = params.polygon
            self._dxf_path = None
            self._update_dxf_status()

    def _apply_chamber(self, config, params):
        """Restore the chamber bore. A GUI-written document carries it directly;
        a foreign .ric (chamber unset) hugs the grain, and any vc_extra it did
        carry is absorbed as added length at the grain OD so vc_extra survives
        the round trip."""
        rsim = config.rsim
        if rsim.chamber_diameter > 0.0 and rsim.chamber_length > 0.0:
            self.chamber_inner_diameter.setValue(rsim.chamber_diameter / MM)
            self.chamber_length.setValue(rsim.chamber_length / MM)
            return
        self.chamber_inner_diameter.setValue(params.outer_radius * 2.0 / MM)
        extra_length = rsim.vc_extra / (math.pi * params.outer_radius**2)
        self.chamber_length.setValue((params.length + extra_length) / MM)
