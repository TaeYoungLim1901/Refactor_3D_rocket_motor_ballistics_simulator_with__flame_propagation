"""Left-side motor editor of the single-window GUI (Step 5.2).

One NARROW column, no horizontal scrolling (user gate feedback on the first
5.2 layout: three side-by-side columns under a splitter buried the inputs).
Everything is edited through the same list-and-dialog pattern:

  * the GRAIN list -- Add/Edit open a GrainDialog (by value, Cancel reverts),
    with a live cross-section preview of the selected grain under the list;
  * the COMPONENT list -- Nozzle / Propellant / Chamber / Ignition /
    Simulation, one summary row each, double-click (or Edit) opens a
    persistent ComponentDialog whose widgets ARE the panel's state, so edits
    apply live and the 5.1 adapter/dirty contracts hold unchanged.

The engine choice (3d / 0d_qs / 0d_ode) stays on the panel face: it gates
which component fields mean anything, and it is the one thing a user flips
between runs.

All bore/OD widgets are diameters (mm), halved once at the config boundary.
"""

import math

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QFileDialog, QFormLayout, QGroupBox, QHBoxLayout,
    QLabel, QListWidget, QMessageBox, QPushButton, QVBoxLayout, QWidget,
)

from rocket_sim import geometry
from rocket_sim.alerts import AlertLevel
from rocket_sim.ext.hardware import MATERIALS, max_grain_od
from rocket_sim.grain_shapes import core_boundary_polylines
from rocket_sim.fileio.propellants import load_user_propellants
from rocket_sim.gui import units
from rocket_sim.gui.editor_dialogs import ComponentDialog, edit_grain
from rocket_sim.gui.grain_forms import (
    MM, draw_grain_cross_section, grain_summary, spin)
from rocket_sim.gui.units import LengthSpin
from rocket_sim.motor import (
    GrainSpec, MotorConfig, NozzleSpec, RsimExtras, SimSettings, default_motor)
from rocket_sim.gui.propellant_editor import PropellantEditor
from rocket_sim.propellant import BUILTIN_PROPELLANTS, DEFAULT_PROPELLANT_NAME

ENGINE_CHOICES = (
    ("3D level set", "3d"),
    ("0D quasi-steady (openMotor)", "0d_qs"),
    ("0D transient ODE", "0d_ode"),
)

_COMPONENTS = ("Nozzle", "Propellant", "Chamber", "Ignition", "Simulation",
               "Hardware")


class MotorPanel(QWidget):
    start_clicked = Signal()
    pause_clicked = Signal()
    reset_clicked = Signal()
    # Any edit to the motor: widget or grain-list mutation. Feeds the document
    # controller's dirty flag and this panel's own must-reconfigure flag.
    config_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        outer_layout = QVBoxLayout(self)

        # -- grain list + preview ----------------------------------------------
        grain_group = QGroupBox("Grains (forward to aft)")
        grain_layout = QVBoxLayout(grain_group)
        self.grain_list = QListWidget()
        self.grain_list.itemDoubleClicked.connect(lambda item: self._edit_grain())
        self.grain_list.currentRowChanged.connect(self._redraw_grain_preview)
        grain_layout.addWidget(self.grain_list)

        buttons = QHBoxLayout()
        self.add_grain_button = QPushButton("Add...")
        self.edit_grain_button = QPushButton("Edit...")
        self.remove_grain_button = QPushButton("Remove")
        self.up_button = QPushButton("Up")
        self.down_button = QPushButton("Down")
        self.add_grain_button.clicked.connect(self._add_grain)
        self.edit_grain_button.clicked.connect(self._edit_grain)
        self.remove_grain_button.clicked.connect(self._remove_grain)
        self.up_button.clicked.connect(lambda: self._move_grain(-1))
        self.down_button.clicked.connect(lambda: self._move_grain(+1))
        for b in (self.add_grain_button, self.edit_grain_button,
                  self.remove_grain_button, self.up_button, self.down_button):
            buttons.addWidget(b)
        grain_layout.addLayout(buttons)
        self.export_core_button = QPushButton("Export core outline (CSV)...")
        self.export_core_button.clicked.connect(self._export_core)
        grain_layout.addWidget(self.export_core_button)

        # Cross-section of the SELECTED grain: shape and DXF sanity at a
        # glance, before any simulation is run (user request). Minimum height,
        # not fixed: this canvas absorbs whatever vertical room the window has
        # to spare, so the column reads full rather than leaving a dead gap
        # under the Run box (user gate feedback).
        self._grain_preview_fig = Figure(figsize=(2.6, 2.6))
        self.grain_preview_canvas = FigureCanvasQTAgg(self._grain_preview_fig)
        self.grain_preview_canvas.setMinimumHeight(220)
        self._grain_preview_ax = self._grain_preview_fig.add_subplot(111)
        grain_layout.addWidget(self.grain_preview_canvas, stretch=1)

        # -- component forms (live in dialogs, not on the panel face) -----------
        self._build_component_forms()

        motor_group = QGroupBox("Motor")
        motor_layout = QVBoxLayout(motor_group)
        self.component_list = QListWidget()
        self.component_list.addItems(_COMPONENTS)
        self.component_list.itemDoubleClicked.connect(
            lambda item: self._edit_component())
        motor_layout.addWidget(self.component_list)
        self.edit_component_button = QPushButton("Edit...")
        self.edit_component_button.clicked.connect(self._edit_component)
        motor_layout.addWidget(self.edit_component_button)

        # -- run ------------------------------------------------------------------
        run_group = QGroupBox("Run")
        run_form = QFormLayout(run_group)
        self.engine_combo = QComboBox()
        for label, key in ENGINE_CHOICES:
            self.engine_combo.addItem(label, key)
        self.engine_combo.setToolTip(
            "3D level set: full burnback geometry, one grain.\n"
            "0D quasi-steady: openMotor's closure, reproduced to round-off.\n"
            "0D transient ODE: conserves chamber gas mass; sits 1.6-2.7% below "
            "the quasi-steady plateau by design (docs/parity_report.md #5).")
        run_form.addRow("Engine", self.engine_combo)
        self.start_button = QPushButton("Start")
        self.pause_button = QPushButton("Pause")
        self.reset_button = QPushButton("Reset")
        self.start_button.clicked.connect(self.start_clicked)
        self.pause_button.clicked.connect(self.pause_clicked)
        self.reset_button.clicked.connect(self.reset_clicked)
        run_buttons = QHBoxLayout()
        for b in (self.start_button, self.pause_button, self.reset_button):
            run_buttons.addWidget(b)
        run_form.addRow(run_buttons)
        self.engine_combo.currentIndexChanged.connect(self._on_engine_changed)

        # The two lists get exact-content heights FROM THE FONT (a hardcoded
        # pixel count clipped the fifth component row on scaled displays), and
        # the grain group -- whose preview expands -- soaks up the rest. No
        # trailing stretch: empty space goes into the preview, not a gap.
        row = self.component_list.sizeHintForRow(0)
        frame = 2 * self.component_list.frameWidth()
        self.component_list.setFixedHeight(row * len(_COMPONENTS) + frame + 2)
        self.grain_list.setMinimumHeight(row * 3 + frame + 2)
        self.grain_list.setMaximumHeight(row * 5 + frame + 2)

        outer_layout.addWidget(grain_group, stretch=1)
        outer_layout.addWidget(motor_group)
        outer_layout.addWidget(run_group)

        # -- state ------------------------------------------------------------------
        self._grains = [default_motor().grains[0]]
        self._refresh_grain_list()

        self._is_modified = False
        self._watch(
            self.ignition_mode_combo, self.ignition_height_pct,
            self.igniter_mass, self.igniter_burn_time,
            self.propellant_combo, self.grain_temp_c,
            self.chamber_inner_diameter, self.chamber_length,
            self.throat_diameter, self.exit_diameter, self.throat_length,
            self.conv_half_angle, self.div_half_angle, self.nozzle_efficiency,
            self.discharge_coeff, self.cstar_eff,
            self.engine_combo, self.voxel_size, self.dt_macro, self.max_time,
            self.timestep_0d, self.erosive_check,
            self.case_material_combo, self.case_wall, self.meop_margin_pct,
            self.safety_factor, self.liner_thickness,
            self.casting_tube_thickness,
        )
        self._update_grid_readout()
        self._on_engine_changed()
        self._refresh_component_summaries()

    def _build_component_forms(self):
        """The five component forms. Their widgets are the panel's state --
        to_motor_config reads them, _watch watches them -- they just LIVE in
        persistent dialogs instead of on the panel face."""
        # Ignition (3D flame spread) + igniter charge
        ignition_widget = QWidget()
        ignition_form = QFormLayout(ignition_widget)
        self.ignition_mode_combo = QComboBox()
        self.ignition_mode_combo.addItem("Partial Ignition", "partial")
        self.ignition_mode_combo.addItem("All Surfaces (Full Core)", "full_core")
        ignition_form.addRow("Ignition mode", self.ignition_mode_combo)
        self.ignition_height_pct = spin(0.0, 100.0, 0.0, decimals=1)
        ignition_form.addRow("Ignition start height (%)", self.ignition_height_pct)
        self.igniter_mass = spin(0.0, 100.0, 3.0, decimals=1)
        self.igniter_burn_time = spin(0.01, 5.0, 0.3)
        ignition_form.addRow("Igniter mass (g)", self.igniter_mass)
        ignition_form.addRow("Igniter burn time (s)", self.igniter_burn_time)

        def _on_ignition_mode_changed(index):
            # Height means anything only in 3D partial (flame-spread) mode;
            # engine() is safe here because this fires on user edits, after
            # __init__ has built the engine combo.
            self.ignition_height_pct.setEnabled(
                self.engine() == "3d"
                and self.ignition_mode_combo.itemData(index) == "partial")
        self.ignition_mode_combo.currentIndexChanged.connect(_on_ignition_mode_changed)

        # Propellant: built-ins plus the user's own library (Step 5.4).
        try:
            self._user_propellants = {prop.name: prop
                                      for prop in load_user_propellants()}
            self._library_error = None
        except ValueError as exc:
            self._user_propellants = {}
            self._library_error = str(exc)
        propellant_widget = QWidget()
        propellant_form = QFormLayout(propellant_widget)
        self.propellant_combo = QComboBox()
        self.propellant_combo.addItems(self._propellant_names())
        self.propellant_combo.setCurrentText(DEFAULT_PROPELLANT_NAME)
        self.propellant_summary = QLabel("-")
        self.propellant_summary.setWordWrap(True)
        self.edit_library_button = QPushButton("Edit library...")
        self.edit_library_button.clicked.connect(self.open_propellant_editor)
        propellant_form.addRow("Propellant", self.propellant_combo)
        # Soak temperature for sigma_p (Step 6.2); stored in Kelvin on the
        # document, rendered Celsius here. 20 C = the T_ref default -> no-op.
        self.grain_temp_c = spin(-60.0, 70.0, 20.0, decimals=1)
        self.grain_temp_c.setSuffix(" °C")
        self.grain_temp_c.setToolTip(
            "Grain soak temperature. Scales the burn rate by "
            "exp(σp·(Tg − Tref)); no effect unless the propellant defines a "
            "temperature sensitivity σp in the library.")
        propellant_form.addRow("Grain temperature", self.grain_temp_c)
        propellant_form.addRow(self.edit_library_button)
        propellant_form.addRow(self.propellant_summary)
        self.propellant_combo.currentTextChanged.connect(self._update_propellant_summary)
        self._update_propellant_summary()

        # Chamber
        chamber_widget = QWidget()
        chamber_form = QFormLayout(chamber_widget)
        self.chamber_inner_diameter = LengthSpin(2.0, 500.0, 60.0)
        self.chamber_length = LengthSpin(1.0, 1000.0, 100.0)
        chamber_form.addRow("Inner diameter", self.chamber_inner_diameter)
        chamber_form.addRow("Length", self.chamber_length)

        # Nozzle (+ the schematic meridional sketch)
        nozzle_widget = QWidget()
        nozzle_form = QFormLayout(nozzle_widget)
        self.throat_diameter = LengthSpin(1.0, 100.0, 6.18)
        self.exit_diameter = LengthSpin(1.0, 300.0, 15.14)
        self.throat_length = LengthSpin(0.0, 100.0, 0.0)
        self.conv_half_angle = spin(10.0, 80.0, 45.0, decimals=1)
        self.div_half_angle = spin(1.0, 45.0, 12.0, decimals=1)
        self.nozzle_efficiency = spin(0.50, 1.00, 1.00)
        self.discharge_coeff = spin(0.50, 1.20, 1.00)
        self.cstar_eff = spin(0.50, 1.00, 0.976, decimals=3)
        nozzle_form.addRow("Throat diameter", self.throat_diameter)
        nozzle_form.addRow("Exit diameter", self.exit_diameter)
        nozzle_form.addRow("Throat length", self.throat_length)
        nozzle_form.addRow("Convergence half angle (deg)", self.conv_half_angle)
        nozzle_form.addRow("Divergence half angle (deg)", self.div_half_angle)
        nozzle_form.addRow("Nozzle efficiency", self.nozzle_efficiency)
        nozzle_form.addRow("Discharge coeff C_d", self.discharge_coeff)
        nozzle_form.addRow("c* efficiency", self.cstar_eff)
        self._nozzle_fig = Figure(figsize=(3.0, 1.6))
        self.nozzle_canvas = FigureCanvasQTAgg(self._nozzle_fig)
        self.nozzle_canvas.setFixedHeight(160)
        self._nozzle_ax = self._nozzle_fig.add_subplot(111)
        self._nozzle_ax.set_aspect("equal")
        self._nozzle_ax.set_axis_off()
        nozzle_form.addRow(self.nozzle_canvas)
        for widget in (self.throat_diameter, self.exit_diameter, self.throat_length,
                       self.conv_half_angle, self.div_half_angle,
                       self.chamber_inner_diameter):
            widget.valueChanged.connect(self._redraw_nozzle_profile)
        self._redraw_nozzle_profile()

        # Simulation
        sim_widget = QWidget()
        sim_form = QFormLayout(sim_widget)
        self.voxel_size = spin(0.2, 10.0, 1.0, decimals=2)
        self.voxel_size.setSuffix(" mm")
        self.grid_dims_label = QLabel("-")
        self.dt_macro = spin(0.001, 1.0, 0.05, decimals=3)
        self.max_time = spin(0.1, 30.0, 5.0)
        self.timestep_0d = spin(0.001, 1.0, 0.03, decimals=3)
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
        sim_form.addRow("0D timestep (s)", self.timestep_0d)
        sim_form.addRow(self.erosive_check)
        for widget in (self.voxel_size, self.dt_macro, self.max_time):
            widget.valueChanged.connect(self._update_grid_readout)

        # Hardware sizing (Step 6.3): inputs for ext/hardware. The case wall
        # is the USER'S choice -- the statistics report the thin-wall minimum
        # against it after a run; nothing here resizes anything by itself.
        hardware_widget = QWidget()
        hardware_form = QFormLayout(hardware_widget)
        self.case_material_combo = QComboBox()
        self.case_material_combo.addItems(list(MATERIALS))
        hardware_form.addRow("Case material", self.case_material_combo)
        self.case_wall = LengthSpin(0.0, 50.0, 0.0)
        self.case_wall.setToolTip(
            "Chosen case wall thickness. 0 = not sized: the Statistics tab "
            "then skips the hardware rows.")
        hardware_form.addRow("Case wall", self.case_wall)
        self.meop_margin_pct = spin(0.0, 100.0, 10.0, decimals=1)
        self.meop_margin_pct.setSuffix(" %")
        self.meop_margin_pct.setToolTip(
            "MEOP = simulated peak Pc × (1 + margin): batch, temperature "
            "and modeling scatter.")
        hardware_form.addRow("MEOP margin", self.meop_margin_pct)
        self.safety_factor = spin(1.0, 10.0, 1.5, decimals=2)
        hardware_form.addRow("Safety factor", self.safety_factor)
        self.liner_thickness = LengthSpin(0.0, 20.0, 0.0)
        self.casting_tube_thickness = LengthSpin(0.0, 20.0, 0.0)
        hardware_form.addRow("Liner thickness", self.liner_thickness)
        hardware_form.addRow("Casting tube", self.casting_tube_thickness)
        self.hardware_bore_label = QLabel("-")
        self.hardware_bore_label.setWordWrap(True)
        hardware_form.addRow(self.hardware_bore_label)
        self.apply_bore_button = QPushButton("Apply liner/tube to grain OD")
        self.apply_bore_button.setToolTip(
            "Sets every grain's outer diameter to bore − 2·(liner + casting "
            "tube). Explicit action: nothing resizes grains automatically.")
        self.apply_bore_button.clicked.connect(self._apply_hardware_bore)
        hardware_form.addRow(self.apply_bore_button)
        for widget in (self.liner_thickness, self.casting_tube_thickness,
                       self.chamber_inner_diameter):
            widget.valueChanged.connect(self._update_hardware_bore_label)
        self._update_hardware_bore_label()

        self._component_dialogs = {
            "Nozzle": ComponentDialog("Nozzle", nozzle_widget, self),
            "Propellant": ComponentDialog("Propellant", propellant_widget, self),
            "Chamber": ComponentDialog("Chamber", chamber_widget, self),
            "Ignition": ComponentDialog("Ignition", ignition_widget, self),
            "Simulation": ComponentDialog("Simulation", sim_widget, self),
            "Hardware": ComponentDialog("Hardware", hardware_widget, self),
        }

    # -- component list -----------------------------------------------------------

    def _edit_component(self):
        row = self.component_list.currentRow()
        if row < 0:
            return
        self._component_dialogs[_COMPONENTS[row]].exec()
        self._refresh_component_summaries()

    def _refresh_component_summaries(self):
        """One line of truth per component row, so the panel reads like a
        drawing's title block without opening anything."""
        engine = self.engine()
        if engine == "3d":
            sim = (f"Simulation — 3D · voxel {self.voxel_size.value():.2f} mm · "
                   f"dt {self.dt_macro.value():.3f} s")
        else:
            sim = f"Simulation — {engine} · dt {self.timestep_0d.value():.3f} s"
        igniter = (f"igniter {self.igniter_mass.value():.1f} g"
                   if self.igniter_mass.value() > 0.0 else "no igniter")
        summaries = {
            "Nozzle": (f"Nozzle — Ø{units.fmt_length_m(self.throat_diameter.value() * MM)}"
                       f" → {units.fmt_length_m(self.exit_diameter.value() * MM)}"),
            "Propellant": f"Propellant — {self.propellant_combo.currentText()}",
            "Chamber": (f"Chamber — Ø{units.fmt_length_m(self.chamber_inner_diameter.value() * MM)}"
                        f" × {units.fmt_length_m(self.chamber_length.value() * MM)}"),
            "Ignition": (f"Ignition — {self.ignition_mode_combo.currentData()}, "
                         f"{igniter}"),
            "Simulation": sim,
            "Hardware": (
                f"Hardware — {self.case_material_combo.currentText()}, wall "
                f"{units.fmt_length_m(self.case_wall.value() * MM)}"
                if self.case_wall.value() > 0.0 else "Hardware — not sized"),
        }
        for i, name in enumerate(_COMPONENTS):
            self.component_list.item(i).setText(summaries[name])

    # -- grain list operations --------------------------------------------------

    def grains(self):
        return list(self._grains)

    def _refresh_grain_list(self):
        selected = self.grain_list.currentRow()
        self.grain_list.clear()
        for i, grain in enumerate(self._grains):
            self.grain_list.addItem(f"{i + 1}. {grain_summary(grain)}")
        if self._grains:
            self.grain_list.setCurrentRow(
                min(selected if selected >= 0 else 0, len(self._grains) - 1))
        has_selection = bool(self._grains)
        for b in (self.edit_grain_button, self.remove_grain_button,
                  self.up_button, self.down_button):
            b.setEnabled(has_selection)
        self._redraw_grain_preview()

    def _redraw_grain_preview(self, *args):
        row = self.grain_list.currentRow()
        ax = self._grain_preview_ax
        if 0 <= row < len(self._grains):
            try:
                draw_grain_cross_section(ax, self._grains[row])
            except ValueError as exc:
                ax.clear()
                ax.set_axis_off()
                ax.text(0.5, 0.5, f"invalid geometry:\n{exc}", ha="center",
                        va="center", fontsize=8, transform=ax.transAxes,
                        color="tab:red")
        else:
            ax.clear()
            ax.set_axis_off()
        self.grain_preview_canvas.draw_idle()

    def _add_grain(self):
        grain = edit_grain(self)
        if grain is not None:
            self._grains.append(grain)
            self._refresh_grain_list()
            self.grain_list.setCurrentRow(len(self._grains) - 1)
            self._mark_modified()

    def _edit_grain(self):
        row = self.grain_list.currentRow()
        if row < 0:
            return
        grain = edit_grain(self, self._grains[row])
        if grain is not None:
            self._grains[row] = grain
            self._refresh_grain_list()
            self._mark_modified()

    def _remove_grain(self):
        row = self.grain_list.currentRow()
        if row < 0:
            return
        del self._grains[row]
        self._refresh_grain_list()
        self._mark_modified()

    def _move_grain(self, delta):
        row = self.grain_list.currentRow()
        target = row + delta
        if row < 0 or not 0 <= target < len(self._grains):
            return
        self._grains[row], self._grains[target] = (
            self._grains[target], self._grains[row])
        self._refresh_grain_list()
        self.grain_list.setCurrentRow(target)
        self._mark_modified()

    def _export_core(self):
        """Initial core outline of the SELECTED grain as CSV polylines
        (loop_index, x_m, y_m) -- the manufacturing check the old panel had.
        An end burner has no cross-section to export."""
        row = self.grain_list.currentRow()
        if row < 0:
            return
        grain = self._grains[row]
        if grain.type == "endburner":
            QMessageBox.information(
                self, "No core outline",
                "An end burner has no port cross-section to export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export core outline", "core_outline.csv", "CSV files (*.csv)")
        if not path:
            return
        try:
            polylines = core_boundary_polylines(
                grain.type, grain.to_params(), self.voxel_size.value() * MM)
            rows = []
            for i, polyline in enumerate(polylines):
                for x, y in polyline:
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

    # -- hardware (Step 6.3) --------------------------------------------------------

    def _hardware_grain_od(self):
        """Grain OD the bore supports after liner + casting tube, m."""
        return max_grain_od(
            self.chamber_inner_diameter.value() * MM,
            self.liner_thickness.value() * MM,
            self.casting_tube_thickness.value() * MM)

    def _update_hardware_bore_label(self, *args):
        od = self._hardware_grain_od()
        self.hardware_bore_label.setText(
            f"Bore − liner/tube → max grain OD "
            f"{units.fmt_length_m(od) if od > 0 else 'none (annulus eats the bore)'}")

    def _apply_hardware_bore(self):
        """EXPLICIT action (MASTER_PLAN 6.3: no silent geometry changes):
        set every grain's OD to bore − 2·(liner + casting tube). Atomic --
        if any grain would become invalid, nothing changes."""
        radius = self._hardware_grain_od() / 2.0
        if radius <= 0.0:
            QMessageBox.warning(self, "No room",
                                "Liner and casting tube leave no bore.")
            return
        updated = []
        for i, grain in enumerate(self._grains):
            if "outer_radius" not in grain.properties:
                QMessageBox.warning(
                    self, "Cannot apply",
                    f"grain {i + 1} ({grain.type}) has no outer_radius field.")
                return
            properties = dict(grain.properties)
            properties["outer_radius"] = radius
            candidate = GrainSpec(grain.type, properties, grain.inhibited_ends)
            errors = [a for a in candidate.validate(i)
                      if a.level is AlertLevel.ERROR]
            if errors:
                QMessageBox.warning(
                    self, "Cannot apply",
                    "The new OD would make a grain invalid; nothing was "
                    "changed:\n" + "\n".join(str(e) for e in errors))
                return
            updated.append(candidate)
        self._grains = updated
        self._refresh_grain_list()
        self._mark_modified()
        QMessageBox.information(
            self, "Applied",
            f"All grain ODs set to {units.fmt_length_m(radius * 2.0)}.")

    # -- engine-dependent enabling ------------------------------------------------

    def engine(self):
        return self.engine_combo.currentData()

    def _on_engine_changed(self, *args):
        """Gray out what the selected engine does not read. The igniter charge
        feeds the 3D chamber and the 0D transient ODE; the quasi-steady closure
        has no chamber state for it to pressurize."""
        engine = self.engine()
        is_3d = engine == "3d"
        for widget in (self.voxel_size, self.dt_macro, self.max_time,
                       self.erosive_check, self.ignition_mode_combo):
            widget.setEnabled(is_3d)
        self.ignition_height_pct.setEnabled(
            is_3d and self.ignition_mode_combo.currentData() == "partial")
        self.timestep_0d.setEnabled(not is_3d)
        uses_igniter = engine in ("3d", "0d_ode")
        self.igniter_mass.setEnabled(uses_igniter)
        self.igniter_burn_time.setEnabled(uses_igniter)
        self._refresh_component_summaries()

    # -- propellant library (Step 5.4) --------------------------------------------

    def _propellant_names(self):
        return sorted(BUILTIN_PROPELLANTS) + sorted(self._user_propellants)

    def propellant_by_name(self, name):
        """Built-in or user propellant; the editor refuses name collisions,
        so the two dicts are disjoint."""
        if name in self._user_propellants:
            return self._user_propellants[name]
        return BUILTIN_PROPELLANTS[name]

    def open_propellant_editor(self):
        editor = PropellantEditor(list(self._user_propellants.values()), self)
        editor.exec()
        if editor.library_changed:
            self.reload_user_propellants()

    def reload_user_propellants(self):
        """Re-read the library and rebuild the combo, keeping the selection
        when it still exists (a deleted selection falls back to the default)."""
        selected = self.propellant_combo.currentText()
        before = self.propellant_by_name(selected)
        try:
            self._user_propellants = {prop.name: prop
                                      for prop in load_user_propellants()}
            self._library_error = None
        except ValueError as exc:
            self._library_error = str(exc)
        self.propellant_combo.blockSignals(True)
        self.propellant_combo.clear()
        names = self._propellant_names()
        self.propellant_combo.addItems(names)
        self.propellant_combo.setCurrentText(
            selected if selected in names else DEFAULT_PROPELLANT_NAME)
        self.propellant_combo.blockSignals(False)
        self._update_propellant_summary()
        # The next run reads the resolved propellant, so the config changed
        # when the selection moved OR when the selected name now resolves to
        # different DATA (the editor edited it in place -- comparing names
        # alone missed that, and Start reused the stale configuration).
        after = self.propellant_combo.currentText()
        if after != selected or self.propellant_by_name(after) != before:
            self._mark_modified()

    # -- shared plumbing (propellant summary, dirty flag, grid readout, sketch) --

    def _update_propellant_summary(self):
        if self._library_error:
            self.propellant_summary.setText(
                "user propellant library unreadable:\n" + self._library_error)
            return
        prop = self.propellant_by_name(self.propellant_combo.currentText())
        lo = min(t.min_pressure for t in prop.tabs) / 1e6
        hi = max(t.max_pressure for t in prop.tabs) / 1e6
        tabs = "1 tab" if len(prop.tabs) == 1 else f"{len(prop.tabs)} tabs"
        self.propellant_summary.setText(
            f"ρ = {prop.density:.0f} kg/m³ · {tabs} · valid {lo:.2f}–{hi:.2f} MPa\n"
            f"c*_ideal = {prop.tabs[0].c_star_ideal:.1f} m/s "
            f"(γ = {prop.tabs[0].k}, T₀ = {prop.tabs[0].t:.0f} K)")

    def _watch(self, *widgets):
        for w in widgets:
            if isinstance(w, QComboBox):
                w.currentIndexChanged.connect(self._mark_modified)
            elif isinstance(w, QCheckBox):
                w.toggled.connect(self._mark_modified)
            else:
                w.valueChanged.connect(self._mark_modified)

    def _mark_modified(self, *args):
        self._is_modified = True
        self._refresh_component_summaries()
        self.config_changed.emit()

    def is_modified(self):
        return self._is_modified

    def clear_modified(self):
        self._is_modified = False

    def grid_cost(self):
        """3D-engine cost estimate SUMMED over the grain stack (one grid per
        grain since 7.2), including the playback frame cache. dims shown are
        the largest grain's."""
        if not self._grains:
            return geometry.estimate_grid_cost(0.03, 0.1, self.voxel_size.value() * MM)
        frames = int(self.max_time.value() / self.dt_macro.value()) + 1
        costs = [geometry.estimate_grid_cost(
                     g.to_params().outer_radius, g.to_params().length,
                     self.voxel_size.value() * MM, frame_count=frames)
                 for g in self._grains]
        biggest = max(costs, key=lambda c: c.cells)
        return geometry.GridCost(
            dims=biggest.dims,
            cells=sum(c.cells for c in costs),
            solver_bytes=sum(c.solver_bytes for c in costs),
            frame_bytes=sum(c.frame_bytes for c in costs))

    def _update_grid_readout(self):
        cost = self.grid_cost()
        nx, ny, nz = cost.dims
        text = f"{nx} x {ny} x {nz}  ({cost.cells:,} cells)"
        if cost.over_soft_limit:
            text += f"  -- large, up to ~{cost.total_gb:.1f} GB"
        self.grid_dims_label.setText(text)

    def _redraw_nozzle_profile(self):
        """SCHEMATIC meridional nozzle sketch -- deliberately not to scale
        (see the layout notes in gui/CLAUDE.md; unchanged from the old panel)."""
        r_t = self.throat_diameter.value() / 2.0
        r_e = self.exit_diameter.value() / 2.0
        r_ch = self.chamber_inner_diameter.value() / 2.0
        ax = self._nozzle_ax
        ax.clear()
        ax.set_axis_off()
        if r_t < r_ch and r_t < r_e:
            rd_ch = min(max(r_ch / r_t, 1.3), 2.8)
            rd_e = min(max(r_e / r_t, 1.2), 2.8)
            ld_t = min(self.throat_length.value() / r_t, 2.0)
            l_conv = (rd_ch - 1.0) / math.tan(math.radians(self.conv_half_angle.value()))
            l_div = (rd_e - 1.0) / math.tan(math.radians(self.div_half_angle.value()))
            x = [-ld_t / 2.0 - l_conv, -ld_t / 2.0, ld_t / 2.0, ld_t / 2.0 + l_div]
            r = [rd_ch, 1.0, 1.0, rd_e]
            ax.plot(x, r, color="tab:blue")
            ax.plot(x, [-v for v in r], color="tab:blue")
            ax.axhline(0.0, color="gray", linewidth=0.6, linestyle="--")
            half = max(l_conv, l_div) + ld_t / 2.0
            ax.set_xlim(-1.05 * half, 1.05 * half)
            ax.set_ylim(-3.0, 3.0)
            ax.set_aspect("equal")
        else:
            ax.text(0.5, 0.5, "invalid nozzle", ha="center", va="center",
                    transform=ax.transAxes)
        self.nozzle_canvas.draw_idle()

    # -- motor document adapters --------------------------------------------------

    def to_motor_config(self, quiet=False):
        """The panel as a MotorConfig, or None after a warning dialog. The
        chamber and nozzle sanity checks that used to live in get_config run
        here, so a save validates exactly what a run does. `quiet=True`
        (the undo stack's snapshots) returns None without any dialog -- a
        mid-edit invalid state is not an event, just not a snapshot."""
        if not self._grains:
            if not quiet:
                QMessageBox.warning(self, "No grains", "Add at least one grain.")
            return None
        chamber_d = self.chamber_inner_diameter.value() * MM
        chamber_l = self.chamber_length.value() * MM
        max_od = max(g.to_params().outer_radius * 2.0 for g in self._grains)
        total_length = sum(g.to_params().length for g in self._grains)
        if chamber_d < max_od or chamber_l < total_length:
            if not quiet:
                QMessageBox.warning(
                    self, "Invalid chamber",
                    "Chamber must enclose the grain stack:\n"
                    "inner diameter >= widest grain, length >= total grain length.")
            return None
        d_throat = self.throat_diameter.value()
        d_exit = self.exit_diameter.value()
        if d_exit <= d_throat:
            if not quiet:
                QMessageBox.warning(
                    self, "Invalid nozzle",
                    "Exit diameter must be larger than throat diameter.")
            return None
        if not quiet and self.igniter_mass.value() == 0.0 and self.engine() == "3d":
            QMessageBox.warning(
                self, "No igniter charge",
                "Igniter mass is 0: the run starts from an idealized seed-"
                "pressure impulse with no sustained igniter flow.\n"
                "Expect a deep startup pressure dip while the flame spreads.\n"
                "(This setting is kept for regression comparisons.)")

        envelope = sum(math.pi * g.to_params().outer_radius**2 * g.to_params().length
                       for g in self._grains)
        vc_extra = math.pi / 4.0 * chamber_d**2 * chamber_l - envelope

        nozzle = NozzleSpec(
            throat_diameter=d_throat * MM,
            exit_diameter=d_exit * MM,
            throat_length=self.throat_length.value() * MM,
            div_angle_deg=self.div_half_angle.value(),
            conv_angle_deg=self.conv_half_angle.value(),
            efficiency=self.nozzle_efficiency.value(),
        )
        settings = SimSettings(timestep=self.timestep_0d.value())
        rsim = RsimExtras(
            engine=self.engine(),
            cd=self.discharge_coeff.value(),
            cstar_eff=self.cstar_eff.value(),
            igniter_mass=self.igniter_mass.value() * 1e-3,     # g -> kg
            igniter_burn_time=self.igniter_burn_time.value(),
            erosive_enabled=self.erosive_check.isChecked(),
            vc_extra=vc_extra,
            voxel_size=self.voxel_size.value() * MM,
            dt_macro=self.dt_macro.value(),
            max_time=self.max_time.value(),
            ignition_mode=self.ignition_mode_combo.currentData(),
            ignition_height_pct=self.ignition_height_pct.value(),
            chamber_diameter=chamber_d,
            chamber_length=chamber_l,
            grain_temp=self.grain_temp_c.value() + 273.15,   # C -> K, once
            case_material=self.case_material_combo.currentText(),
            case_wall=self.case_wall.value() * MM,
            meop_margin=self.meop_margin_pct.value() / 100.0,
            safety_factor=self.safety_factor.value(),
            liner_thickness=self.liner_thickness.value() * MM,
            casting_tube_thickness=self.casting_tube_thickness.value() * MM,
        )
        return MotorConfig(
            grains=[GrainSpec(g.type, dict(g.properties), g.inhibited_ends)
                    for g in self._grains],
            nozzle=nozzle, settings=settings, rsim=rsim,
            propellant=self.propellant_by_name(self.propellant_combo.currentText()))

    def apply_motor_config(self, config):
        """Set every widget and the grain list from `config`. Returns warnings
        for what could not be shown exactly. Raises ValueError only for a grain
        type no form can edit (there is none today; the guard survives for a
        future document)."""
        warnings = []
        if not config.grains:
            raise ValueError("the document has no grains")
        self._grains = [GrainSpec(g.type, dict(g.properties), g.inhibited_ends)
                        for g in config.grains]
        self._refresh_grain_list()

        nozzle = config.nozzle
        self.throat_diameter.setValue(nozzle.throat_diameter / MM)
        self.exit_diameter.setValue(nozzle.exit_diameter / MM)
        self.throat_length.setValue(nozzle.throat_length / MM)
        self.div_half_angle.setValue(nozzle.div_angle_deg)
        self.conv_half_angle.setValue(nozzle.conv_angle_deg)
        self.nozzle_efficiency.setValue(nozzle.efficiency)

        self.timestep_0d.setValue(config.settings.timestep)

        rsim = config.rsim
        index = self.engine_combo.findData(rsim.engine)
        if index >= 0:
            self.engine_combo.setCurrentIndex(index)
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
        self.grain_temp_c.setValue(rsim.grain_temp - 273.15)   # K -> C, once
        material_index = self.case_material_combo.findText(rsim.case_material)
        if material_index >= 0:
            self.case_material_combo.setCurrentIndex(material_index)
        self.case_wall.setValue(rsim.case_wall / MM)
        self.meop_margin_pct.setValue(rsim.meop_margin * 100.0)
        self.safety_factor.setValue(rsim.safety_factor)
        self.liner_thickness.setValue(rsim.liner_thickness / MM)
        self.casting_tube_thickness.setValue(rsim.casting_tube_thickness / MM)

        known = (config.propellant.name in BUILTIN_PROPELLANTS
                 or config.propellant.name in self._user_propellants)
        if known:
            self.propellant_combo.setCurrentText(config.propellant.name)
            if self.propellant_by_name(config.propellant.name) != config.propellant:
                warnings.append(
                    f"the document's {config.propellant.name!r} data differs "
                    "from the library's; the next run and save use the "
                    "LIBRARY version")
        else:
            warnings.append(
                f"propellant {config.propellant.name!r} is not in the library; "
                f"the combo still shows {self.propellant_combo.currentText()!r} "
                "(the document itself keeps its own full propellant data)")

        self._apply_chamber(config)
        self._refresh_component_summaries()
        # Loading a document counts as an edit for the run (Start must
        # reconfigure) but the DOCUMENT dirty flag is the controller's business
        # -- it clears its own flag after calling this.
        return warnings

    def _apply_chamber(self, config):
        """Restore the chamber bore. A GUI-written document carries it; a
        foreign .ric hugs the grain stack, absorbing any vc_extra as added
        length at the stack's widest OD so vc_extra survives the round trip."""
        rsim = config.rsim
        if rsim.chamber_diameter > 0.0 and rsim.chamber_length > 0.0:
            self.chamber_inner_diameter.setValue(rsim.chamber_diameter / MM)
            self.chamber_length.setValue(rsim.chamber_length / MM)
            return
        max_od = max(g.to_params().outer_radius * 2.0 for g in config.grains)
        total_length = sum(g.to_params().length for g in config.grains)
        envelope = sum(math.pi * g.to_params().outer_radius**2 * g.to_params().length
                       for g in config.grains)
        bore_area = math.pi / 4.0 * max_od**2
        # Hugging chamber: volume = envelope + vc_extra, at the widest OD.
        # With mixed grain diameters the bore volume exceeds the envelope, so
        # the extra length only covers what vc_extra adds beyond that gap.
        gap = bore_area * total_length - envelope
        extra_length = max(rsim.vc_extra - gap, 0.0) / bore_area
        self.chamber_inner_diameter.setValue(max_od / MM)
        self.chamber_length.setValue((total_length + extra_length) / MM)
