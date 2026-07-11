"""Per-grain editing form, extracted from the old ParamPanel (Step 5.2).

One `GrainForm` edits one `motor.GrainSpec`: shape combo, the shared
diameter/length fields, a per-shape parameter stack, the inhibited-ends combo,
and the DXF loader. All bore/OD inputs are DIAMETERS (mm) -- the convention
every motor drawing uses -- halved exactly once at the GrainSpec boundary; the
backend dataclasses stay radius-based.

The form knows nothing about engines. An end burner is offered here because the
0D engines simulate it; whether the MOTOR can run (a 3D motor cannot take an
end burner, or a second grain) is `motor.MotorConfig.validate`'s job, reported
at Start rather than by hiding shapes.
"""

import os

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QLabel, QMessageBox,
    QPushButton, QSpinBox, QStackedWidget, QVBoxLayout, QWidget,
)

from rocket_sim.grain_shapes import (
    BatesGrainParams,
    CGrainParams,
    ConicalGrainParams,
    DGrainParams,
    DxfGrainParams,
    EndBurnerGrainParams,
    FinocylGrainParams,
    MoonGrainParams,
    RodTubeGrainParams,
    StarGrainParams,
    XCoreGrainParams,
    core_boundary_polylines,
    load_dxf_core_polygon,
)
from rocket_sim.gui.units import LengthSpin, fmt_length_m
from rocket_sim.motor import GRAIN_TYPES, INHIBITED_ENDS, GrainSpec

MM = 1.0e-3

# Combo order. Every GRAIN_TYPES key appears (a pinned test): the 0D engines
# run all of them, and motor.validate() reports what the 3D engine cannot.
SHAPE_ORDER = ("bates", "star", "finocyl", "moon", "xcore", "cgrain",
               "dgrain", "rodtube", "conical", "endburner", "dxf")


def spin(lo, hi, default, decimals=2):
    """A plain spin box for the NON-length quantities (angles, efficiencies,
    counts of seconds, grams). Length fields use units.LengthSpin, which
    stores millimeters and renders the active length unit."""
    box = QDoubleSpinBox()
    box.setRange(lo, hi)
    box.setDecimals(decimals)
    box.setValue(default)
    return box


def draw_grain_cross_section(ax, grain):
    """The grain's initial cross-section on `ax`: propellant as a filled OD
    disc, the port as a white cutout with its exact voxelized outline
    (`core_boundary_polylines`, the same field the simulator seeds from -- so
    what the preview shows IS what would burn, DXF uploads included).

    Conical draws both its core circles (forward dashed, aft solid); an end
    burner has no port and says so. Raises nothing: invalid mid-edit geometry
    is caught by the caller, which draws the message instead.
    """
    ax.clear()
    ax.set_axis_off()
    ax.set_aspect("equal")
    params = grain.to_params()
    radius = params.outer_radius
    theta = np.linspace(0.0, 2.0 * np.pi, 181)
    ax.fill(radius * np.cos(theta), radius * np.sin(theta),
            color="0.80", zorder=1)
    ax.plot(radius * np.cos(theta), radius * np.sin(theta),
            color="tab:blue", linewidth=1.3, zorder=4)

    if grain.type == "endburner":
        ax.text(0.0, 0.0, "end burner\n(solid: burns on the aft face)",
                ha="center", va="center", fontsize=8)
    else:
        # ~150 cells across the diameter resolves star fillets and stays fast
        # enough to redraw on every keystroke.
        loops = core_boundary_polylines(grain.type, params, radius / 75.0)
        styles = (["--", "-"] if grain.type == "conical"
                  else ["-"] * len(loops))
        for loop, style in zip(loops, styles):
            if style == "-":
                ax.fill(loop[:, 0], loop[:, 1], color="white", zorder=2)
            ax.plot(loop[:, 0], loop[:, 1], color="tab:red",
                    linewidth=1.1, linestyle=style, zorder=3)

    limit = 1.08 * radius
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)


class GrainForm(QWidget):
    """Edits one grain. `changed` fires on any widget edit (the dialog uses it
    only indirectly; the panel's dirty tracking runs through list mutations)."""

    changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        form = QFormLayout()
        layout.addLayout(form)

        self.shape_combo = QComboBox()
        self.shape_combo.addItems(SHAPE_ORDER)
        form.addRow("Shape", self.shape_combo)

        self.outer_diameter = LengthSpin(2.0, 400.0, 60.0)
        self.length = LengthSpin(1.0, 500.0, 100.0)
        form.addRow("Outer diameter", self.outer_diameter)
        form.addRow("Length", self.length)

        # -- per-shape stacks, one page per SHAPE_ORDER entry -----------------
        self.bates_stack = QWidget()
        bates_form = QFormLayout(self.bates_stack)
        self.core_diameter = LengthSpin(1.0, 380.0, 20.0)
        bates_form.addRow("Core diameter", self.core_diameter)

        self.star_stack = QWidget()
        star_form = QFormLayout(self.star_stack)
        self.star_core_diameter = LengthSpin(1.0, 380.0, 16.0)
        self.star_point_diameter = LengthSpin(1.0, 390.0, 36.0)
        self.star_points = QSpinBox()
        self.star_points.setRange(3, 12)
        self.star_points.setValue(5)
        self.star_fillet_radius = LengthSpin(0.0, 50.0, 0.0)
        star_form.addRow("Core diameter", self.star_core_diameter)
        star_form.addRow("Star point diameter", self.star_point_diameter)
        star_form.addRow("Number of points", self.star_points)
        star_form.addRow("Fillet radius", self.star_fillet_radius)

        self.finocyl_stack = QWidget()
        finocyl_form = QFormLayout(self.finocyl_stack)
        self.fin_core_diameter = LengthSpin(1.0, 380.0, 20.0)
        self.fin_count = QSpinBox()
        self.fin_count.setRange(1, 16)
        self.fin_count.setValue(6)
        self.fin_width = LengthSpin(0.5, 100.0, 4.0)
        self.fin_length = LengthSpin(0.5, 190.0, 10.0)
        finocyl_form.addRow("Core diameter", self.fin_core_diameter)
        finocyl_form.addRow("Fin count", self.fin_count)
        finocyl_form.addRow("Fin width", self.fin_width)
        finocyl_form.addRow("Fin length", self.fin_length)

        self.moon_stack = QWidget()
        moon_form = QFormLayout(self.moon_stack)
        self.moon_core_diameter = LengthSpin(1.0, 380.0, 20.0)
        self.moon_core_offset = LengthSpin(0.0, 190.0, 4.0)
        moon_form.addRow("Core diameter", self.moon_core_diameter)
        moon_form.addRow("Core offset", self.moon_core_offset)

        self.xcore_stack = QWidget()
        xcore_form = QFormLayout(self.xcore_stack)
        self.xcore_slot_width = LengthSpin(0.5, 100.0, 8.0)
        self.xcore_slot_length = LengthSpin(1.0, 390.0, 40.0)
        xcore_form.addRow("Slot width", self.xcore_slot_width)
        xcore_form.addRow("Slot length", self.xcore_slot_length)

        self.cgrain_stack = QWidget()
        cgrain_form = QFormLayout(self.cgrain_stack)
        self.cgrain_slot_width = LengthSpin(0.5, 100.0, 8.0)
        self.cgrain_slot_offset = LengthSpin(-190.0, 190.0, 0.0)
        cgrain_form.addRow("Slot width", self.cgrain_slot_width)
        cgrain_form.addRow("Slot offset", self.cgrain_slot_offset)

        self.dgrain_stack = QWidget()
        dgrain_form = QFormLayout(self.dgrain_stack)
        self.dgrain_slot_offset = LengthSpin(0.5, 190.0, 15.0)
        dgrain_form.addRow("Flat face offset", self.dgrain_slot_offset)

        self.rodtube_stack = QWidget()
        rodtube_form = QFormLayout(self.rodtube_stack)
        self.rod_diameter = LengthSpin(1.0, 380.0, 16.0)
        self.tube_bore_diameter = LengthSpin(2.0, 390.0, 32.0)
        rodtube_form.addRow("Rod diameter", self.rod_diameter)
        rodtube_form.addRow("Tube bore diameter", self.tube_bore_diameter)

        self.conical_stack = QWidget()
        conical_form = QFormLayout(self.conical_stack)
        self.conical_fwd_diameter = LengthSpin(1.0, 380.0, 16.0)
        self.conical_aft_diameter = LengthSpin(1.0, 380.0, 28.0)
        conical_form.addRow("Forward core diameter", self.conical_fwd_diameter)
        conical_form.addRow("Aft core diameter", self.conical_aft_diameter)

        # An end burner is a solid cylinder burning on one face: no extra
        # parameters beyond diameter and length, and no inhibitedEnds either
        # (openMotor's EndBurningGrain has no such property; ric.py refuses to
        # write one). The combo below is disabled for it.
        self.endburner_stack = QWidget()
        endburner_form = QFormLayout(self.endburner_stack)
        endburner_form.addRow(QLabel("Burns on the aft face only."))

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
        for name in SHAPE_ORDER:
            self.shape_stack.addWidget(getattr(self, f"{name}_stack"))
        form.addRow(self.shape_stack)
        self.shape_combo.currentIndexChanged.connect(self.shape_stack.setCurrentIndex)
        self.shape_combo.currentIndexChanged.connect(self._on_shape_changed)

        self.inhibited_combo = QComboBox()
        self.inhibited_combo.addItems(INHIBITED_ENDS)
        self.inhibited_combo.setToolTip(
            "Which end faces are bonded/inhibited. Honored by the 0D engines; "
            "the 3D level set burns both ends and reports a warning instead.")
        form.addRow("Inhibited ends", self.inhibited_combo)

        # Live cross-section preview: what you typed is what would burn --
        # including whether a DXF upload actually landed where you think.
        self._preview_fig = Figure(figsize=(2.6, 2.6))
        self.preview_canvas = FigureCanvasQTAgg(self._preview_fig)
        self.preview_canvas.setFixedHeight(240)
        self._preview_ax = self._preview_fig.add_subplot(111)
        layout.addWidget(self.preview_canvas)
        self.changed.connect(self._redraw_preview)

        for combo in (self.shape_combo, self.inhibited_combo):
            combo.currentIndexChanged.connect(self._emit_changed)
        for widget in (self.star_points, self.fin_count,
                       self.outer_diameter, self.length, self.core_diameter,
                       self.star_core_diameter, self.star_point_diameter,
                       self.star_fillet_radius, self.fin_core_diameter,
                       self.fin_width, self.fin_length, self.moon_core_diameter,
                       self.moon_core_offset, self.xcore_slot_width,
                       self.xcore_slot_length, self.cgrain_slot_width,
                       self.cgrain_slot_offset, self.dgrain_slot_offset,
                       self.rod_diameter, self.tube_bore_diameter,
                       self.conical_fwd_diameter, self.conical_aft_diameter):
            widget.valueChanged.connect(self._emit_changed)
        self._redraw_preview()      # the Add dialog opens with a live sketch

    def _emit_changed(self, *args):
        self.changed.emit()

    def _on_shape_changed(self, index):
        # openMotor gives an end burner no inhibitedEnds, so neither do we.
        self.inhibited_combo.setEnabled(SHAPE_ORDER[index] != "endburner")

    def _redraw_preview(self):
        """Redraw on every edit. Mid-edit geometry is often momentarily invalid
        (grain() validates); show the validator's own words instead of a stale
        or crashing sketch."""
        try:
            draw_grain_cross_section(self._preview_ax, self.grain())
        except ValueError as exc:
            ax = self._preview_ax
            ax.clear()
            ax.set_axis_off()
            ax.text(0.5, 0.5, f"invalid geometry:\n{exc}", ha="center",
                    va="center", fontsize=8, wrap=True,
                    transform=ax.transAxes, color="tab:red")
        self.preview_canvas.draw_idle()

    # -- DXF ------------------------------------------------------------------

    def _update_dxf_status(self):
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
        self._emit_changed()

    def _remove_dxf(self):
        self._dxf_polygon = None
        self._dxf_path = None
        self._update_dxf_status()
        self._emit_changed()

    # -- GrainSpec adapters ----------------------------------------------------

    def grain(self):
        """The widgets as a validated GrainSpec. Raises ValueError with a
        user-readable message when the geometry is invalid or a DXF grain has
        no polygon loaded."""
        shape = self.shape_combo.currentText()
        outer_radius = self.outer_diameter.value() * MM / 2.0
        grain_length = self.length.value() * MM

        if shape == "bates":
            params = BatesGrainParams(
                outer_radius=outer_radius,
                core_radius=self.core_diameter.value() * MM / 2.0,
                length=grain_length)
        elif shape == "star":
            params = StarGrainParams(
                outer_radius=outer_radius,
                core_radius=self.star_core_diameter.value() * MM / 2.0,
                point_radius=self.star_point_diameter.value() * MM / 2.0,
                star_points=self.star_points.value(),
                fillet_radius=self.star_fillet_radius.value() * MM,
                length=grain_length)
        elif shape == "finocyl":
            params = FinocylGrainParams(
                outer_radius=outer_radius,
                core_radius=self.fin_core_diameter.value() * MM / 2.0,
                fin_count=self.fin_count.value(),
                fin_width=self.fin_width.value() * MM,
                fin_length=self.fin_length.value() * MM,
                length=grain_length)
        elif shape == "moon":
            params = MoonGrainParams(
                outer_radius=outer_radius,
                core_radius=self.moon_core_diameter.value() * MM / 2.0,
                core_offset=self.moon_core_offset.value() * MM,
                length=grain_length)
        elif shape == "xcore":
            params = XCoreGrainParams(
                outer_radius=outer_radius,
                slot_width=self.xcore_slot_width.value() * MM,
                slot_length=self.xcore_slot_length.value() * MM,
                length=grain_length)
        elif shape == "cgrain":
            params = CGrainParams(
                outer_radius=outer_radius,
                slot_width=self.cgrain_slot_width.value() * MM,
                slot_offset=self.cgrain_slot_offset.value() * MM,
                length=grain_length)
        elif shape == "dgrain":
            params = DGrainParams(
                outer_radius=outer_radius,
                slot_offset=self.dgrain_slot_offset.value() * MM,
                length=grain_length)
        elif shape == "rodtube":
            params = RodTubeGrainParams(
                outer_radius=outer_radius,
                rod_radius=self.rod_diameter.value() * MM / 2.0,
                core_radius=self.tube_bore_diameter.value() * MM / 2.0,
                length=grain_length)
        elif shape == "conical":
            params = ConicalGrainParams(
                outer_radius=outer_radius,
                forward_core_radius=self.conical_fwd_diameter.value() * MM / 2.0,
                aft_core_radius=self.conical_aft_diameter.value() * MM / 2.0,
                length=grain_length)
        elif shape == "endburner":
            params = EndBurnerGrainParams(
                outer_radius=outer_radius, length=grain_length)
        else:  # dxf
            if self._dxf_polygon is None:
                raise ValueError("load a DXF core outline first")
            params = DxfGrainParams(
                outer_radius=outer_radius, length=grain_length,
                polygon=self._dxf_polygon)

        _, validator = GRAIN_TYPES[shape]
        if validator is not None:
            validator(params)                # raises ValueError when invalid
        inhibited = ("Neither" if shape == "endburner"
                     else self.inhibited_combo.currentText())
        return GrainSpec.from_params(shape, params, inhibited_ends=inhibited)

    def set_grain(self, grain):
        """The inverse of grain(): every widget from a GrainSpec. The per-shape
        branches mirror the constructors above field for field."""
        index = self.shape_combo.findText(grain.type)
        if index < 0:
            raise ValueError(f"unknown grain type {grain.type!r}")
        self.shape_combo.setCurrentIndex(index)    # also flips the stack
        params = grain.to_params()
        self.outer_diameter.setValue(params.outer_radius * 2.0 / MM)
        self.length.setValue(params.length / MM)
        if grain.type != "endburner":
            self.inhibited_combo.setCurrentText(grain.inhibited_ends)

        shape = grain.type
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


def grain_summary(grain):
    """One list-row description, in the active length unit:
    'bates  Ø60.00 mm×100.00 mm' / 'bates  Ø2.362 in×3.937 in'."""
    params = grain.to_params()
    text = (f"{grain.type}  Ø{fmt_length_m(params.outer_radius * 2.0)}"
            f"×{fmt_length_m(params.length)}")
    if grain.inhibited_ends != "Neither" and grain.type != "endburner":
        text += f"  [inhibited: {grain.inhibited_ends}]"
    return text
