"""The motor panel and grain form (Step 5.2), offscreen.

grain_forms/motor_panel pull in Qt and matplotlib but not VTK, so they are safe
under QT_QPA_PLATFORM=offscreen (importing viz_panel is not -- and since 5.2
main_window defers that import behind the 3D checkbox, see
test_gui_main_window.py).

Two contracts pinned here survived from the old single-grain panel because
violating either was a real bug once:

  * every shape the document knows must be offered AND validated -- a shape in
    the combo without a validator accepted impossible geometry silently;
  * every config widget must feed the dirty flag, or Start silently reuses the
    old configuration (and the QCheckBox has no valueChanged signal).
"""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6.QtWidgets import QApplication

from rocket_sim import grain_shapes
from rocket_sim.gui.grain_forms import SHAPE_ORDER, GrainForm, grain_summary
from rocket_sim.gui.motor_panel import MotorPanel
from rocket_sim.motor import GRAIN_TYPES, GrainSpec, default_motor
from rocket_sim.propellant import BUILTIN_PROPELLANTS, DEFAULT_PROPELLANT_NAME


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def form(app):
    return GrainForm()


@pytest.fixture
def panel(app):
    return MotorPanel()


# -- grain form ---------------------------------------------------------------

def test_every_document_shape_is_offered(form):
    """Since 5.2 that includes the end burner: the 0D engines simulate it, and
    whether the MOTOR can run is motor.validate()'s call, not the form's."""
    offered = {form.shape_combo.itemText(i)
               for i in range(form.shape_combo.count())}
    assert offered == set(GRAIN_TYPES)
    assert set(SHAPE_ORDER) == set(GRAIN_TYPES)


_SPECS = [
    GrainSpec.from_params("bates", grain_shapes.BatesGrainParams(
        0.036, 0.011, 0.120), "Top"),
    GrainSpec.from_params("star", grain_shapes.StarGrainParams(
        outer_radius=0.030, core_radius=0.008, point_radius=0.018,
        star_points=7, fillet_radius=0.001, length=0.100)),
    GrainSpec.from_params("finocyl", grain_shapes.FinocylGrainParams(
        outer_radius=0.030, core_radius=0.010, fin_count=5, fin_width=0.004,
        fin_length=0.009, length=0.100), "Both"),
    GrainSpec.from_params("moon", grain_shapes.MoonGrainParams(
        0.030, 0.010, 0.004, 0.100)),
    GrainSpec.from_params("xcore", grain_shapes.XCoreGrainParams(
        outer_radius=0.030, slot_width=0.008, slot_length=0.040, length=0.100)),
    GrainSpec.from_params("cgrain", grain_shapes.CGrainParams(
        outer_radius=0.030, slot_width=0.008, slot_offset=0.002, length=0.100)),
    GrainSpec.from_params("dgrain", grain_shapes.DGrainParams(
        outer_radius=0.030, slot_offset=0.015, length=0.100)),
    GrainSpec.from_params("rodtube", grain_shapes.RodTubeGrainParams(
        outer_radius=0.030, rod_radius=0.008, core_radius=0.016, length=0.100),
        "Bottom"),
    GrainSpec.from_params("conical", grain_shapes.ConicalGrainParams(
        outer_radius=0.030, forward_core_radius=0.008, aft_core_radius=0.014,
        length=0.100)),
    GrainSpec.from_params("endburner", grain_shapes.EndBurnerGrainParams(
        0.030, 0.100)),
]


@pytest.mark.parametrize("spec", _SPECS, ids=lambda s: s.type)
def test_set_grain_then_grain_round_trips(form, spec):
    """The form's two adapters are hand-written inverses; a factor-of-two slip
    on any diameter field shows up here as a changed GrainSpec. Values are
    compared to 1e-9 relative, not bitwise: the m <-> mm widget conversion
    costs an ulp (0.009 -> 9.0 -> 9.000000000000001e-3), which no motor cares
    about and which a halving error still exceeds by six orders."""
    form.set_grain(spec)
    back = form.grain()
    assert back.type == spec.type
    assert back.inhibited_ends == spec.inhibited_ends
    assert set(back.properties) == set(spec.properties)
    for key, value in spec.properties.items():
        assert back.properties[key] == pytest.approx(value, rel=1e-9), key


def test_the_dxf_polygon_round_trips(form):
    polygon = [[-0.01, -0.01], [0.01, -0.01], [0.01, 0.01], [-0.01, 0.01]]
    spec = GrainSpec.from_params("dxf", grain_shapes.DxfGrainParams(
        outer_radius=0.030, length=0.100, polygon=np.array(polygon)))
    form.set_grain(spec)
    back = form.grain()
    assert back.type == "dxf"
    assert np.allclose(np.asarray(back.properties["polygon"]), polygon)


def test_invalid_geometry_raises_with_a_message(form):
    form.set_grain(_SPECS[0])
    form.core_diameter.setValue(80.0)          # core wider than the 72 mm OD
    with pytest.raises(ValueError):
        form.grain()


def test_a_dxf_grain_without_a_polygon_refuses(form):
    form.shape_combo.setCurrentText("dxf")
    with pytest.raises(ValueError, match="DXF"):
        form.grain()


def test_an_endburner_never_carries_inhibited_ends(form):
    """openMotor's EndBurningGrain has no inhibitedEnds property; ric.py
    neither writes nor reads one. The combo is disabled and the spec pinned."""
    form.set_grain(_SPECS[0])                   # bates, inhibited "Top"
    form.shape_combo.setCurrentText("endburner")
    assert not form.inhibited_combo.isEnabled()
    assert form.grain().inhibited_ends == "Neither"


# -- motor panel: grain list ----------------------------------------------------

def test_the_panel_starts_with_the_default_motor(panel):
    grains = panel.grains()
    assert len(grains) == 1
    assert grains[0].type == "bates"
    assert panel.grain_list.count() == 1
    assert "bates" in panel.grain_list.item(0).text()


def test_list_mutations_mark_the_panel_dirty_and_reorder(panel):
    second = GrainSpec.from_params("moon", grain_shapes.MoonGrainParams(
        0.030, 0.010, 0.004, 0.080))
    panel._grains.append(second)
    panel._refresh_grain_list()
    panel.clear_modified()

    panel.grain_list.setCurrentRow(1)
    panel._move_grain(-1)
    assert panel.is_modified()
    assert [g.type for g in panel.grains()] == ["moon", "bates"]
    assert panel.grain_list.currentRow() == 0

    panel._remove_grain()
    assert [g.type for g in panel.grains()] == ["bates"]


def test_grain_summary_reads_like_a_drawing_callout():
    grain = default_motor().grains[0]
    assert grain_summary(grain) == "bates  Ø60.00 mm×100.00 mm"


# -- motor panel: engine handling ------------------------------------------------

def test_the_default_engine_is_the_three_d_solver(panel):
    assert panel.engine() == "3d"
    assert panel.voxel_size.isEnabled()
    assert not panel.timestep_0d.isEnabled()


def test_engine_choice_gates_the_widgets(panel):
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    assert not panel.voxel_size.isEnabled()
    assert not panel.erosive_check.isEnabled()
    assert panel.timestep_0d.isEnabled()
    # the quasi-steady closure has no chamber state for an igniter to pressurize
    assert not panel.igniter_mass.isEnabled()

    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_ode"))
    assert panel.igniter_mass.isEnabled()

    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("3d"))
    assert panel.voxel_size.isEnabled()


def test_engine_choice_survives_the_config_round_trip(panel):
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_ode"))
    config = panel.to_motor_config()
    assert config.rsim.engine == "0d_ode"

    other = MotorPanel()
    other.apply_motor_config(config)
    assert other.engine() == "0d_ode"


# -- motor panel: config assembly -------------------------------------------------

def test_every_builtin_propellant_is_offered(app, monkeypatch):
    """Isolated from the REAL user library (this machine has one since the
    5.4 gate): with no user entries the combo is exactly the built-ins."""
    from rocket_sim.gui import motor_panel as panel_module
    monkeypatch.setattr(panel_module, "load_user_propellants", lambda: [])
    isolated = MotorPanel()
    offered = {isolated.propellant_combo.itemText(i)
               for i in range(isolated.propellant_combo.count())}
    assert offered == set(BUILTIN_PROPELLANTS)
    assert isolated.propellant_combo.currentText() == DEFAULT_PROPELLANT_NAME


def test_a_multi_grain_stack_reaches_the_config(panel):
    panel._grains.append(GrainSpec.from_params(
        "bates", grain_shapes.BatesGrainParams(0.030, 0.010, 0.100)))
    panel._refresh_grain_list()
    panel.chamber_length.setValue(200.0)        # must enclose both grains
    config = panel.to_motor_config()
    assert len(config.grains) == 2
    # vc_extra: the chamber bore minus BOTH grain envelopes.
    assert config.rsim.vc_extra == pytest.approx(0.0, abs=1e-12)


def test_a_chamber_shorter_than_the_stack_is_refused(panel, monkeypatch):
    shown = []
    from rocket_sim.gui import motor_panel as module
    monkeypatch.setattr(module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: shown.append(a)))
    panel._grains.append(GrainSpec.from_params(
        "bates", grain_shapes.BatesGrainParams(0.030, 0.010, 0.100)))
    panel._refresh_grain_list()                 # chamber still 100 mm long
    assert panel.to_motor_config() is None
    assert shown


def test_every_shape_draws_a_cross_section_preview(app):
    """The 2D preview (user request): what you selected or uploaded, before any
    simulation. It must handle every shape, endburner included, without a
    simulation run or a crash -- it feeds both the GrainForm live preview and
    the panel's selected-grain sketch."""
    from matplotlib.figure import Figure

    from rocket_sim.gui.grain_forms import draw_grain_cross_section
    ax = Figure().add_subplot(111)
    for spec in _SPECS:
        draw_grain_cross_section(ax, spec)
        assert ax.get_xlim()[1] > 0.0              # scaled to the OD


def test_the_panel_preview_tracks_the_selected_grain(panel):
    panel._grains.append(GrainSpec.from_params("moon", grain_shapes.MoonGrainParams(
        0.030, 0.010, 0.004, 0.080)))
    panel._refresh_grain_list()
    panel.grain_list.setCurrentRow(1)              # must not raise
    panel.grain_list.setCurrentRow(0)


def test_component_dialogs_wrap_the_panels_own_widgets(panel):
    """The component forms moved into dialogs but their widgets ARE the panel
    state -- the same objects the adapters read and _watch watches. If a dialog
    ever gets private copies, edits stop reaching to_motor_config."""
    dialog = panel._component_dialogs["Nozzle"]
    assert panel.throat_diameter in dialog.findChildren(type(panel.throat_diameter))
    panel.throat_diameter.setValue(7.0)
    assert panel.to_motor_config().nozzle.throat_diameter == pytest.approx(7.0e-3)


def test_component_summaries_follow_the_widgets(panel):
    panel.throat_diameter.setValue(8.5)
    texts = [panel.component_list.item(i).text()
             for i in range(panel.component_list.count())]
    assert any("8.50" in t for t in texts)
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_ode"))
    texts = [panel.component_list.item(i).text()
             for i in range(panel.component_list.count())]
    assert any("0d_ode" in t for t in texts)


def test_widgets_mark_the_panel_dirty(panel):
    """QCheckBox has no valueChanged and QComboBox needs currentIndexChanged --
    the _watch branches, pinned since a missed branch shipped once."""
    panel.clear_modified()
    panel.erosive_check.setChecked(True)
    assert panel.is_modified()
    panel.clear_modified()
    panel.propellant_combo.setCurrentText("Nakka - KNDX")
    assert panel.is_modified()
    panel.clear_modified()
    panel.timestep_0d.setValue(0.02)
    assert panel.is_modified()


def test_hardware_inputs_round_trip_and_mark_dirty(panel):
    """Step 6.3: the six hardware inputs live in the document (RsimExtras)
    and are watched like every other widget."""
    panel.clear_modified()
    panel.case_wall.setValue(2.0)
    assert panel.is_modified()
    panel.case_material_combo.setCurrentText("4130 steel (normalized)")
    panel.meop_margin_pct.setValue(15.0)
    panel.safety_factor.setValue(2.0)
    panel.liner_thickness.setValue(1.5)
    panel.casting_tube_thickness.setValue(1.0)

    config = panel.to_motor_config()
    rsim = config.rsim
    assert rsim.case_material == "4130 steel (normalized)"
    assert rsim.case_wall == pytest.approx(2.0e-3)
    assert rsim.meop_margin == pytest.approx(0.15)
    assert rsim.safety_factor == pytest.approx(2.0)
    assert rsim.liner_thickness == pytest.approx(1.5e-3)
    assert rsim.casting_tube_thickness == pytest.approx(1.0e-3)

    other = MotorPanel()
    other.apply_motor_config(config)
    assert other.case_material_combo.currentText() == "4130 steel (normalized)"
    assert other.case_wall.value() == pytest.approx(2.0, rel=1e-9)
    assert other.liner_thickness.value() == pytest.approx(1.5, rel=1e-9)


def test_apply_bore_resizes_every_grain_atomically(panel, monkeypatch):
    """The liner -> grain OD action is explicit and atomic: all grains take
    bore - 2(liner+tube), and an OD that would invalidate ANY grain changes
    NOTHING."""
    from rocket_sim.gui import motor_panel as panel_module
    monkeypatch.setattr(panel_module.QMessageBox, "information",
                        staticmethod(lambda *a, **k: None))
    warnings = []
    monkeypatch.setattr(panel_module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: warnings.append(a[2])))

    panel._grains.append(GrainSpec.from_params("bates",
        grain_shapes.BatesGrainParams(0.030, 0.008, 0.050)))
    panel._refresh_grain_list()
    panel.liner_thickness.setValue(2.0)
    panel.casting_tube_thickness.setValue(1.0)      # 60 - 2*3 = 54 mm OD
    panel.clear_modified()
    panel._apply_hardware_bore()
    assert not warnings
    assert all(g.to_params().outer_radius == pytest.approx(0.027, rel=1e-9)
               for g in panel._grains)
    assert panel.is_modified()

    # a liner so thick the bore closes below a core: atomic refusal
    before = [g.to_params().outer_radius for g in panel._grains]
    panel.liner_thickness.setValue(23.0)            # 60 - 2*24 = 12 mm OD < core 20
    panel._apply_hardware_bore()
    assert warnings
    assert [g.to_params().outer_radius for g in panel._grains] == before


def test_grain_temperature_round_trips_in_kelvin(panel):
    """Step 6.2: the widget shows Celsius, the document stores Kelvin, and
    the conversion happens exactly once in each adapter."""
    panel.clear_modified()
    panel.grain_temp_c.setValue(50.0)
    assert panel.is_modified()                    # watched like any widget
    config = panel.to_motor_config()
    assert config.rsim.grain_temp == pytest.approx(323.15, rel=1e-12)

    other = MotorPanel()
    other.apply_motor_config(config)
    assert other.grain_temp_c.value() == pytest.approx(50.0, rel=1e-9)
