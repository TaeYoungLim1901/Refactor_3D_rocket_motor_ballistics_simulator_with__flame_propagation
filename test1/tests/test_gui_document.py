"""The motor document: ParamPanel adapters + the File-menu controller (Step 5.1).

Offscreen-safe: `param_panel` and `document` pull in Qt but not VTK, so this
runs under QT_QPA_PLATFORM=offscreen. `main_window` (which owns the menu bar)
imports viz_panel and cannot -- its menu is thin wiring over MotorDocument, and
MotorDocument is what is exercised here, with the file dialogs monkeypatched.

The load-bearing claim is the round trip: a motor built in the panel, written to
`.rsim` and read back, must restore every widget to the same value. The adapters
are the only place the diameter/radius and g/kg boundaries are crossed in both
directions, so a sign or factor error there is silent until a user reopens a
saved file and finds a different motor.
"""

import dataclasses
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6.QtWidgets import QApplication, QMessageBox

from rocket_sim.fileio import rsim
from rocket_sim.gui import document as document_module
from rocket_sim.gui.document import MotorDocument
from rocket_sim.gui.param_panel import ParamPanel
from rocket_sim.motor import GrainSpec, MotorConfig, default_motor
from rocket_sim import grain_shapes


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def panel(app):
    return ParamPanel()


def _fingerprint(config):
    """Everything a round trip must preserve, order-independent."""
    return (
        [(g.type, g.properties) for g in config.grains],
        dataclasses.asdict(config.nozzle),
        dataclasses.asdict(config.rsim),
        config.propellant.name,
    )


# -- adapters --------------------------------------------------------------

def test_the_panel_reports_the_three_d_engine(panel):
    config = panel.to_motor_config()
    assert config.rsim.engine == "3d"
    assert len(config.grains) == 1
    assert config.grains[0].type == "bates"


@pytest.mark.parametrize("setup", [
    lambda p: None,                                              # bates default
    lambda p: (p.shape_combo.setCurrentText("star"),
               p.star_points.setValue(7),
               p.star_fillet_radius.setValue(2.0)),
    lambda p: (p.shape_combo.setCurrentText("moon"),
               p.moon_core_offset.setValue(6.0)),
    lambda p: (p.shape_combo.setCurrentText("conical"),
               p.conical_fwd_diameter.setValue(14.0),
               p.conical_aft_diameter.setValue(26.0)),
    lambda p: (p.shape_combo.setCurrentText("cgrain"),           # a mask shape
               p.cgrain_slot_width.setValue(10.0)),
    lambda p: (p.shape_combo.setCurrentText("rodtube"),
               p.rod_diameter.setValue(18.0)),
])
def test_the_panel_survives_a_round_trip_through_rsim(panel, app, tmp_path, setup):
    """panel -> config -> .rsim -> config -> panel -> config, comparing the two
    configs. Exercises one shape per parameter set, plus every scalar the
    adapters convert."""
    setup(panel)
    panel.outer_diameter.setValue(72.0)
    panel.length.setValue(110.0)
    panel.chamber_inner_diameter.setValue(90.0)
    panel.chamber_length.setValue(130.0)
    panel.igniter_mass.setValue(4.5)
    panel.div_half_angle.setValue(13.0)
    panel.cstar_eff.setValue(0.95)
    panel.propellant_combo.setCurrentText("Nakka - KNDX")
    before = panel.to_motor_config()

    path = tmp_path / "motor.rsim"
    rsim.save(before, path)

    other = ParamPanel()
    assert other.apply_motor_config(rsim.load(path)) == []
    assert _fingerprint(other.to_motor_config()) == _fingerprint(before)


def test_the_dxf_polygon_survives_the_round_trip(panel, app, tmp_path):
    """The one grain whose parameter is an array, not a scalar: apply must put
    the polygon back on the panel so a re-export carries it."""
    polygon = np.array([[-0.01, -0.01], [0.01, -0.01], [0.01, 0.01], [-0.01, 0.01]])
    config = MotorConfig(grains=[GrainSpec.from_params(
        "dxf", grain_shapes.DxfGrainParams(outer_radius=0.03, length=0.1,
                                           polygon=polygon))])
    warnings = panel.apply_motor_config(config)
    assert warnings == []
    reexported = panel.to_motor_config()
    assert np.allclose(np.asarray(reexported.grains[0].properties["polygon"]), polygon)


def test_chamber_dimensions_round_trip_when_larger_than_the_grain(panel):
    panel.outer_diameter.setValue(60.0)
    panel.length.setValue(100.0)
    panel.chamber_inner_diameter.setValue(80.0)
    panel.chamber_length.setValue(150.0)
    config = panel.to_motor_config()
    assert config.rsim.vc_extra > 0.0

    other = ParamPanel()
    other.apply_motor_config(config)
    assert other.chamber_inner_diameter.value() == pytest.approx(80.0)
    assert other.chamber_length.value() == pytest.approx(150.0)


def test_an_unset_chamber_hugs_the_grain_and_preserves_vc_extra(panel):
    """A .ric carries no chamber, so chamber_diameter/length are 0. apply must
    still land on a valid chamber (>= the grain) and give back the vc_extra."""
    config = default_motor()          # chamber_diameter/length default to 0.0
    config.rsim.vc_extra = 5.0e-5
    panel.apply_motor_config(config)
    grain = config.grains[0].to_params()
    assert panel.chamber_inner_diameter.value() == pytest.approx(grain.outer_radius * 2e3)
    # The extra volume came back as added length at the grain OD -- to within
    # the chamber-length widget's 0.01 mm quantization (~2e-4 on this vc_extra).
    assert panel.to_motor_config().rsim.vc_extra == pytest.approx(5.0e-5, rel=1e-3)


# -- adapter edge cases ----------------------------------------------------

def test_extra_grains_are_reported_not_dropped_silently(panel):
    config = default_motor()
    config.grains.append(config.grains[0])
    warnings = panel.apply_motor_config(config)
    assert any("grains" in w for w in warnings)


def test_a_grain_the_three_d_view_cannot_show_raises(panel):
    config = MotorConfig(grains=[GrainSpec.from_params(
        "endburner", grain_shapes.EndBurnerGrainParams(outer_radius=0.03, length=0.1))])
    with pytest.raises(ValueError, match="endburner"):
        panel.apply_motor_config(config)


def test_a_non_builtin_propellant_is_reported_and_the_combo_is_left_alone(panel):
    config = default_motor()
    config.propellant = dataclasses.replace(config.propellant, name="My Custom KNSB")
    before = panel.propellant_combo.currentText()
    warnings = panel.apply_motor_config(config)
    assert any("not built in" in w for w in warnings)
    assert panel.propellant_combo.currentText() == before


def test_a_pre_5_1_rsim_without_chamber_fields_still_loads(panel, tmp_path):
    """chamber_diameter/length were added in 5.1; older documents omit them and
    must fall back to the dataclass defaults, not raise."""
    doc = default_motor().to_dict()
    doc["rsim"].pop("chamber_diameter")
    doc["rsim"].pop("chamber_length")
    config = MotorConfig.from_dict(doc)
    assert config.rsim.chamber_diameter == 0.0
    panel.apply_motor_config(config)     # hugs the grain, no exception


# -- MotorDocument controller ----------------------------------------------

@pytest.fixture
def wired(panel, monkeypatch):
    """A document over `panel`, with the file dialogs stubbed. `answers` lets a
    test script the discard prompt."""
    doc = MotorDocument(panel, None)
    state = {"save_path": None, "open_path": None,
             "question": QMessageBox.Discard, "info": []}

    monkeypatch.setattr(document_module.QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (state["save_path"] or "", "")))
    monkeypatch.setattr(document_module.QFileDialog, "getOpenFileName",
                        staticmethod(lambda *a, **k: (state["open_path"] or "", "")))
    monkeypatch.setattr(document_module.QMessageBox, "question",
                        staticmethod(lambda *a, **k: state["question"]))
    monkeypatch.setattr(document_module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: None))
    monkeypatch.setattr(document_module.QMessageBox, "information",
                        staticmethod(lambda *a, **k: state["info"].append(a)))
    return doc, panel, state


def test_a_fresh_document_is_untitled_and_clean(wired):
    doc, _, _ = wired
    assert doc.path is None
    assert not doc.dirty
    assert doc.title() == "Untitled"


def test_editing_a_widget_marks_the_document_dirty(wired):
    doc, panel, _ = wired
    panel.length.setValue(105.0)
    assert doc.dirty
    assert doc.title().startswith("*")


def test_save_as_then_open_restores_the_motor(wired, tmp_path):
    doc, panel, state = wired
    panel.length.setValue(88.0)
    state["save_path"] = str(tmp_path / "m.rsim")

    assert doc.save()                       # no path yet -> routes to save_as
    assert doc.path == state["save_path"]
    assert not doc.dirty                     # saving clears dirty
    assert doc.title() == "m.rsim"

    panel.length.setValue(40.0)             # diverge, then reopen
    state["open_path"] = state["save_path"]
    assert doc.open()
    assert panel.length.value() == pytest.approx(88.0)
    assert not doc.dirty


def test_save_as_appends_the_extension(wired, tmp_path):
    doc, _, state = wired
    state["save_path"] = str(tmp_path / "noext")
    assert doc.save_as()
    assert doc.path.endswith(".rsim")
    assert os.path.exists(doc.path)


def test_importing_a_ric_opens_untitled_in_openmotor_mode(wired, tmp_path):
    """An imported .ric is a foreign motor: it opens with no path (Save writes
    our .rsim, not a lossy re-export) and in the engine that reproduces
    openMotor."""
    doc, panel, state = wired
    from rocket_sim.fileio import ric
    ric.save(panel.to_motor_config(), tmp_path / "m.ric")

    state["open_path"] = str(tmp_path / "m.ric")
    assert doc.import_ric()
    assert doc.path is None                 # untitled
    assert not doc.dirty
    assert panel.to_motor_config().rsim.engine == "3d"   # the panel is always 3D


def test_exporting_a_ric_reports_openmotor_caveats(wired, tmp_path):
    doc, _, state = wired
    state["save_path"] = str(tmp_path / "out.ric")
    assert doc.export_ric()
    assert os.path.exists(state["save_path"])
    # ric.to_dict always appends the "no .ric field for engine/igniter/..." note.
    assert state["info"]


def test_new_offers_to_save_and_can_be_cancelled(wired):
    doc, panel, state = wired
    panel.length.setValue(77.0)
    assert doc.dirty

    state["question"] = QMessageBox.Cancel
    assert not doc.new()                     # cancelled -> nothing happens
    assert doc.dirty
    assert panel.length.value() == pytest.approx(77.0)

    state["question"] = QMessageBox.Discard
    assert doc.new()
    assert not doc.dirty
    assert panel.length.value() == pytest.approx(100.0)   # default_motor
