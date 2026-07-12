"""The motor document: MotorPanel adapters + the File-menu controller.

Offscreen-safe: `motor_panel` and `document` pull in Qt but not VTK. Since 5.2
the panel edits a grain LIST, so a multi-grain document round-trips instead of
warning, and an end burner displays instead of raising (whether the chosen
ENGINE can run it is motor.validate()'s call, reported at Start).

The load-bearing claim is unchanged from 5.1: a motor built in the panel,
written to `.rsim` and read back, must restore identically. The adapters are
the only place the diameter/radius and g/kg boundaries are crossed in both
directions, so a factor error there is silent until a user reopens a file and
finds a different motor.
"""

import dataclasses
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6.QtWidgets import QApplication, QMessageBox

from rocket_sim import grain_shapes
from rocket_sim.fileio import rsim
from rocket_sim.gui import document as document_module
from rocket_sim.gui.document import MotorDocument
from rocket_sim.gui.motor_panel import MotorPanel
from rocket_sim.motor import GrainSpec, MotorConfig, default_motor


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def panel(app):
    return MotorPanel()


def _fingerprint(config):
    """Everything a round trip must preserve."""
    return (
        [(g.type, g.properties, g.inhibited_ends) for g in config.grains],
        dataclasses.asdict(config.nozzle),
        dataclasses.asdict(config.rsim),
        config.settings.timestep,
        config.propellant.name,
    )


def _grain(shape, **kwargs):
    cls, _ = __import__("rocket_sim.motor", fromlist=["GRAIN_TYPES"]).GRAIN_TYPES[shape]
    return GrainSpec.from_params(shape, cls(**kwargs))


# -- adapters --------------------------------------------------------------

def test_the_panel_defaults_to_the_three_d_engine(panel):
    config = panel.to_motor_config()
    assert config.rsim.engine == "3d"
    assert len(config.grains) == 1
    assert config.grains[0].type == "bates"


@pytest.mark.parametrize("grains", [
    [_grain("bates", outer_radius=0.036, core_radius=0.011, length=0.110)],
    [_grain("star", outer_radius=0.030, core_radius=0.008, point_radius=0.018,
            star_points=7, fillet_radius=0.001, length=0.100)],
    [_grain("moon", outer_radius=0.030, core_radius=0.010, core_offset=0.006,
            length=0.100)],
    [_grain("conical", outer_radius=0.030, forward_core_radius=0.007,
            aft_core_radius=0.013, length=0.100)],
    # the 0D headline: a stack, mixed shapes, mixed inhibitors
    [dataclasses.replace(_grain("bates", outer_radius=0.030, core_radius=0.010,
                                length=0.100), inhibited_ends="Top"),
     _grain("cgrain", outer_radius=0.030, slot_width=0.008, slot_offset=0.001,
            length=0.080),
     _grain("rodtube", outer_radius=0.030, rod_radius=0.008, core_radius=0.016,
            length=0.090)],
], ids=["bates", "star", "moon", "conical", "stack3-mixed"])
def test_the_panel_survives_a_round_trip_through_rsim(panel, tmp_path, grains):
    """panel -> config -> .rsim -> config -> panel -> config. The grain list
    plus every scalar the adapters convert."""
    base = panel.to_motor_config()
    base.grains = grains
    base.rsim.chamber_diameter = 0.090
    base.rsim.chamber_length = 0.400
    panel.apply_motor_config(base)

    panel.igniter_mass.setValue(4.5)
    panel.div_half_angle.setValue(13.0)
    panel.cstar_eff.setValue(0.95)
    panel.timestep_0d.setValue(0.02)
    panel.propellant_combo.setCurrentText("Nakka - KNDX")
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    before = panel.to_motor_config()
    assert before is not None

    path = tmp_path / "motor.rsim"
    rsim.save(before, path)

    other = MotorPanel()
    assert other.apply_motor_config(rsim.load(path)) == []
    assert _fingerprint(other.to_motor_config()) == _fingerprint(before)


def test_a_multi_grain_document_is_kept_not_warned_about(panel):
    """5.1 warned and showed only the first grain; the grain list ended that."""
    config = default_motor()
    config.grains.append(config.grains[0])
    config.rsim.chamber_length = 0.300
    warnings = panel.apply_motor_config(config)
    assert warnings == []
    assert len(panel.grains()) == 2


def test_an_end_burner_displays_now(panel):
    """5.1 raised (the old single-grain 3D panel had no tab for it). The list
    shows it; running it on the 3D engine is refused by motor.validate at
    Start, not by the editor."""
    config = MotorConfig(grains=[GrainSpec.from_params(
        "endburner", grain_shapes.EndBurnerGrainParams(outer_radius=0.030,
                                                       length=0.100))])
    warnings = panel.apply_motor_config(config)
    assert warnings == []
    assert panel.grains()[0].type == "endburner"
    back = panel.to_motor_config()
    assert back.grains[0].type == "endburner"


def test_the_dxf_polygon_survives_the_round_trip(panel):
    polygon = np.array([[-0.01, -0.01], [0.01, -0.01], [0.01, 0.01], [-0.01, 0.01]])
    config = MotorConfig(grains=[GrainSpec.from_params(
        "dxf", grain_shapes.DxfGrainParams(outer_radius=0.03, length=0.1,
                                           polygon=polygon))])
    assert panel.apply_motor_config(config) == []
    reexported = panel.to_motor_config()
    assert np.allclose(np.asarray(reexported.grains[0].properties["polygon"]), polygon)


def test_chamber_dimensions_round_trip_when_larger_than_the_grain(panel):
    panel.chamber_inner_diameter.setValue(80.0)
    panel.chamber_length.setValue(150.0)
    config = panel.to_motor_config()
    assert config.rsim.vc_extra > 0.0

    other = MotorPanel()
    other.apply_motor_config(config)
    assert other.chamber_inner_diameter.value() == pytest.approx(80.0)
    assert other.chamber_length.value() == pytest.approx(150.0)


def test_an_unset_chamber_hugs_the_stack_and_preserves_vc_extra(panel):
    """A .ric carries no chamber: hug the stack's widest OD and absorb any
    vc_extra as added length, to within the widget's 0.01 mm quantization."""
    config = default_motor()          # chamber_diameter/length default to 0.0
    config.rsim.vc_extra = 5.0e-5
    panel.apply_motor_config(config)
    grain = config.grains[0].to_params()
    assert panel.chamber_inner_diameter.value() == pytest.approx(grain.outer_radius * 2e3)
    assert panel.to_motor_config().rsim.vc_extra == pytest.approx(5.0e-5, rel=1e-3)


def test_a_non_builtin_propellant_is_reported_and_the_combo_is_left_alone(panel):
    config = default_motor()
    config.propellant = dataclasses.replace(config.propellant, name="My Custom KNSB")
    before = panel.propellant_combo.currentText()
    warnings = panel.apply_motor_config(config)
    assert any("not in the library" in w for w in warnings)
    assert panel.propellant_combo.currentText() == before


def test_a_pre_5_1_rsim_without_chamber_fields_still_loads(panel):
    doc = default_motor().to_dict()
    doc["rsim"].pop("chamber_diameter")
    doc["rsim"].pop("chamber_length")
    config = MotorConfig.from_dict(doc)
    assert config.rsim.chamber_diameter == 0.0
    panel.apply_motor_config(config)     # hugs the grain, no exception


# -- MotorDocument controller ----------------------------------------------

@pytest.fixture
def wired(panel, monkeypatch):
    """A document over `panel`, with the file dialogs stubbed."""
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
    panel.igniter_mass.setValue(4.0)
    assert doc.dirty
    assert doc.title().startswith("*")


def test_editing_the_grain_list_marks_the_document_dirty(wired):
    doc, panel, _ = wired
    panel._grains.append(default_motor().grains[0])
    panel._refresh_grain_list()
    panel._mark_modified()
    assert doc.dirty


def test_save_as_then_open_restores_the_motor(wired, tmp_path):
    doc, panel, state = wired
    panel.igniter_mass.setValue(5.5)
    state["save_path"] = str(tmp_path / "m.rsim")

    assert doc.save()                       # no path yet -> routes to save_as
    assert doc.path == state["save_path"]
    assert not doc.dirty
    assert doc.title() == "m.rsim"

    panel.igniter_mass.setValue(1.0)        # diverge, then reopen
    state["open_path"] = state["save_path"]
    assert doc.open()
    assert panel.igniter_mass.value() == pytest.approx(5.5)
    assert not doc.dirty


def test_save_as_appends_the_extension(wired, tmp_path):
    doc, _, state = wired
    state["save_path"] = str(tmp_path / "noext")
    assert doc.save_as()
    assert doc.path.endswith(".rsim")
    assert os.path.exists(doc.path)


def test_importing_a_ric_opens_untitled_in_openmotor_mode(wired, tmp_path):
    """An imported .ric opens with no path (Save writes our .rsim, not a lossy
    re-export) and in the engine that reproduces openMotor -- which the panel
    now SHOWS, engine combo included."""
    doc, panel, state = wired
    from rocket_sim.fileio import ric
    ric.save(panel.to_motor_config(), tmp_path / "m.ric")

    state["open_path"] = str(tmp_path / "m.ric")
    assert doc.import_ric()
    assert doc.path is None                 # untitled
    assert not doc.dirty
    assert panel.engine() == "0d_qs"
    assert panel.to_motor_config().rsim.cstar_eff == 1.0


def test_exporting_a_ric_reports_openmotor_caveats(wired, tmp_path):
    doc, _, state = wired
    state["save_path"] = str(tmp_path / "out.ric")
    assert doc.export_ric()
    assert os.path.exists(state["save_path"])
    assert state["info"]


def test_an_unrunnable_motor_still_opens_with_notes(wired, tmp_path):
    """The user-gate bug: a document saved in an unrunnable state (saving
    does not run motor.validate) was REFUSED on load, so the user's own file
    could never be reopened to fix it. Validation gates Start, not Open.
    (The original unrunnable example -- two grains on 3D -- became legal at
    Step 7.2; an end burner behind another grain is still an error.)"""
    from rocket_sim import grain_shapes
    from rocket_sim.motor import GrainSpec
    doc, panel, state = wired
    panel._grains.append(GrainSpec.from_params(
        "endburner", grain_shapes.EndBurnerGrainParams(
            outer_radius=0.030, length=0.050)))
    panel._refresh_grain_list()
    panel.chamber_length.setValue(220.0)
    state["save_path"] = str(tmp_path / "unrunnable.rsim")
    assert doc.save()

    fresh_panel = MotorPanel()
    fresh = MotorDocument(fresh_panel, None)
    state["open_path"] = state["save_path"]
    assert fresh.open()                              # loads, does not refuse
    assert len(fresh_panel.grains()) == 2
    # ... and the problems arrived as a note naming the constraint.
    assert state["info"]
    note_text = " ".join(str(arg) for call in state["info"] for arg in call)
    assert "forward-most" in note_text


def test_new_offers_to_save_and_can_be_cancelled(wired):
    doc, panel, state = wired
    panel.igniter_mass.setValue(7.0)
    assert doc.dirty

    state["question"] = QMessageBox.Cancel
    assert not doc.new()
    assert doc.dirty
    assert panel.igniter_mass.value() == pytest.approx(7.0)

    state["question"] = QMessageBox.Discard
    assert doc.new()
    assert not doc.dirty
    assert panel.igniter_mass.value() == pytest.approx(3.0)   # default_motor
