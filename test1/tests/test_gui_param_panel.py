"""Offscreen checks for the propellant/erosive controls.

param_panel pulls in Qt and matplotlib but not VTK, so it is safe offscreen
(importing main_window is not -- see gui/CLAUDE.md).

Two things here are documented footguns: a config widget that is not passed to
`_watch` never marks the panel dirty, so Start silently reuses the old
configuration; and `_watch` connects `valueChanged`, which a QCheckBox does
not have.
"""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from rocket_sim.gui.param_panel import _GRAIN_VALIDATORS, ParamPanel
from rocket_sim.motor import GRAIN_TYPES, ZERO_D_ONLY_SHAPES
from rocket_sim.propellant import BUILTIN_PROPELLANTS, DEFAULT_PROPELLANT_NAME


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def panel(app):
    return ParamPanel()


def test_the_gui_validates_every_shape_the_document_knows(panel):
    """A shape offered in the combo but missing from _GRAIN_VALIDATORS accepts
    impossible geometry silently -- BATES did exactly that.

    This GUI drives the 3D solver, so it offers every shape except the ones
    only the 0D engine can build (an end burner has no port to extrude).
    """
    offered = {panel.shape_combo.itemText(i)
               for i in range(panel.shape_combo.count())}
    assert offered == set(GRAIN_TYPES) - ZERO_D_ONLY_SHAPES
    for shape in offered:
        _, validator = GRAIN_TYPES[shape]
        assert _GRAIN_VALIDATORS[shape] is validator, shape


def test_every_builtin_propellant_is_offered(panel):
    offered = {panel.propellant_combo.itemText(i)
               for i in range(panel.propellant_combo.count())}
    assert offered == set(BUILTIN_PROPELLANTS)
    assert panel.propellant_combo.currentText() == DEFAULT_PROPELLANT_NAME


def test_defaults_reach_the_worker_config(panel):
    cfg = panel.get_config()
    assert cfg["propellant"].name == DEFAULT_PROPELLANT_NAME
    assert cfg["erosive_enabled"] is False


def test_erosive_checkbox_marks_the_panel_dirty(panel):
    """_watch handles QComboBox and valueChanged; a QCheckBox has neither."""
    panel.clear_modified()
    panel.erosive_check.setChecked(True)
    assert panel.is_modified()
    assert panel.get_config()["erosive_enabled"] is True


def test_propellant_combo_marks_the_panel_dirty(panel):
    panel.clear_modified()
    panel.propellant_combo.setCurrentText("Nakka - KNDX")
    assert panel.is_modified()
    assert panel.get_config()["propellant"].name == "Nakka - KNDX"


def test_summary_tracks_the_selection(panel):
    panel.propellant_combo.setCurrentText("Nakka - KNSU")
    text = panel.propellant_summary.text()
    assert "1800" in text and "1 tab" in text
    panel.propellant_combo.setCurrentText("Nakka - KNSB")
    text = panel.propellant_summary.text()
    # 885.1 back when R_UNIVERSAL was the incorrect 8314.0.
    assert "1750" in text and "5 tabs" in text and "885.2" in text
