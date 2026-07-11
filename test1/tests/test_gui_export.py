"""Export dialogs (Step 5.5), offscreen: they collect choices, nothing else.

The writers they feed are covered headlessly in test_fileio_export.py; the
GUI arming/reset wiring in test_gui_main_window.py.
"""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from rocket_sim.gui.export_dialogs import CsvExportDialog, EngExportDialog


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


_CHANNELS = {
    "time": [0.0, 0.1],
    "pressure": [1.0e5, 2.0e6],
    "mass": [[0.5, 0.4], [0.4, 0.3]],
}


def test_csv_dialog_defaults_to_everything(app):
    dialog = CsvExportDialog(_CHANNELS)
    include, grains = dialog.selection()
    assert include == ["pressure", "mass"]     # time is implicit, not offered
    assert grains == [0, 1]


def test_csv_dialog_selection_follows_the_checkboxes(app):
    dialog = CsvExportDialog(_CHANNELS)
    dialog._channel_checks["pressure"].setChecked(False)
    dialog._grain_checks[0].setChecked(False)
    include, grains = dialog.selection()
    assert include == ["mass"]
    assert grains == [1]


def test_csv_dialog_offers_no_grain_boxes_for_single_grain_tables(app):
    dialog = CsvExportDialog({"time": [0.0], "force": [1.0],
                              "web": [[0.01]]})
    include, grains = dialog.selection()
    assert include == ["force", "web"]
    assert grains is None                      # nothing to deselect


def test_eng_dialog_values_are_si(app):
    dialog = EngExportDialog("J450", 75.0, 420.0)
    dialog.hardware_mass_spin.setValue(1.5)
    dialog.append_check.setChecked(True)
    values = dialog.values()
    assert values["name"] == "J450"
    assert values["manufacturer"] == "rocket_sim"
    assert values["diameter_m"] == pytest.approx(0.075)
    assert values["length_m"] == pytest.approx(0.420)
    assert values["hardware_mass_kg"] == pytest.approx(1.5)
    assert values["append"] is True


def test_eng_dialog_blank_name_falls_back(app):
    dialog = EngExportDialog("", 10.0, 20.0)
    assert dialog.values()["name"] == "N/A"
