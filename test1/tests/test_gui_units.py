"""Units, preferences, and the propellant library (Step 5.4), offscreen.

The invariant everything here defends: STORED VALUES ARE SI (or millimeters in
a LengthSpin) AND NEVER MOVE WHEN THE UNIT DOES. A unit switch may only change
what is rendered. If a switch ever touches a stored value, every saved motor
opens slightly wrong the next time the user prefers inches.
"""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from rocket_sim.fileio.propellants import (
    load_user_propellants, save_user_propellants)
from rocket_sim.gui import units
from rocket_sim.gui.units import LengthSpin, UnitPreferences
from rocket_sim.propellant import BUILTIN_PROPELLANTS, Propellant, PropellantTab


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def mm_prefs():
    """Every test leaves the module singleton back at millimeters."""
    yield units.preferences
    units.preferences.set_units({"length": "mm", "pressure": "MPa",
                                 "force": "N", "mass": "g"})


# -- conversions -----------------------------------------------------------------

def test_the_psi_factor_is_openmotors():
    """SimSettings prices 1500 psi as 1500*6895; a psi read off our stats must
    equal one read off openMotor, so the display factor is the same 6895."""
    prefs = UnitPreferences()
    prefs.set_units({"pressure": "psi"})
    assert prefs.from_si("pressure", 6895.0) == pytest.approx(1.0)
    assert prefs.from_si("pressure", 1500.0 * 6895.0) == pytest.approx(1500.0)


def test_round_trip_through_every_unit_is_exact_enough():
    prefs = UnitPreferences()
    for quantity, table in units.QUANTITIES.items():
        for unit in table:
            prefs.set_units({quantity: unit})
            si = 123.456
            assert prefs.from_si(quantity, si) * table[unit] == pytest.approx(
                si, rel=1e-12)


def test_preferences_persist_and_reject_garbage(tmp_path):
    path = tmp_path / "prefs.yaml"
    prefs = UnitPreferences()
    prefs.set_units({"length": "in", "pressure": "psi"})
    prefs.save(path)

    fresh = UnitPreferences()
    fresh.load(path)
    assert fresh.unit("length") == "in"
    assert fresh.unit("pressure") == "psi"
    assert fresh.unit("force") == "N"          # untouched default

    # a hand-edited file with nonsense keeps defaults instead of raising
    path.write_text("length: cubits\npressure: 7\n", encoding="utf-8")
    hardened = UnitPreferences()
    hardened.load(path)
    assert hardened.unit("length") == "mm"


# -- LengthSpin --------------------------------------------------------------------

def test_a_length_spin_stores_millimeters_whatever_it_displays(app, mm_prefs):
    spin = LengthSpin(1.0, 400.0, 60.0)
    assert spin.value() == pytest.approx(60.0)
    assert spin.text().endswith("mm")

    mm_prefs.set_units({"length": "in"})
    # the STORED value did not move; only the rendering did
    assert spin.value() == pytest.approx(60.0)
    assert spin.text().endswith("in")
    assert spin.textFromValue(spin.value()) == "2.362"      # 60 mm in inches

    # typing display units stores millimeters
    assert spin.valueFromText("1.000 in") == pytest.approx(25.4)


def test_a_unit_switch_round_trip_is_bit_exact(app, mm_prefs):
    spin = LengthSpin(1.0, 400.0, 37.5)
    before = spin.value()
    mm_prefs.set_units({"length": "in"})
    mm_prefs.set_units({"length": "m"})
    mm_prefs.set_units({"length": "mm"})
    assert spin.value() == before               # exactly; no conversion touched it


def test_grain_summary_follows_the_length_unit(app, mm_prefs):
    from rocket_sim.gui.grain_forms import grain_summary
    from rocket_sim.motor import default_motor
    grain = default_motor().grains[0]
    assert "mm" in grain_summary(grain)
    mm_prefs.set_units({"length": "in"})
    text = grain_summary(grain)
    assert "in" in text and "2.362" in text     # 60 mm OD


# -- propellant library ---------------------------------------------------------------

def _custom(name="My KNSB"):
    return Propellant(name=name, density=1777.0, tabs=(
        PropellantTab(0.0, 15.0e6, 1.1e-5, 0.31, 1.13, 1600.0, 41.0),))


def test_the_user_library_round_trips(tmp_path):
    path = tmp_path / "propellants.yaml"
    save_user_propellants([_custom()], path)
    loaded = load_user_propellants(path)
    assert loaded == [_custom()]


def test_a_missing_library_is_empty_and_a_broken_one_names_itself(tmp_path):
    assert load_user_propellants(tmp_path / "nope.yaml") == []
    bad = tmp_path / "bad.yaml"
    bad.write_text("data: {not: [a, library", encoding="utf-8")
    with pytest.raises(ValueError, match="bad.yaml"):
        load_user_propellants(bad)


def test_the_editor_saves_and_deletes_through_the_library(app, tmp_path, monkeypatch):
    """The editor's Save writes the whole user library; built-ins are neither
    editable nor deletable."""
    from rocket_sim.fileio import propellants as propellant_io
    from rocket_sim.gui import propellant_editor as editor_module
    path = tmp_path / "propellants.yaml"
    monkeypatch.setattr(propellant_io, "library_path", lambda: path)

    editor = editor_module.PropellantEditor([_custom()])
    # select the user propellant by its plain name
    matches = editor.listing.findItems("My KNSB", __import__(
        "PySide6.QtCore", fromlist=["Qt"]).Qt.MatchFlag.MatchExactly)
    editor.listing.setCurrentItem(matches[0])
    assert editor.name_edit.isEnabled()

    editor.name_edit.setText("My KNSB v2")
    editor._save_current()
    saved = load_user_propellants(path)
    assert [p.name for p in saved] == ["My KNSB v2"]        # rename retired the old
    assert editor.library_changed

    # built-ins are read-only
    first_builtin = sorted(BUILTIN_PROPELLANTS)[0]
    matches = editor.listing.findItems(f"{first_builtin}  (built-in)", __import__(
        "PySide6.QtCore", fromlist=["Qt"]).Qt.MatchFlag.MatchExactly)
    editor.listing.setCurrentItem(matches[0])
    assert not editor.name_edit.isEnabled()
    assert not editor.delete_button.isEnabled()


def test_a_builtin_name_cannot_be_shadowed(app):
    from rocket_sim.gui.propellant_editor import PropellantEditor
    editor = PropellantEditor([_custom()])
    matches = editor.listing.findItems("My KNSB", __import__(
        "PySide6.QtCore", fromlist=["Qt"]).Qt.MatchFlag.MatchExactly)
    editor.listing.setCurrentItem(matches[0])
    editor.name_edit.setText("Nakka - KNSB")
    with pytest.raises(ValueError, match="built-in"):
        editor._build_propellant()


def test_editing_the_selected_propellants_data_marks_the_panel_modified(
        app, tmp_path, monkeypatch):
    """The library editor can change a propellant's DATA without renaming it.
    reload_user_propellants used to compare combo names only, so Start kept
    the stale configuration (the dirty-flag leak behind the Start-after-run
    regression's second path)."""
    from rocket_sim.gui import motor_panel as panel_module
    path = tmp_path / "propellants.yaml"
    save_user_propellants([_custom()], path)
    monkeypatch.setattr(panel_module, "load_user_propellants",
                        lambda: load_user_propellants(path))

    panel = panel_module.MotorPanel()
    panel.propellant_combo.setCurrentText("My KNSB")
    panel.clear_modified()

    # same name, different density -- what an in-place library edit looks like
    save_user_propellants(
        [Propellant(name="My KNSB", density=1800.0, tabs=_custom().tabs)], path)
    panel.reload_user_propellants()
    assert panel.is_modified()

    # a reload that changes nothing must NOT dirty the panel
    panel.clear_modified()
    panel.reload_user_propellants()
    assert not panel.is_modified()


def test_the_editor_round_trips_the_twophase_fields(app):
    """Step 6.2: psi/Cs/sigma_p/T_ref load into the new spins and come back
    out of _build_propellant unchanged."""
    from rocket_sim.gui.propellant_editor import PropellantEditor
    from PySide6.QtCore import Qt
    prop = Propellant(name="My KNSB", density=1777.0, tabs=_custom().tabs,
                      psi=0.4, cs=1800.0, sigma_p=0.002, t_ref=294.0)
    editor = PropellantEditor([prop])
    matches = editor.listing.findItems("My KNSB", Qt.MatchFlag.MatchExactly)
    editor.listing.setCurrentItem(matches[0])
    assert editor.psi_spin.value() == pytest.approx(0.4)
    assert editor.sigma_spin.value() == pytest.approx(0.002)
    assert editor._build_propellant() == prop


def test_the_editor_table_shows_every_builtin_tab_row(app):
    """6.4b gate feedback: the 6.2 fields squeezed the tab table to ~one
    visible row, so five generated tabs read as one. The table's minimum
    height must fit the largest built-in (five tabs) entirely -- measured
    from its own row metrics, not a pixel literal."""
    from PySide6.QtCore import Qt
    from rocket_sim.gui.propellant_editor import PropellantEditor
    editor = PropellantEditor([])
    matches = editor.listing.findItems("Nakka - KNSB  (built-in)",
                                       Qt.MatchFlag.MatchExactly)
    editor.listing.setCurrentItem(matches[0])
    editor.show()
    QApplication.processEvents()
    table = editor.table
    rows = table.rowCount()
    assert rows >= 5                       # Nakka KNSB ships five tabs
    row_h = table.verticalHeader().defaultSectionSize()
    last_bottom = table.rowViewportPosition(rows - 1) + row_h
    assert last_bottom <= table.viewport().height(), \
        f"row {rows} ends at {last_bottom}px in a {table.viewport().height()}px viewport"
    editor.close()


def test_generate_tabs_from_thermochem_keeps_a_n(app, monkeypatch):
    """Step 6.4b: the editor's generate action refills the table with CEA
    k/T0/M per band while every band keeps the (a, n) of the tab that
    covered its midpoint. Points are stubbed -- the CEA math has its own
    suite (test_thermochem.py); this pins the EDITOR plumbing."""
    from rocket_sim.ext.thermochem import ThermoPoint
    from rocket_sim.gui import propellant_editor as editor_module

    def fake_points(recipe, pressures):
        return [ThermoPoint(pc, 1550.0, 1.125, 39.5, 905.0)
                for pc in pressures]
    monkeypatch.setattr(editor_module.thermochem, "points_for", fake_points)

    editor = editor_module.PropellantEditor([_custom()])
    matches = editor.listing.findItems("My KNSB", __import__(
        "PySide6.QtCore", fromlist=["Qt"]).Qt.MatchFlag.MatchExactly)
    editor.listing.setCurrentItem(matches[0])

    source = editor._tabs_from_table()
    editor._apply_thermochem(source, "KNSB (KNO3/sorbitol 65/35)",
                             1.0e6, 9.0e6, 4)
    tabs = editor._tabs_from_table()
    assert len(tabs) == 4
    assert tabs[0].min_pressure == pytest.approx(1.0e6)
    assert tabs[-1].max_pressure == pytest.approx(9.0e6)
    for tab in tabs:
        assert (tab.k, tab.t, tab.m) == (1.125, 1550.0, 39.5)
        assert (tab.a, tab.n) == (source[0].a, source[0].n)   # kept
    assert "Generated 4" in editor.status.text()


def test_the_panel_runs_with_a_user_propellant(app, tmp_path, monkeypatch):
    """End to end minus the worker: a user propellant lands in the combo and
    the motor config embeds ITS data, so the document is self-contained."""
    from rocket_sim.fileio import propellants as propellant_io
    path = tmp_path / "propellants.yaml"
    save_user_propellants([_custom()], path)
    monkeypatch.setattr(propellant_io, "library_path", lambda: path)
    # motor_panel calls load_user_propellants() through its module import
    from rocket_sim.gui import motor_panel as panel_module
    monkeypatch.setattr(panel_module, "load_user_propellants",
                        lambda: load_user_propellants(path))

    panel = panel_module.MotorPanel()
    names = {panel.propellant_combo.itemText(i)
             for i in range(panel.propellant_combo.count())}
    assert "My KNSB" in names
    panel.propellant_combo.setCurrentText("My KNSB")
    config = panel.to_motor_config()
    assert config.propellant == _custom()
