"""Characterization dialogs + plot overlay (Step 6.1), offscreen.

The fitting MATH is pinned in test_characterize.py; what these tests defend
is the PLUMBING: the dialog must feed the fits the same At/Cd/rho/c* the
motor panel holds, the mapping dialog must convert units to SI exactly once,
and the overlay must survive run resets and follow display units.
"""

import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from rocket_sim.ext import characterize
from rocket_sim.fileio.testdata import Table, TestData
from rocket_sim.gui import characterize_dialog as dialog_module
from rocket_sim.gui.characterize_dialog import (
    CharacterizeDialog, ColumnMapDialog)
from rocket_sim.gui.motor_panel import MotorPanel
from rocket_sim.gui.plot_panel import PlotPanel


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def panel_config(app):
    panel = MotorPanel()
    config = panel.to_motor_config(quiet=True)
    assert config is not None
    return panel, config


# -- column mapping ---------------------------------------------------------------

def test_column_mapping_converts_to_si(app):
    table = Table(headers=["t (ms)", "Pc (psi)", "F (lbf)"],
                  columns=[[0.0, 500.0], [100.0, 800.0], [10.0, 50.0]])
    dialog = ColumnMapDialog(table, "burst.csv")
    dialog.time_combo.setCurrentText("t (ms)")
    dialog.time_unit.setCurrentText("ms")
    dialog.pressure_combo.setCurrentText("Pc (psi)")
    dialog.pressure_unit.setCurrentText("psi")
    dialog.force_combo.setCurrentText("F (lbf)")
    dialog.force_unit.setCurrentText("lbf")
    dialog._validate_and_accept()
    data = dialog.result_data
    assert data.time == pytest.approx([0.0, 0.5])
    assert data.pressure == pytest.approx([100.0 * 6895.0, 800.0 * 6895.0])
    assert data.force[1] == pytest.approx(50.0 * 4.4482216152605)


def test_column_mapping_refuses_no_data_columns(app, monkeypatch):
    warnings = []
    monkeypatch.setattr(dialog_module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: warnings.append(a[2])))
    table = Table(headers=["t"], columns=[[0.0, 1.0]])
    dialog = ColumnMapDialog(table, "x")
    dialog.pressure_combo.setCurrentText("(none)")
    dialog.force_combo.setCurrentText("(none)")
    dialog._validate_and_accept()
    assert dialog.result_data is None and warnings


# -- characterize dialog -------------------------------------------------------------

def _synthetic_for(dialog, a_true, n_true, eta_true, dt=5.0e-4):
    """A burn consistent with the DIALOG'S OWN constants, so the round trip
    validates the plumbing: Kn closure for Pc(w), Saint-Robert for dw/dt,
    and a propellant mass chosen so eta comes out at eta_true."""
    p_probe = 4.0e6
    tab = dialog._tab_at(p_probe)
    exponent = 1.0 / (1.0 - n_true)
    scale = (eta_true * dialog._propellant.density * tab.c_star_ideal
             * a_true / (dialog._cd * dialog._at))
    time, pressure, web, t = [], [], 0.0, 0.0
    while dialog._stack_burning_area(web) > 0.0 and web < 0.0195:
        pc = (scale * dialog._stack_burning_area(web)) ** exponent
        time.append(t)
        pressure.append(pc)
        web += a_true * pc**n_true * dt
        t += dt
    from rocket_sim.fileio.testdata import trapezoid
    m_p = dialog._at * trapezoid(time, pressure) / (eta_true * tab.c_star_ideal)
    return TestData(name="synthetic", time=time, pressure=pressure), m_p


def test_single_test_fit_round_trips_through_the_dialog(app, panel_config):
    panel, config = panel_config
    dialog = CharacterizeDialog(panel, config)
    a_true = 6.0e-3 / (1.0e6 ** 0.4)
    data, m_p = _synthetic_for(dialog, a_true, 0.4, 0.93)
    dialog.set_test_data(data)
    assert dialog.single_button.isEnabled()
    dialog.prop_mass_spin.setValue(m_p * 1e3)
    dialog._fit_single()

    assert dialog._eta == pytest.approx(0.93, rel=1e-3)
    assert dialog._fit.a == pytest.approx(a_true, rel=1e-2)
    assert dialog._fit.n == pytest.approx(0.4, abs=2e-3)
    assert dialog.write_button.isEnabled()
    assert dialog.apply_eta_button.isEnabled()
    assert "η_c*" in dialog.single_result.text()


def test_multi_test_rows_fit(app, panel_config):
    panel, config = panel_config
    dialog = CharacterizeDialog(panel, config)
    a_true, n_true = 5.13e-3 / (1.0e6 ** 0.32), 0.32
    for p_mpa in (2.0, 4.0, 8.0):
        r = a_true * (p_mpa * 1e6) ** n_true
        dialog._add_row(f"{p_mpa}", "15.0", f"{0.015 / r}")
    dialog._fit_multi()
    assert dialog._fit.a == pytest.approx(a_true, rel=1e-9)
    assert dialog._fit.n == pytest.approx(n_true, rel=1e-9)
    assert dialog.write_button.isEnabled()


def test_the_fit_propellant_copies_thermochemistry_not_ballistics(app, panel_config):
    panel, config = panel_config
    dialog = CharacterizeDialog(panel, config)
    dialog._fit = characterize.SaintRobertFit(
        a=1.0e-5, n=0.4, r_squared=1.0, p_min=2.0e6, p_max=8.0e6, samples=9)
    new = dialog.build_fit_propellant(set())
    assert new.name == f"{config.propellant.name} (fit)"
    tab = new.tabs[0]
    source = config.propellant.get_tab(5.0e6)
    assert (tab.a, tab.n) == (1.0e-5, 0.4)
    assert (tab.min_pressure, tab.max_pressure) == (2.0e6, 8.0e6)
    assert (tab.k, tab.t, tab.m) == (source.k, source.t, source.m)
    assert new.density == config.propellant.density
    # name collision walks to a numbered suffix
    taken = {new.name}
    assert dialog.build_fit_propellant(taken).name == f"{new.name} 2"


def test_write_to_library_lands_in_the_panel_combo(app, panel_config, tmp_path,
                                                   monkeypatch):
    from rocket_sim.fileio import propellants as propellant_io
    from rocket_sim.gui import motor_panel as panel_module
    path = tmp_path / "propellants.yaml"
    monkeypatch.setattr(propellant_io, "library_path", lambda: path)
    monkeypatch.setattr(
        panel_module, "load_user_propellants",
        lambda: propellant_io.load_user_propellants(path))
    monkeypatch.setattr(dialog_module.QMessageBox, "information",
                        staticmethod(lambda *a, **k: None))
    monkeypatch.setattr(
        dialog_module, "load_user_propellants",
        lambda: propellant_io.load_user_propellants(path))
    monkeypatch.setattr(
        dialog_module, "save_user_propellants",
        lambda props: propellant_io.save_user_propellants(props, path))

    panel, config = panel_config
    dialog = CharacterizeDialog(panel, config)
    dialog._fit = characterize.SaintRobertFit(
        a=1.0e-5, n=0.4, r_squared=1.0, p_min=2.0e6, p_max=8.0e6, samples=9)
    dialog._write_to_library()

    expected = f"{config.propellant.name} (fit)"
    names = {panel.propellant_combo.itemText(i)
             for i in range(panel.propellant_combo.count())}
    assert expected in names


def test_apply_eta_sets_the_cstar_efficiency(app, panel_config, monkeypatch):
    monkeypatch.setattr(dialog_module.QMessageBox, "information",
                        staticmethod(lambda *a, **k: None))
    panel, config = panel_config
    dialog = CharacterizeDialog(panel, config)
    dialog._eta = 0.912
    dialog._apply_eta()
    assert panel.cstar_eff.value() == pytest.approx(0.912)
    assert panel.is_modified()          # takes effect on the next Start


# -- overlay ---------------------------------------------------------------------

def _overlay_lines(plot):
    return [line for line in plot.ax.get_lines()
            if line.get_linestyle() == "--" and line.get_label().startswith("test")]


def test_the_overlay_draws_dashed_and_survives_runs(app):
    plot = PlotPanel()
    plot.set_overlay({"Pressure": {"time": [0.0, 1.0], "values": [0.5, 4.0],
                                   "label": "test: t1 [MPa]"}})
    assert plot.selected() == "Pressure"     # offered even before any run
    assert len(_overlay_lines(plot)) == 1
    assert plot.clear_overlay_button.isEnabled()

    plot.begin_run({"Pressure": {"label": "Pc [MPa]", "columns": [[]],
                                 "legend": [None]}}, "Pressure")
    plot.append_sample(0.5, {"Pressure": 2.0})
    assert len(_overlay_lines(plot)) == 1    # overlay + live series coexist

    plot.reset()
    assert len(_overlay_lines(plot)) == 1    # a reset does NOT drop the overlay
    plot.clear_overlay()
    assert not _overlay_lines(plot)
    assert not plot.clear_overlay_button.isEnabled()
