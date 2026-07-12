"""MainWindow offscreen (Step 5.2) -- possible at all because VTK became lazy.

Before 5.2 importing main_window pulled in viz_panel -> pyvista -> VTK, which
crashes offscreen ("failed to get valid pixel format"), so the window had no
automated coverage. Now viz_panel is imported inside the 3D-checkbox handler
only, and everything else -- menu, tabs, document wiring, and the ENTIRE 0D run
path through the worker thread -- runs under QT_QPA_PLATFORM=offscreen.

The 3D-View activation itself (the one thing that does start VTK) is exercised
by tools/gui_smoke_native.py on the native platform, per gui/CLAUDE.md.
"""

import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QMenu

from rocket_sim.gui import main_window as window_module
from rocket_sim.gui.main_window import MainWindow, worker_config_from_motor
from rocket_sim.motor import default_motor


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def window(app, monkeypatch):
    monkeypatch.setattr(window_module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: None))
    monkeypatch.setattr(window_module.QMessageBox, "information",
                        staticmethod(lambda *a, **k: None))
    w = MainWindow()
    yield w
    w.close()


def test_the_editor_column_is_never_clipped(app, window):
    """The gate bug, round two: the editor's width was a hardcoded 430 px,
    which clipped its right edge on displays with different font/DPI scaling
    (horizontal scrolling is deliberately off, so a too-narrow viewport CUTS
    content). The invariant: the scroll viewport must be at least as wide as
    the panel says it needs, on whatever fonts this machine renders."""
    window.show()
    app.processEvents()
    scroll = window.centralWidget().layout().itemAt(0).widget()
    assert scroll.viewport().width() >= window.motor_panel.minimumSizeHint().width()
    # ... and the component list shows all five rows uncut.
    component_list = window.motor_panel.component_list
    needed = component_list.sizeHintForRow(0) * component_list.count()
    assert component_list.height() >= needed
    window.hide()


def test_the_window_builds_without_vtk(window):
    assert window.viz_panel is None            # lazy: nothing imported VTK
    # Theory moved from the tab bar to Help > Theory... at 5.5.
    tabs = [window.tabs.tabText(i) for i in range(window.tabs.count())]
    assert tabs == ["Results", "Statistics", "3D View"]
    file_menu = window.menuBar().findChildren(QMenu)[0]
    actions = [a.text() for a in file_menu.actions() if a.text()]
    assert actions == ["&New", "&Open...", "&Save", "Save &As...",
                       "&Import openMotor .ric...", "&Export openMotor .ric...",
                       "Export results &CSV...", "Export RASP .&eng..."]
    # result exports arm only after a finished run
    assert not window.export_csv_action.isEnabled()
    assert not window.export_eng_action.isEnabled()
    assert window.windowTitle().startswith("Untitled")


def test_the_theory_dialog_opens_lazily_and_renders(app, window):
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    assert window._theory_dialog is None
    window._open_theory()
    dialog = window._theory_dialog
    assert dialog is not None
    # force the mathtext parse: a bad string raises only at first draw
    for canvas in dialog.findChildren(FigureCanvasQTAgg):
        canvas.figure.canvas.draw()
    window._open_theory()                      # reuses, no second dialog
    assert window._theory_dialog is dialog
    dialog.close()


def test_the_worker_config_keys_are_the_pre_5_2_contract():
    """gui/CLAUDE.md: payload/config keys are append-only. The 3D worker dict
    must keep every key the old ParamPanel.get_config produced."""
    config = default_motor()
    cfg = worker_config_from_motor(config)
    assert set(cfg) >= {
        "shape", "params", "propellant", "erosive_enabled", "ignition_mode",
        "ignition_height_pct", "voxel_size", "dt_macro", "max_time", "At",
        "epsilon", "vc_extra", "igniter_mass", "igniter_burn_time", "cd",
        "cstar_eff", "nozzle_eff", "div_angle_deg", "throat_length"}
    assert cfg["At"] == pytest.approx(config.nozzle.throat_area)
    assert cfg["epsilon"] == pytest.approx(config.nozzle.expansion_ratio)


def test_worker_config_applies_the_twophase_transformation():
    """Step 6.2: the 3D intake transforms the propellant (psi already applied,
    mixture gamma in the tabs) and passes it through UNTOUCHED -- the same
    object -- at the defaults."""
    from rocket_sim.propellant import Propellant
    config = default_motor()
    base = config.propellant
    config.propellant = Propellant(name=base.name, density=base.density,
                                   tabs=base.tabs, psi=0.44, cs=2000.0)
    cfg = worker_config_from_motor(config)
    assert cfg["propellant"].psi == 0.0                    # already applied
    assert cfg["propellant"].tabs[0].k < base.tabs[0].k    # mixture gamma'
    assert cfg["propellant"].tabs[0].m > base.tabs[0].m    # M' = M/(1-psi)

    untouched = default_motor()
    assert worker_config_from_motor(untouched)["propellant"] is untouched.propellant


def _pump_until(app, predicate, timeout=30.0):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        app.processEvents()
        if predicate():
            return True
        time.sleep(0.01)
    return False


@pytest.mark.parametrize("engine", ["0d_qs", "0d_ode"])
def test_a_zero_d_run_crosses_the_worker_thread_end_to_end(app, window, engine):
    """The real signal path: Start -> run_0d_requested (queued to the worker
    thread) -> sim0d.run_0d -> sim0d_done (queued back) -> plots + statistics.
    Not a slot called directly -- the queued round trip is the thing 5.2 added.
    """
    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData(engine))
    window.start()
    assert not panel.start_button.isEnabled()      # disabled while running

    assert _pump_until(app, lambda: panel.start_button.isEnabled()), \
        "sim0d_done never came back from the worker thread"
    assert window.plot_panel.sample_count() > 30
    assert max(window.plot_panel.series("Pressure")[0]) > 1.0
    assert window._history["ab"][1] > 0.0
    # the stats tab is populated (its export button arms only on real data)
    assert window.stats_panel._export_btn.isEnabled()


def test_the_results_slider_scrubs_a_cursor(app, window):
    """After a 0D run the slider selects a sample, the cursor line lands on
    its time, and cursor_moved carries the index (the 3D playback hook)."""
    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())

    plot = window.plot_panel
    last = plot.sample_count() - 1
    assert plot.slider.maximum() == last

    seen = []
    plot.cursor_moved.connect(seen.append)
    middle = last // 2
    plot.slider.setValue(middle)
    app.processEvents()
    assert seen == [middle]
    assert plot._cursor is not None
    assert plot._cursor.get_xdata()[0] == pytest.approx(plot.time_at(middle))


def test_per_grain_channels_carry_one_column_per_grain(app, window):
    """A two-grain stack must plot two regression lines, not one."""
    from rocket_sim.motor import default_motor
    panel = window.motor_panel
    panel._grains.append(default_motor().grains[0])
    panel._refresh_grain_list()
    panel.chamber_length.setValue(220.0)
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())

    assert len(window.plot_panel.series("Regression")) == 2
    assert len(window.plot_panel.series("Pressure")) == 1


def test_the_channel_combo_switches_the_plot(app, window):
    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())

    plot = window.plot_panel
    assert plot.selected() == "Pressure"
    plot.combo.setCurrentText("Web left")
    app.processEvents()
    assert plot.ax.get_ylabel() == "web left [mm]"


def test_ctrl_z_works_inside_a_component_dialog(app, window):
    """The 5.5 gate bug: motor edits happen in MODAL component dialogs, where
    the Edit menu is unreachable and the focused spin box's line edit accepts
    the Ctrl+Z ShortcutOverride for its own one-keystroke TEXT undo -- so
    'undo' appeared to revert only the value just typed. The application
    event filter must route the key to the undo stack instead."""
    from PySide6.QtCore import QEvent
    from PySide6.QtGui import QKeyEvent
    panel = window.motor_panel
    before = panel.throat_diameter.value()
    dialog = panel._component_dialogs["Nozzle"]
    dialog.show()          # tests cannot run a modal exec() loop
    panel.throat_diameter.setValue(9.0)
    window.undo_stack.flush()

    app.sendEvent(panel.throat_diameter, QKeyEvent(
        QEvent.Type.KeyPress, Qt.Key.Key_Z,
        Qt.KeyboardModifier.ControlModifier))
    assert panel.throat_diameter.value() == pytest.approx(before)

    app.sendEvent(panel.throat_diameter, QKeyEvent(
        QEvent.Type.KeyPress, Qt.Key.Key_Y,
        Qt.KeyboardModifier.ControlModifier))
    assert panel.throat_diameter.value() == pytest.approx(9.0)
    dialog.close()


def test_ctrl_z_is_not_hijacked_in_by_value_dialogs(app, window):
    """A GrainDialog edits a COPY; undoing the panel underneath it would
    desync the open form. The filter must leave its keys alone."""
    from PySide6.QtCore import QEvent
    from PySide6.QtGui import QKeyEvent
    from rocket_sim.gui.editor_dialogs import GrainDialog
    panel = window.motor_panel
    panel.throat_diameter.setValue(9.0)
    window.undo_stack.flush()

    dialog = GrainDialog(panel._grains[0], panel)
    dialog.show()
    app.sendEvent(dialog.form.shape_combo, QKeyEvent(
        QEvent.Type.KeyPress, Qt.Key.Key_Z,
        Qt.KeyboardModifier.ControlModifier))
    assert panel.throat_diameter.value() == pytest.approx(9.0)   # untouched
    assert window.undo_stack.can_undo()                          # not consumed
    dialog.close()


def test_two_paced_edits_are_two_undo_steps_through_the_real_timer(app, window):
    """No flush() shortcuts here: the debounce timer itself must capture each
    paced edit as its own step, and the menu actions must walk them back."""
    panel = window.motor_panel
    t0 = panel.throat_diameter.value()
    e0 = panel.exit_diameter.value()

    panel.throat_diameter.setValue(9.0)
    assert _pump_until(app, lambda: window.undo_action.isEnabled())
    panel.exit_diameter.setValue(20.0)
    assert _pump_until(app, lambda: len(window.undo_stack._stack) == 3)

    window.undo_action.trigger()
    assert panel.exit_diameter.value() == pytest.approx(e0)
    assert panel.throat_diameter.value() == pytest.approx(9.0)
    window.undo_action.trigger()
    assert panel.throat_diameter.value() == pytest.approx(t0)
    assert window.redo_action.isEnabled()


def test_opening_the_edit_menu_captures_a_pending_edit(app, window):
    """An edit younger than the debounce window must not gray out Undo when
    the menu opens: aboutToShow flushes first."""
    window.motor_panel.throat_diameter.setValue(9.0)
    assert not window.undo_action.isEnabled()     # still inside the debounce
    edit_menu = window.menuBar().findChildren(QMenu)[1]
    edit_menu.aboutToShow.emit()
    assert window.undo_action.isEnabled()


def test_a_finished_0d_run_arms_the_result_exports(app, window, tmp_path):
    """The export chain end to end minus the file dialogs: run, take the
    stored SI table, write a selected CSV and a decimated .eng from it."""
    from rocket_sim.fileio import csv_export, eng
    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())
    assert window.export_csv_action.isEnabled()
    assert window.export_eng_action.isEnabled()

    channels = window._last_channels
    assert {"time", "pressure", "force", "kn", "web"} <= set(channels)
    path = tmp_path / "out.csv"
    csv_export.save(path, channels, include=["pressure", "web"], grains=[0])
    assert path.read_text().splitlines()[0] == "time(s),pressure(Pa),web(m)(G1)"

    eng_path = tmp_path / "out.eng"
    eng.save(eng_path, name="X1", diameter_m=0.06, length_m=0.12,
             prop_mass_kg=window._last_prop_mass, hardware_mass_kg=0.5,
             manufacturer="t", time=channels["time"], force=channels["force"])
    lines = eng_path.read_text().splitlines()
    pairs = [l for l in lines[1:] if l != ";"]
    assert len(pairs) <= 33          # <= 32 samples + the appended zero point
    assert float(lines[0].split()[4]) == pytest.approx(
        window._last_prop_mass, rel=1e-6)

    window.reset()                   # reset disarms the exports
    assert not window.export_csv_action.isEnabled()
    assert not window.export_eng_action.isEnabled()


def test_the_overlay_follows_display_units_across_a_run(app, window):
    """The overlay is stored SI and re-minted per run: after loading test
    data and running, the plotted overlay is in the run's display units and
    still there (reset must not eat it)."""
    from rocket_sim.fileio.testdata import TestData
    window._test_data = TestData(name="t1", time=[0.0, 1.0, 2.0],
                                 pressure=[0.5e6, 4.0e6, 0.2e6])
    window._push_overlay()
    assert window.plot_panel.overlay("Pressure")["values"] == pytest.approx(
        [0.5, 4.0, 0.2])            # MPa default preferences

    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())
    overlay = window.plot_panel.overlay("Pressure")
    assert overlay["values"][1] == pytest.approx(4.0)
    dashed = [line for line in window.plot_panel.ax.get_lines()
              if line.get_linestyle() == "--"
              and line.get_label().startswith("test")]
    assert len(dashed) == 1

    window.plot_panel.overlay_clear_requested.emit()
    assert window._test_data is None


def test_characterize_opens_from_a_valid_motor(app, window):
    """The menu handler gates on the same validated config a run uses; with
    the default motor it must construct (not exec) a working dialog."""
    from rocket_sim.gui.characterize_dialog import CharacterizeDialog
    config = window._validated_config()
    assert config is not None
    dialog = CharacterizeDialog(window.motor_panel, config, window)
    assert not dialog.single_button.isEnabled()      # no data loaded yet
    assert dialog.prop_mass_spin.value() > 0.0       # geometric mass prefill
    dialog.close()


def test_stats_hardware_rows_and_the_undersized_warning(app, window, monkeypatch):
    """Step 6.3 end to end: a set case wall produces MEOP/wall/mass rows in
    the statistics, and an undersized wall raises the post-run warning
    (default motor peaks ~7.03 MPa; 6061-T6, 60 mm bore, margin 10%, SF 1.5
    -> t_min ~= 1.26 mm)."""
    titles = []
    monkeypatch.setattr(window_module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: titles.append(a[1])))
    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))

    panel.case_wall.setValue(1.0)                  # below the minimum
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())
    assert "Case undersized" in titles
    assert "UNDERSIZED" in window.stats_panel._labels["case_wall"].text()
    assert window.stats_panel._labels["meop"].text() != "--"

    titles.clear()
    panel.case_wall.setValue(2.0)                  # comfortably above
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())
    assert "Case undersized" not in titles
    assert "OK" in window.stats_panel._labels["case_wall"].text()
    assert window.stats_panel._labels["mass_fraction"].text().endswith("%")

    panel.case_wall.setValue(0.0)                  # unset hides the rows
    window.start()
    assert _pump_until(app, lambda: panel.start_button.isEnabled())
    assert window.stats_panel._labels["meop"].text() == "--"


def test_live_axes_only_ever_expand():
    """The wobble fix: during a stepped run the axes must never shrink, and
    must grow in headroom jumps rather than refitting on every sample."""
    from rocket_sim.gui.plot_panel import PlotPanel
    plot = PlotPanel()
    plot.begin_run({"Pressure": {"label": "Pc", "columns": [[]],
                                       "legend": [None]}}, "Pressure")
    limits = []
    for i, value in enumerate([1.0, 2.0, 1.5, 1.9, 1.2, 0.8]):
        plot.append_sample(0.05 * (i + 1), {"Pressure": value})
        limits.append((plot.ax.get_xlim()[1], plot.ax.get_ylim()[1]))
    # never shrinks ...
    for (x0, y0), (x1, y1) in zip(limits, limits[1:]):
        assert x1 >= x0 and y1 >= y0
    # ... and the y-limit stopped moving once the peak was behind it: the
    # falling samples caused zero rescales (this is what removed the wobble).
    assert limits[1][1] == limits[-1][1]
    # headroom, so the curve is not glued to the frame
    assert limits[-1][1] >= 2.0 * 1.25


def test_the_transient_engine_reads_lower_than_quasi_steady(app, window):
    """The physics carries into the GUI: the 0d_ode plateau sits below 0d_qs
    by design (parity_report section 5). Peak Pc must differ by 1-4%."""
    peaks = {}
    panel = window.motor_panel
    for engine in ("0d_qs", "0d_ode"):
        panel.engine_combo.setCurrentIndex(panel.engine_combo.findData(engine))
        window.start()
        assert _pump_until(app, lambda: panel.start_button.isEnabled())
        peaks[engine] = max(window.plot_panel.series("Pressure")[0])
    drop = 1.0 - peaks["0d_ode"] / peaks["0d_qs"]
    assert 0.005 < drop < 0.05


def _fast_3d_motor(panel):
    """A tiny BATES on a coarse grid: a full 3D burn in a few seconds."""
    from rocket_sim import grain_shapes
    from rocket_sim.motor import GrainSpec
    panel._grains = [GrainSpec.from_params("bates", grain_shapes.BatesGrainParams(
        outer_radius=0.015, core_radius=0.006, length=0.030))]
    panel._refresh_grain_list()
    panel.chamber_inner_diameter.setValue(30.0)
    panel.chamber_length.setValue(40.0)
    panel.throat_diameter.setValue(4.0)
    panel.exit_diameter.setValue(10.0)
    panel.voxel_size.setValue(2.0)
    panel.dt_macro.setValue(0.05)
    panel.max_time.setValue(5.0)
    assert panel.engine() == "3d"


def _run_3d_to_completion(app, window):
    window.start()
    assert window._running
    assert _pump_until(app, lambda: window._step_count > 1
                       and not window._running, timeout=120.0), \
        "the 3D run never finished"


def test_start_after_a_finished_3d_run_starts_a_fresh_run(app, window):
    """The post-5.4 regression: a finished run left _configured True, so a
    Start with a clean dirty flag took the RESUME branch -- it stepped the
    exhausted solver once and stopped, which read as a dead Start button.
    The user hit it by changing only unit preferences (correctly not a config
    edit) after a run. Start after a FINISHED run must reconfigure and rerun,
    modified or not."""
    panel = window.motor_panel
    _fast_3d_motor(panel)
    _run_3d_to_completion(app, window)
    first_sim = window._worker.sim
    first_samples = window.plot_panel.sample_count()
    assert not panel.is_modified()     # Start cleared it; nothing was edited

    window.start()                     # no edits of any kind in between
    assert _pump_until(app, lambda: window._step_count > 1
                       and not window._running, timeout=120.0)
    assert window._worker.sim is not first_sim   # a fresh solver, not the spent one
    assert window._history["t"][0] == 0.0
    # deterministic solver: the rerun is a full run, not one stray sample
    assert window.plot_panel.sample_count() == first_samples
    # a finished 3D run also arms the result exports with its history
    assert window.export_csv_action.isEnabled()
    assert len(window._last_channels["force"]) == first_samples


def test_start_after_pause_resumes_the_same_solver(app, window):
    """The counterpart boundary: pause is NOT finished. An unmodified Start
    after a pause must keep stepping the same solver, not reconfigure."""
    panel = window.motor_panel
    _fast_3d_motor(panel)
    window.start()
    assert _pump_until(app, lambda: window._step_count >= 3, timeout=120.0)
    window.pause()
    app.processEvents()
    sim = window._worker.sim
    resumed_from = window.plot_panel.sample_count()

    window.start()                     # unmodified resume
    assert _pump_until(app, lambda: window.plot_panel.sample_count()
                       > resumed_from, timeout=120.0)
    assert window._worker.sim is sim
    window.pause()
    app.processEvents()


def test_a_three_d_stack_validates_and_routes_to_the_multi_grain_engine(window):
    """Step 7.2 lifted the one-grain limit: a 3D stack passes validation and
    its worker config carries the grain_defs the multi-grain engine takes."""
    panel = window.motor_panel
    panel._grains.append(panel._grains[0])
    panel._refresh_grain_list()
    panel.chamber_length.setValue(220.0)
    assert panel.engine() == "3d"
    config = window._validated_config()
    assert config is not None                      # no refusal dialog
    cfg = worker_config_from_motor(config)
    assert len(cfg["grain_defs"]) == 2
    assert cfg["grain_defs"][0][0] == "bates"


def test_an_end_burner_on_the_three_d_engine_is_refused(window, monkeypatch):
    messages = []
    monkeypatch.setattr(window_module.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: messages.append(a[2])))
    from rocket_sim import grain_shapes
    from rocket_sim.motor import GrainSpec
    panel = window.motor_panel
    panel._grains = [GrainSpec.from_params("endburner",
        grain_shapes.EndBurnerGrainParams(outer_radius=0.030, length=0.100))]
    panel._refresh_grain_list()
    window.start()
    assert messages and "0d" in messages[0].lower()
    assert not window._running
