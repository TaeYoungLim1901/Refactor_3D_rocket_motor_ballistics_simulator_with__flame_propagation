"""Native-platform GUI smoke: the one path offscreen tests cannot cover.

VTK needs a real pixel format, so enabling the 3D View tab -- the lazy import
that starts VTK -- must be exercised on the native platform. This script never
enters app.exec(); it pumps processEvents just long enough to cross the worker
thread, per the no-event-loop rule in gui/CLAUDE.md.

    venv\\Scripts\\python.exe tools\\gui_smoke_native.py

Covers: window construction, 3D view activation (VTK), a 3D configure plus a
few macro steps with frame caching, pause, and a 0D run for good measure.
Prints SMOKE OK and exits 0 on success.
"""

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from PySide6.QtWidgets import QApplication  # noqa: E402

from rocket_sim import levelset  # noqa: E402


def pump(app, predicate, timeout, why):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        app.processEvents()
        if predicate():
            return
        time.sleep(0.01)
    raise SystemExit(f"TIMEOUT: {why}")


def main():
    levelset.numba_warmup()
    app = QApplication.instance() or QApplication(sys.argv)

    from rocket_sim.gui.main_window import MainWindow
    window = MainWindow()
    assert window.viz_panel is None, "VTK must not start before the checkbox"

    # The editor column must fit its content on THIS machine's real fonts/DPI
    # (the offscreen test checks the same invariant on offscreen fonts).
    window.show()
    app.processEvents()
    scroll = window.centralWidget().layout().itemAt(0).widget()
    needed = window.motor_panel.minimumSizeHint().width()
    got = scroll.viewport().width()
    assert got >= needed, f"editor clipped: viewport {got} < panel {needed}"
    print(f"editor column fits: viewport {got} px >= panel {needed} px")

    # The lazy path this script exists for: first activation imports viz_panel.
    window.viz_enable_check.setChecked(True)
    assert window.viz_panel is not None, "3D view did not come up"
    print("3D view enabled (VTK started)")

    # The panel must FILL the tab below the checkbox/note rows -- the old
    # placeholder stretch used to split the free space 50/50 with it (the
    # view sat in the top half only). Geometry is only real on the CURRENT
    # tab, so select it first.
    window.tabs.setCurrentWidget(window._viz_tab)
    app.processEvents()
    tab_h = window._viz_tab.height()
    viz_h = window.viz_panel.height()
    assert viz_h > 0.6 * tab_h, \
        f"3D view fills only {viz_h}px of the {tab_h}px tab"
    print(f"3D view fills the tab: {viz_h}/{tab_h} px")

    # A short 3D run: configure arms the chain through the worker thread.
    window.motor_panel.max_time.setValue(0.3)      # a few macro steps
    window.start()
    pump(app, lambda: window._step_count >= 3, 120.0,
         "the 3D stepping chain never advanced")
    window.pause()
    app.processEvents()
    steps_at_pause = window._step_count
    assert window.plot_panel.sample_count() >= 3
    assert window.viz_panel.has_frames(), "no playback frames were cached"
    print(f"3D run stepped {steps_at_pause}x, frames cached")

    # And the 0D path with the same window.
    panel = window.motor_panel
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("0d_qs"))
    window.start()
    pump(app, lambda: panel.start_button.isEnabled(), 60.0,
         "sim0d_done never came back")
    assert window.plot_panel.sample_count() > 30
    pc = window.plot_panel.series("Pressure")[0]
    print(f"0D run returned {window.plot_panel.sample_count()} samples, "
          f"peak Pc {max(pc):.3f} MPa")

    # Multi-grain 3D with the view enabled (Step 7.4): two grains cache one
    # phi per slot, and build_playback merges them into stacked meshes.
    from rocket_sim.motor import default_motor
    panel._grains.append(default_motor().grains[0])
    panel._refresh_grain_list()
    panel.chamber_length.setValue(220.0)
    panel.engine_combo.setCurrentIndex(panel.engine_combo.findData("3d"))
    panel.max_time.setValue(0.15)                  # a few macro steps
    window.start()
    pump(app, lambda: not window._running and window._step_count > 1, 300.0,
         "the multi-grain 3D run never finished")
    assert len(window.viz_panel._slots) == 2, "viz did not get both slots"
    pump(app, lambda: window.viz_panel.play_button.isEnabled(), 120.0,
         "multi-grain playback never finished building")
    meshes = window.viz_panel._meshes
    assert meshes and all(m is not None for m in meshes)
    assert meshes[0].n_points > 0
    print(f"multi-grain viz: 2 slots, {len(meshes)} stacked frames built")

    window.close()
    app.processEvents()
    print("SMOKE OK")


if __name__ == "__main__":
    main()
