"""Right panel: embedded pyvista 3D view with lag-free animation playback.

Computation and visualisation are strictly decoupled (requirement 4). While a
simulation is running this panel does NO 3D rendering -- it only caches each
step's phi field (cache_frame, a cheap memory copy). When the run terminates,
main_window calls build_playback(), which extracts every cached frame's solid-
volume mesh once and then enables the transport controls (play/pause, a scrub
slider, and MP4/GIF export) so the burnback replays as a smooth >= 30 FPS
animation that never competed with the physics loop for CPU.
"""

import time
from pathlib import Path

import pyvista as pv
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QFileDialog, QHBoxLayout, QInputDialog, QLabel, QMessageBox,
    QProgressDialog, QPushButton, QSlider, QVBoxLayout, QWidget,
)
from pyvistaqt import QtInteractor

from rocket_sim import animation

PLAYBACK_FPS = 30
# Meshes are extracted a few frames per event-loop tick so the GUI stays
# responsive during the post-run "building animation" pass instead of freezing.
BUILD_CHUNK = 2


class VizPanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.plotter = QtInteractor(self)
        layout.addWidget(self.plotter.interactor)
        self.plotter.add_axes()
        self.plotter.set_background("white")

        controls = QHBoxLayout()
        self.play_button = QPushButton("Play")
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setRange(0, 0)
        self.time_label = QLabel("-")
        self.time_label.setMinimumWidth(150)
        self.export_button = QPushButton("Export video...")
        controls.addWidget(self.play_button)
        controls.addWidget(self.slider, stretch=1)
        controls.addWidget(self.time_label)
        controls.addWidget(self.export_button)
        layout.addLayout(controls)

        self.play_button.clicked.connect(self._toggle_play)
        self.slider.valueChanged.connect(self._on_slider_changed)
        self.export_button.clicked.connect(self.export_animation)

        self._play_timer = QTimer(self)
        self._play_timer.setInterval(int(round(1000.0 / PLAYBACK_FPS)))
        self._play_timer.timeout.connect(self._advance_frame)

        # Grain slots (Step 7.4): [(grid_meta, z_offset, outer_radius), ...]
        # forward to aft, one FrameCache each. A single grain is a one-slot
        # stack; set_grid wraps set_grids so pre-7.4 callers are untouched.
        self._slots = None
        self._caches = []
        self._meshes = []
        self._current_index = 0
        self._build_i = 0
        # Real-time transport anchors: simulated time at play-start and the
        # wall clock it corresponds to (see _toggle_play).
        self._play_sim0 = 0.0
        self._play_wall0 = 0.0
        # The one persistent dataset bound to the single "grain" actor.
        # Playback never destroys/recreates the actor (that per-frame
        # remove_actor/add_mesh cycle is what made the view flicker);
        # _show_frame only shallow-copies each frame's geometry into this
        # object in place. Created once per build in _finish_build.
        self._display_mesh = None
        self._set_controls_enabled(False)

    # --- configuration / caching (called on the GUI thread, no rendering) ---

    def set_grid(self, grid, outer_radius=None):
        self.set_grids([(grid, 0.0, outer_radius)])

    def set_grids(self, slots):
        """Adopt the run's grain slots: [(grid, z_offset, outer_radius), ...]
        forward to aft (Step 7.4). Each grain renders on its own grid,
        shifted axially by its offset in the stack."""
        self._slots = [((grid.dx, grid.dy, grid.dz,
                         (grid.x[0], grid.y[0], grid.z[0])), z_offset, od)
                       for grid, z_offset, od in slots]
        self._caches = [animation.FrameCache() for _ in slots]
        self._meshes = []
        self._display_mesh = None  # actor was just cleared; rebuilt per run
        self._play_timer.stop()
        self.play_button.setText("Play")
        self.slider.setRange(0, 0)
        self._set_controls_enabled(False)
        self.plotter.clear_actors()
        self.plotter.reset_camera()
        self._show_status("Computing... 3D playback builds when the run finishes.")

    def clear(self):
        self._slots = None
        self._caches = []
        self._meshes = []
        self._display_mesh = None
        self._play_timer.stop()
        self.play_button.setText("Play")
        self.slider.setRange(0, 0)
        self.time_label.setText("-")
        self._set_controls_enabled(False)
        self.plotter.clear_actors()

    def cache_frame(self, phis, t):
        """Record one snapshot for later playback -- one phi per slot (a
        bare array is a one-slot stack). Intentionally does not render;
        that is the whole point of the compute/visualise split."""
        if self._slots is None:
            return
        if not isinstance(phis, (list, tuple)):
            phis = [phis]
        for cache, phi in zip(self._caches, phis):
            cache.add(phi, t)

    def has_frames(self):
        return bool(self._caches) and len(self._caches[0]) > 0

    # --- post-run mesh building ---

    def build_playback(self):
        """Extract every cached frame's mesh (incrementally, to keep the UI
        responsive) and then enable the transport controls. Called once, by
        main_window, after the simulation has terminated."""
        if self._slots is None or not self.has_frames():
            return
        self._meshes = [None] * len(self._caches[0])
        self._build_i = 0
        self._set_controls_enabled(False)
        self._show_status(f"Building animation... 0/{len(self._meshes)}")
        QTimer.singleShot(0, self._build_next_chunk)

    def _merged_mesh(self, phis):
        """One stacked mesh from one phi per slot (origins shifted by each
        grain's axial offset). A single grain yields the un-merged mesh."""
        parts = []
        for (meta, z_offset, od), phi in zip(self._slots, phis):
            dx, dy, dz, (x0, y0, z0) = meta
            mesh = animation.frame_to_mesh(
                phi, dx, dy, dz, origin=(x0, y0, z0 + z_offset), outer_radius=od)
            if mesh is not None and mesh.n_points > 0:
                parts.append(mesh)
        if not parts:
            return pv.UnstructuredGrid()
        if len(parts) == 1:            # the single-grain path, exactly as before
            return parts[0]
        return pv.merge(parts)

    def _build_next_chunk(self):
        if self._slots is None:
            return
        end = min(self._build_i + BUILD_CHUNK, len(self._meshes))
        for i in range(self._build_i, end):
            self._meshes[i] = self._merged_mesh([c.phis[i] for c in self._caches])
        self._build_i = end
        self._show_status(f"Building animation... {end}/{len(self._meshes)}")
        if end < len(self._meshes):
            QTimer.singleShot(0, self._build_next_chunk)
        else:
            self._finish_build()

    def _finish_build(self):
        self._remove_status()
        # Add the grain actor to the scene exactly once, here, OUTSIDE the
        # playback loop. It is bound to a persistent dataset; _show_frame
        # then only swaps frame geometry into that dataset in place, so the
        # actor (and with it the lighting/mapper state the eye latches onto)
        # is never destroyed and re-created mid-playback -- the flicker fix.
        # reset_camera=False on the add, followed by a single explicit
        # reset_camera(): the viewport is framed once on the full grain and
        # never auto-rescales as the propellant volume shrinks (which
        # jittered the camera), and the user's mouse-driven viewpoint
        # survives playback untouched from then on.
        self._display_mesh = None
        first = next((m for m in self._meshes if m is not None and m.n_points > 0), None)
        if first is not None:
            self._display_mesh = pv.UnstructuredGrid()
            self._display_mesh.shallow_copy(first)
            self.plotter.add_mesh(self._display_mesh, name="grain", color="tan",
                                  smooth_shading=True, reset_camera=False)
            self.plotter.reset_camera()
        self.slider.setRange(0, max(0, len(self._meshes) - 1))
        self._set_controls_enabled(True)
        self._show_frame(0)

    # --- playback transport ---

    def show_time(self, t):
        """Jump playback to the frame nearest simulation time `t` -- the
        results slider's hook (Step 5.3). Frames only cover the burning phase
        (nothing is cached through blowdown), so a tail-end t parks on the
        last frame. No-op until build_playback has finished."""
        if not self._meshes or self._meshes[-1] is None or not self._caches \
                or not self._caches[0].times:
            return
        times = self._caches[0].times
        index = min(range(len(times)), key=lambda i: abs(times[i] - t))
        self._show_frame(index)

    def _toggle_play(self):
        """Play runs in REAL time: the timer ticks at PLAYBACK_FPS but only
        POLLS -- each tick maps wall-clock elapsed onto simulated time and
        shows whichever cached frame covers it (animation.frame_index_at).
        Advancing one frame per tick, as this used to, made the on-screen
        speed `PLAYBACK_FPS * dt_macro` -- 1.5x real time on the defaults,
        the same physics-parameter accident the export path had."""
        if not self._meshes:
            return
        if self._play_timer.isActive():
            self._play_timer.stop()
            self.play_button.setText("Play")
        else:
            # restart from the beginning if parked on the last frame
            if self._current_index >= len(self._meshes) - 1:
                self._current_index = 0
                self._show_frame(0)
            times = self._caches[0].times if self._caches else []
            self._play_sim0 = (times[self._current_index]
                               if self._current_index < len(times) else 0.0)
            self._play_wall0 = time.monotonic()
            self._play_timer.start()
            self.play_button.setText("Pause")

    def _advance_frame(self):
        if not self._meshes or not self._caches:
            return
        times = self._caches[0].times
        t_sim = self._play_sim0 + (time.monotonic() - self._play_wall0)
        index = animation.frame_index_at(times, t_sim)
        if index >= len(self._meshes) - 1:
            self._show_frame(len(self._meshes) - 1)
            self._play_timer.stop()
            self.play_button.setText("Play")
            return
        if index != self._current_index:
            self._show_frame(index)

    def _on_slider_changed(self, value):
        # user scrubbing pauses playback so the two don't fight over the frame
        if self._play_timer.isActive():
            self._play_timer.stop()
            self.play_button.setText("Play")
        if value != self._current_index:
            self._show_frame(value)

    def _show_frame(self, index):
        if not self._meshes:
            return
        index = max(0, min(index, len(self._meshes) - 1))
        self._current_index = index
        mesh = self._meshes[index]
        # In-place update of the one persistent actor added in _finish_build:
        # shallow_copy swaps this frame's pre-extracted geometry into the
        # actor's input dataset and bumps its MTime, so pyvista's live
        # smooth-shading pipeline and the mapper re-execute on render().
        # No remove_actor()/add_mesh() here, ever -- destroying and
        # re-adding the actor each frame is what flickered. A fully burned-
        # through frame swaps in an empty grid, which simply renders as
        # nothing while the actor (and the camera) stay untouched.
        if self._display_mesh is not None:
            if mesh is not None and mesh.n_points > 0:
                self._display_mesh.shallow_copy(mesh)
            else:
                self._display_mesh.shallow_copy(pv.UnstructuredGrid())
        self.plotter.render()

        self.slider.blockSignals(True)
        self.slider.setValue(index)
        self.slider.blockSignals(False)
        times = self._caches[0].times if self._caches else []
        t = times[index] if index < len(times) else 0.0
        self.time_label.setText(f"t = {t:.3f} s   frame {index + 1}/{len(self._meshes)}")

    # --- export ---

    def burn_duration(self):
        """Simulated seconds the cached frames span (0.0 if nothing cached)."""
        if not self._caches or len(self._caches[0]) < 2:
            return 0.0
        times = self._caches[0].times
        return float(times[-1] - times[0])

    def export_animation(self):
        """Write the burnback out as a video.

        The frames are re-rendered from SIMULATED TIME, not replayed one-per-
        macro-step: the user picks how many seconds of video the burn should
        take, and animation.phi_at interpolates the level set onto that grid. It
        used to write exactly one frame per macro step at a fixed 30 fps, which
        made the playback speed `30 * dt_macro` -- 1.45x real time on the
        defaults, so the last fifth of the burn flew past in a fifth of a second
        and the video looked like it ended before burnout. It did not; it was
        just too fast to see.
        """
        if not self._meshes:
            QMessageBox.information(self, "Export video",
                                    "Run a simulation first, then export.")
            return
        burn = self.burn_duration()
        duration, ok = QInputDialog.getDouble(
            self, "Export animation",
            f"The burn takes {burn:.2f} s.\n"
            f"Video length (s) — the same value plays it back in real time\n"
            f"(+{animation.END_HOLD_SECONDS:.1f} s hold on the burnout frame):",
            value=round(burn, 2) or 1.0, minValue=0.2, maxValue=120.0, decimals=2)
        if not ok:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export animation", "burnback.mp4",
            "MP4 video (*.mp4);;Animated GIF (*.gif)")
        if not path:
            return

        was_playing = self._play_timer.isActive()
        self._play_timer.stop()
        self.play_button.setText("Play")

        times = animation.export_times(self._caches[0], duration)
        progress = QProgressDialog("Rendering frames...", "Cancel", 0,
                                   len(times), self)
        progress.setWindowModality(Qt.WindowModality.WindowModal)
        try:
            meshes = []
            for i, t in enumerate(times):
                progress.setValue(i)
                if progress.wasCanceled():
                    return
                meshes.append(self._merged_mesh(
                    [animation.phi_at(c, t) for c in self._caches]))
            progress.setValue(len(times))
            # Hold the burnout state so the end of the burn is actually
            # visible -- otherwise the frame everything was heading toward
            # is on screen for one frame period (user-gate feedback).
            meshes = animation.hold_last(meshes)
            animation.export_meshes(
                meshes, path, fps=animation.EXPORT_FPS,
                camera_position=self.plotter.camera_position)
            QMessageBox.information(
                self, "Export video",
                f"Saved {len(meshes)} frames ({duration:.2f} s at "
                f"{animation.EXPORT_FPS} fps, {burn / duration:.2f}x real time, "
                f"+{animation.END_HOLD_SECONDS:.1f} s end hold)\nto {path}")
        except Exception as exc:  # surface ffmpeg-missing / write errors cleanly
            QMessageBox.warning(self, "Export failed", str(exc))
        finally:
            progress.close()
            if was_playing:
                self._play_timer.start()
                self.play_button.setText("Pause")
        return Path(path)

    # --- helpers ---

    def _set_controls_enabled(self, enabled):
        self.play_button.setEnabled(enabled)
        self.slider.setEnabled(enabled)
        self.export_button.setEnabled(enabled)

    def _show_status(self, text):
        self.plotter.add_text(text, name="status", position="upper_left", font_size=10)
        self.plotter.render()

    def _remove_status(self):
        if "status" in self.plotter.renderer.actors:
            self.plotter.remove_actor("status")
