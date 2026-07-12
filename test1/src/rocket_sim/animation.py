"""Off-thread frame caching and lag-free animation playback/export.

Rationale (requirement 4): on a pure-CPU machine, extracting and rendering the
3D burnback volume every physics step (the clip_scalar solid-volume mesh, see
viewer.phi_to_solid_volume) is far more expensive than the narrow-band level-
set step itself, so rendering inline with the simulation loop drops frames and
stalls the whole run. This module keeps the two pipelines strictly separate:

  * During the run the caller only *caches* the raw phi field per step (cheap
    memory copy, no VTK work) -- see FrameCache.
  * After the run terminates, the cached phi fields are turned into meshes
    once (build_meshes) and then replayed by shallow-copying each pre-built
    mesh into one persistent actor's dataset (never re-adding actors per
    frame, which flickers), so playback is a smooth >= 30 FPS animation
    regardless of how slow the physics was.
  * export_meshes writes the same pre-built meshes to an .mp4 or .gif.

Everything here is deliberately Qt-free so it is unit-testable headless; the
GUI glue (play/pause/slider widgets, the QTimer playback clock) lives in
gui/viz_panel.py and only calls into this module.
"""

import bisect
import os
from dataclasses import dataclass, field

import numpy as np

from rocket_sim.viewer import phi_to_solid_volume

MOVIE_EXTS = (".mp4", ".mov", ".avi", ".mkv")
GIF_EXTS = (".gif",)

# A GIF stores each frame's delay in CENTISECONDS, so only frame rates that
# divide 100 survive the round trip. 30 fps is 3.33 cs, which every writer has
# to round -- and that rounding is itself the judder. 25 fps is 4 cs exactly,
# and is fine for H.264 too.
EXPORT_FPS = 25

# Exported videos hold the final (burnout) frame this long. Without it the
# video ends on the very frame the grain finishes -- physically correct and
# visually useless: the state the whole burn was heading toward is on screen
# for 40 ms. User-gate feedback, deliberate.
END_HOLD_SECONDS = 1.5


@dataclass
class FrameCache:
    """In-memory cache of (phi, t) snapshots recorded during a simulation run.

    phi is stored as a float32 copy: the level-set field is only ever needed
    at fp32 accuracy for *rendering* (the physics keeps its own fp64 field),
    and fp32 halves the cache footprint, which matters across the ~hundreds of
    frames a multi-second run produces. Recording is O(copy) with no VTK/mesh
    work, so it does not perturb the physics-loop cadence.
    """

    phis: list = field(default_factory=list)
    times: list = field(default_factory=list)

    def __len__(self):
        return len(self.phis)

    def clear(self):
        self.phis.clear()
        self.times.clear()

    def add(self, phi, t):
        self.phis.append(np.ascontiguousarray(phi, dtype=np.float32))
        self.times.append(float(t))


def frame_to_mesh(phi, dx, dy, dz, origin=(0.0, 0.0, 0.0), outer_radius=None):
    """Extract one cached phi field's solid unburned-propellant volume as a
    render-ready mesh (thin wrapper over viewer.phi_to_solid_volume so the
    playback path and the standalone viewer share the exact same extraction).
    Returns None if nothing solid remains."""
    return phi_to_solid_volume(phi, dx, dy, dz, origin=origin, outer_radius=outer_radius)


def phi_at(cache, t):
    """The level-set field at SIMULATED time `t`, linearly interpolated between
    the cached macro steps.

    This exists because video time and `dt_macro` are different things and had
    been silently welded together: one cached frame per macro step, written at a
    fixed 30 fps, makes the playback speed exactly `30 * dt_macro` -- 1.45x on
    the defaults. The speed of the animation was an accident of a physics
    parameter.

    Interpolating is not a cosmetic trick. The front advances by `phi -= r*dt`,
    so across one macro step (typically half a cell of travel) phi is very nearly
    linear in t, and the zero level of `(1-a)*phi0 + a*phi1` lands between the
    two fronts, monotonically. Without it, stretching a 52-frame burn over a
    longer video can only HOLD each frame, which stutters -- the count of
    DISTINCT states is what makes motion look smooth, and dt_macro is chosen for
    the physics, not for the eye.
    """
    times = cache.times
    if not times:
        raise ValueError("empty frame cache")
    if t <= times[0]:
        return cache.phis[0]
    if t >= times[-1]:
        return cache.phis[-1]
    i = bisect.bisect_right(times, t) - 1
    t0, t1 = times[i], times[i + 1]
    if t1 <= t0:                       # guard: blowdown can repeat a timestamp
        return cache.phis[i]
    a = (t - t0) / (t1 - t0)
    return (1.0 - a) * cache.phis[i] + a * cache.phis[i + 1]


def export_times(cache, duration, fps=EXPORT_FPS):
    """The simulated times to render so that `duration` seconds of video cover
    the whole cached burn. `duration` equal to the cached span is real time."""
    if len(cache) < 2:
        return list(cache.times)
    n = max(2, int(round(duration * fps)))
    return list(np.linspace(cache.times[0], cache.times[-1], n))


def hold_last(frames, seconds=END_HOLD_SECONDS, fps=EXPORT_FPS):
    """`frames` plus `seconds` worth of repeats of the final one -- the frozen
    end-card of an exported video. Repeating the OBJECT is deliberate: the
    held meshes cost no re-extraction, and both writers handle consecutive
    identical frames fine (a GIF may merge them into one longer delay, which
    is the same thing on screen)."""
    frames = list(frames)
    if not frames or seconds <= 0.0:
        return frames
    return frames + [frames[-1]] * int(round(seconds * fps))


def frame_index_at(times, t):
    """Index of the cached frame on display at simulated time `t`: the last
    frame whose timestamp is <= t, clamped to the ends.

    This is the live-playback counterpart of `export_times`: the transport
    maps WALL-CLOCK elapsed time onto simulated time and asks which frame
    that is, instead of advancing one frame per timer tick -- which made the
    on-screen playback speed `timer_fps * dt_macro`, the same
    physics-parameter accident the export path had.
    """
    if not times:
        return 0
    return max(0, min(bisect.bisect_right(times, t) - 1, len(times) - 1))


def build_meshes(cache, dx, dy, dz, origin=(0.0, 0.0, 0.0), outer_radius=None,
                 progress=None):
    """Extract meshes for every frame in a FrameCache (or a plain list of phi
    arrays). Returns a list aligned with the cache (entries may be None where a
    frame is fully burned through). `progress`, if given, is called as
    progress(i_done, n_total) after each frame -- the GUI uses it to drive a
    "building animation" read-out; headless callers pass None."""
    phis = cache.phis if isinstance(cache, FrameCache) else list(cache)
    n = len(phis)
    meshes = []
    for i, phi in enumerate(phis):
        meshes.append(frame_to_mesh(phi, dx, dy, dz, origin=origin, outer_radius=outer_radius))
        if progress is not None:
            progress(i + 1, n)
    return meshes


# 720x544, not 720x540: H.264 encodes in 16x16 macroblocks, and ffmpeg silently
# RESAMPLES any dimension that is not a multiple of 16 (540 -> 544), so the .mp4
# would not be the frames we rendered. Both axes divide by 16 here, so the
# exported video is pixel-exact.
_EXPORT_WINDOW = (720, 544)


def export_meshes(meshes, path, fps=30, camera_position=None, background="white",
                  color="tan", window_size=_EXPORT_WINDOW):
    """Write a sequence of pre-built meshes to an animation file (.gif or .mp4)
    using an off-screen pyvista plotter. Returns the written path.

    .gif works from imageio alone (always available with pyvista). .mp4 (and
    the other MOVIE_EXTS) additionally needs the `imageio-ffmpeg` package /
    an ffmpeg binary; if that is missing a RuntimeError with an actionable
    message is raised rather than a bare ImportError, so the GUI can surface
    "install imageio-ffmpeg or export a .gif instead" and fall back cleanly.

    camera_position, if given (e.g. the live view's current camera), fixes the
    viewpoint; otherwise a stable one is derived from the first frame.
    """
    import pyvista as pv

    path = str(path)
    ext = os.path.splitext(path)[1].lower()
    if ext not in MOVIE_EXTS + GIF_EXTS:
        raise ValueError(f"unsupported animation extension {ext!r}; use .gif or .mp4")
    if not meshes:
        raise ValueError("no frames to export")

    if ext in MOVIE_EXTS:
        # Deterministic pre-check: without imageio-ffmpeg installed, imageio
        # silently misresolves ".mp4" to an unrelated writer (e.g. tifffile)
        # and only blows up mid-write with an opaque TypeError. Fail early and
        # clearly instead so the GUI can offer "export a .gif instead".
        try:
            import imageio_ffmpeg  # noqa: F401
        except ImportError as exc:
            raise RuntimeError(
                "MP4 export requires the 'imageio-ffmpeg' package (and an "
                "ffmpeg binary). Install it, or export a .gif instead."
            ) from exc

    plotter = pv.Plotter(off_screen=True, window_size=list(window_size))
    plotter.set_background(background)
    try:
        if ext in GIF_EXTS:
            plotter.open_gif(path, fps=fps)
        else:
            plotter.open_movie(path, framerate=fps)

        # One persistent dataset + one actor for the whole export, added
        # OUTSIDE the frame loop -- never plotter.clear()/add_mesh() per
        # frame (destroying and re-adding the actor every frame is the
        # flicker/churn this replaces). Each frame is shallow-copied into
        # the actor's input dataset in place, which bumps its MTime so the
        # smooth-shading pipeline re-executes with the new geometry.
        first = next((m for m in meshes if m is not None and m.n_points > 0), None)
        display = None
        if first is not None:
            display = type(first)()
            display.shallow_copy(first)
            plotter.add_mesh(display, color=color, smooth_shading=True,
                             reset_camera=False)

        # Fix the camera once, before any frame is written: the caller's
        # viewpoint if given, else a single reset framing the first
        # renderable (largest-extent, least-burned) mesh. It is never
        # touched again inside the loop, so the video cannot jump or
        # re-zoom as the grain is consumed.
        if camera_position is not None:
            plotter.camera_position = camera_position
        elif display is not None:
            plotter.reset_camera()
            # Pin the derived view by assigning it back: reset_camera()
            # alone does not mark the camera as user-set, so pyvista would
            # otherwise replace it with its default (isometric) view on the
            # first write_frame render. The assignment sets the user-set
            # flag -- same fixed head-on framing the old per-export captured
            # camera produced, now guaranteed for every frame.
            plotter.camera_position = plotter.camera_position

        for mesh in meshes:
            if display is not None:
                if mesh is not None and mesh.n_points > 0:
                    display.shallow_copy(mesh)
                else:
                    # fully burned through: an empty grid renders as nothing
                    display.shallow_copy(type(display)())
            plotter.write_frame()
    finally:
        plotter.close()
    return path
