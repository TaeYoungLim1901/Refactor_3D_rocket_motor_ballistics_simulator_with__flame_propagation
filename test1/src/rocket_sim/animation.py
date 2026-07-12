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

import os
from dataclasses import dataclass, field

import numpy as np

from rocket_sim.viewer import phi_to_solid_volume

MOVIE_EXTS = (".mp4", ".mov", ".avi", ".mkv")
GIF_EXTS = (".gif",)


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
