"""Video time is not the physics timestep (8.1 gate follow-up).

The exporter used to write exactly one frame per macro step at a fixed 30 fps,
which made the playback speed `30 * dt_macro` -- an accident of a PHYSICS
parameter. On the defaults that is 1.45x real time, so a 2.5 s burn became a
1.7 s video and the last fifth of it went by in a fifth of a second: the gate
report was "the mp4 ends before combustion finishes". It did not. It was too
fast to see.

Two separate defects, fixed together:
  * duration is now chosen in SIMULATED time and phi is interpolated onto that
    grid (`phi_at`), so stretching the video adds distinct states rather than
    just holding frames.
  * EXPORT_FPS is 25, not 30. A GIF stores frame delays in CENTISECONDS, so
    1/30 s = 3.33 cs cannot be represented and every writer rounds it -- that
    rounding IS the "choppy" in the gate report. 1/25 s = 4 cs exactly.
"""

import math

import numpy as np
import pytest

from rocket_sim import animation


def _cache(times, values):
    """A FrameCache whose phi is a constant field of `values[i]` -- so a linear
    interpolation is trivially checkable."""
    cache = animation.FrameCache()
    for t, v in zip(times, values):
        cache.add(np.full((2, 2, 2), float(v), dtype=np.float32), t)
    return cache


def test_export_fps_has_an_exact_gif_delay():
    """GIF delays are centiseconds. A frame rate that does not divide 100 gets
    rounded, unevenly, and that is what judders."""
    assert 100 % animation.EXPORT_FPS == 0


def test_phi_at_interpolates_between_macro_steps():
    cache = _cache([0.0, 0.1, 0.2], [0.0, 10.0, 20.0])
    assert animation.phi_at(cache, 0.05)[0, 0, 0] == pytest.approx(5.0)
    assert animation.phi_at(cache, 0.15)[0, 0, 0] == pytest.approx(15.0)
    # exactly on a cached sample
    assert animation.phi_at(cache, 0.1)[0, 0, 0] == pytest.approx(10.0)


def test_phi_at_clamps_outside_the_cached_span():
    cache = _cache([1.0, 2.0], [5.0, 7.0])
    assert animation.phi_at(cache, 0.0)[0, 0, 0] == pytest.approx(5.0)
    assert animation.phi_at(cache, 9.0)[0, 0, 0] == pytest.approx(7.0)


def test_phi_at_survives_a_repeated_timestamp():
    """Blowdown can hand back the same t twice; that must not divide by zero."""
    cache = _cache([0.0, 0.5, 0.5, 1.0], [0.0, 1.0, 1.0, 2.0])
    assert math.isfinite(float(animation.phi_at(cache, 0.5)[0, 0, 0]))


def test_export_times_cover_the_whole_burn_at_the_requested_length():
    cache = _cache(np.linspace(0.0, 2.5, 52), np.zeros(52))

    real_time = animation.export_times(cache, duration=2.5)
    assert len(real_time) == round(2.5 * animation.EXPORT_FPS)
    assert real_time[0] == pytest.approx(0.0)
    assert real_time[-1] == pytest.approx(2.5)      # the burn is never truncated

    # A longer video covers the SAME simulated span with MORE distinct frames --
    # it must not pad the end with a frozen tail, and it must not cut the burn.
    slow = animation.export_times(cache, duration=10.0)
    assert len(slow) == round(10.0 * animation.EXPORT_FPS)
    assert slow[0] == pytest.approx(0.0)
    assert slow[-1] == pytest.approx(2.5)
    assert len(slow) > len(real_time)


def test_a_longer_video_yields_more_distinct_states_not_held_frames():
    """The point of interpolating: stretching must add information, not repeat
    it. Holding frames is what stutters."""
    cache = _cache(np.linspace(0.0, 1.0, 6), np.linspace(0.0, 50.0, 6))
    values = [float(animation.phi_at(cache, t)[0, 0, 0])
              for t in animation.export_times(cache, duration=4.0)]
    assert len(set(values)) > len(cache)            # more states than macro steps
    assert values == sorted(values)                 # and monotone in time


def test_a_single_frame_cache_does_not_explode():
    cache = _cache([0.0], [1.0])
    assert animation.export_times(cache, duration=3.0) == [0.0]


def test_hold_last_freezes_the_burnout_frame():
    """The exported video must not end ON the burnout frame -- the state the
    whole burn was heading toward would be visible for one frame period.
    hold_last appends END_HOLD_SECONDS worth of repeats of the final frame."""
    frames = ["f0", "f1", "f2"]
    held = animation.hold_last(frames, seconds=1.5, fps=25)
    assert held[:3] == frames
    assert held[3:] == ["f2"] * round(1.5 * 25)
    # the repeats are the same OBJECT -- no re-extraction cost
    assert all(f is frames[2] for f in held[3:])


def test_hold_last_edge_cases():
    assert animation.hold_last([], seconds=1.5, fps=25) == []
    assert animation.hold_last(["only"], seconds=0.0, fps=25) == ["only"]


def test_frame_index_at_maps_simulated_time_to_the_covering_frame():
    """The live transport's clock: wall time -> simulated time -> frame. One
    frame per timer tick, which this replaces, played at `timer_fps *
    dt_macro` -- the export bug all over again, on screen."""
    times = [0.0, 0.1, 0.2, 0.3]
    assert animation.frame_index_at(times, -1.0) == 0     # clamp low
    assert animation.frame_index_at(times, 0.05) == 0     # mid-step holds
    assert animation.frame_index_at(times, 0.1) == 1      # exact boundary
    assert animation.frame_index_at(times, 0.25) == 2
    assert animation.frame_index_at(times, 9.0) == 3      # clamp high
    assert animation.frame_index_at([], 1.0) == 0         # empty cache
