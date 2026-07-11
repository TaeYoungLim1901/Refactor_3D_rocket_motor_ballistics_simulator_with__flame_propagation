"""fileio/eng.py and fileio/csv_export.py (Step 5.5), headless.

The .eng conventions are openMotor's (pinned clone, engExporter.py): header
field order, the trailing zero-thrust point, the +0.01 N bump at t=0, the two
';' terminator lines. The one deliberate departure -- decimation to <= 32
real samples with the peak kept -- is pinned here too.
"""

import math

import pytest

from rocket_sim.fileio import csv_export, eng


# -- designation ---------------------------------------------------------------

@pytest.mark.parametrize("impulse,letters", [
    (1.0, "N/A"),          # below every class
    (2.0, "A"),
    (2.4, "A"),
    (2.5, "B"),            # openMotor sends an exact boundary UP a class
    (2.6, "B"),
    (639.9, "I"),
    (641.0, "J"),
    (10239.0, "M"),
])
def test_impulse_class_letters(impulse, letters):
    assert eng.impulse_letters(impulse) == letters


def test_designation_is_letter_plus_average_force():
    assert eng.designation(700.0, 450.4) == "J450"
    assert eng.designation(0.5, 10.0) == "N/A"


# -- decimation ------------------------------------------------------------------

def test_short_curves_pass_through_untouched():
    t, f = [0.0, 0.1, 0.2], [0.0, 5.0, 0.0]
    assert eng.decimate_thrust_curve(t, f) == (t, f)


def test_decimation_keeps_ends_and_peak_within_the_budget():
    n = 500
    t = [i * 0.01 for i in range(n)]
    # a narrow spike between uniform sample points: naive striding drops it
    f = [1.0] * n
    f[137] = 99.0
    dt, df = eng.decimate_thrust_curve(t, f, max_points=32)
    assert len(dt) == len(df) <= 32
    assert dt[0] == t[0] and dt[-1] == t[-1]
    assert max(df) == 99.0                      # the peak survived
    assert dt == sorted(dt)                     # still a time series
    assert all(x in t for x in dt)              # real samples, no interpolation


# -- eng text ---------------------------------------------------------------------

def test_eng_block_matches_openmotor_conventions():
    text = eng.eng_text(
        "J450", 0.075, 0.42, 1.2345678, 1.0, "rocket_sim",
        time=[0.0, 0.5, 1.0], force=[0.0, 450.0, 20.0])
    lines = text.splitlines()
    # header: designation, mm diameter, mm length, P, prop kg, total kg, maker
    assert lines[0] == "J450 75.0 420.0 P 1.234568 2.234568 rocket_sim"
    assert lines[1] == "0.0 0.01"               # t=0 bumped off zero thrust
    assert lines[2] == "0.5 450.0"
    assert lines[3] == "1.0 20.0"
    assert lines[4] == "1.01 0.0"               # appended zero-thrust point
    assert lines[5] == ";" and lines[6] == ";"


def test_a_curve_already_ending_at_zero_gets_no_extra_point():
    text = eng.eng_text("A1", 0.02, 0.1, 0.01, 0.0, "x",
                        time=[0.0, 0.2, 0.4], force=[0.0, 2.0, 0.0])
    data_lines = [l for l in text.splitlines() if l and l != ";"][1:]
    assert len(data_lines) == 3


def test_eng_save_appends(tmp_path):
    path = tmp_path / "motors.eng"
    kwargs = dict(name="A1", diameter_m=0.02, length_m=0.1,
                  prop_mass_kg=0.01, hardware_mass_kg=0.0, manufacturer="x",
                  time=[0.0, 0.2], force=[1.0, 0.0])
    eng.save(path, **kwargs)
    eng.save(path, append=True, **kwargs)
    assert path.read_text().count("A1 ") == 2


# -- csv --------------------------------------------------------------------------

_CHANNELS = {
    "time": [0.0, 0.1, 0.2],
    "pressure": [1.0e5, 2.0e6, 3.0e6],
    "force": [0.0, 10.0, 20.0],
    "mass": [[0.5, 0.4], [0.4, 0.3], [0.3, 0.2]],
    "web": [[0.01, 0.02], [0.008, 0.018], [0.006, 0.016]],
}


def test_the_whole_table_exports_with_units_and_grain_columns():
    text = csv_export.channels_csv(_CHANNELS)
    lines = text.splitlines()
    assert lines[0] == ("time(s),pressure(Pa),force(N),"
                        "mass(kg)(G1),mass(kg)(G2),web(m)(G1),web(m)(G2)")
    assert len(lines) == 4
    assert lines[1].split(",")[0] == "0.0"
    assert lines[2].split(",")[3] == "0.4"      # mass G1 at sample 1


def test_channel_and_grain_selection():
    text = csv_export.channels_csv(_CHANNELS, include=["mass"], grains=[1])
    lines = text.splitlines()
    assert lines[0] == "time(s),mass(kg)(G2)"   # time is always first
    assert lines[1] == "0.0,0.4"


def test_time_is_exported_exactly_once_even_if_asked_for():
    text = csv_export.channels_csv(_CHANNELS, include=["time", "force"])
    assert text.splitlines()[0] == "time(s),force(N)"


def test_grain_count_sees_scalar_only_tables():
    assert csv_export.grain_count({"time": [0.0], "force": [1.0]}) == 0
    assert csv_export.grain_count(_CHANNELS) == 2


def test_save_round_trips(tmp_path):
    path = tmp_path / "run.csv"
    csv_export.save(path, _CHANNELS, include=["pressure"])
    assert path.read_text().splitlines()[0] == "time(s),pressure(Pa)"
