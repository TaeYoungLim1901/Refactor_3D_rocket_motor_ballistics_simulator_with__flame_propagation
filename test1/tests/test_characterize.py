"""ext/characterize.py + fileio/testdata.py (Step 6.1), headless.

The load-bearing test is the single-test round trip: a synthetic motor is
built from the SAME quasi-steady closure the method inverts --

    Pc(w) = (eta rho c* a Ab(w) / (Cd At)) ** (1/(1-n))     (Kn closure)
    dw/dt = a Pc^n                                          (Saint-Robert)

walked with explicit Euler on a fixed grid. single_test_rates uses the same
Euler form, so on the same grid its web trajectory is identical and the
recovered (Pc, r) samples lie EXACTLY on r = a Pc^n: the fit must return the
true (a, n) to near round-off, not to a loose engineering tolerance.
"""

import math

import pytest

from rocket_sim import grain_shapes
from rocket_sim.ext import characterize
from rocket_sim.fileio import testdata
from rocket_sim.regression2d import regression_for

# a real KNSB-scale ballistic law and BATES, SI throughout
A_TRUE = 5.13e-3 / (1.0e6 ** 0.32)      # (m/s)/Pa^n
N_TRUE = 0.32
RHO = 1750.0
CSTAR = 885.0
ETA = 0.95
CD = 1.0
AT = math.pi / 4.0 * 0.008**2


def _bates_regression():
    return regression_for("bates", grain_shapes.BatesGrainParams(
        outer_radius=0.030, core_radius=0.010, length=0.100), "Neither")


def _synthetic_burn(dt=2.0e-4):
    """(time, pressure) of the synthetic motor above, plus the true web."""
    reg = _bates_regression()
    exponent = 1.0 / (1.0 - N_TRUE)

    def pc_of(web):
        kn_side = ETA * RHO * CSTAR * A_TRUE * reg.burning_area(web) / (CD * AT)
        return kn_side ** exponent

    time, pressure = [], []
    web, t = 0.0, 0.0
    while reg.web_left(web) > 0.0 and reg.burning_area(web) > 0.0:
        pc = pc_of(web)
        time.append(t)
        pressure.append(pc)
        web += A_TRUE * pc**N_TRUE * dt
        t += dt
    return time, pressure, web


# -- saint-robert fit ---------------------------------------------------------

def test_fit_recovers_an_exact_power_law():
    pressures = [1.0e6, 2.0e6, 4.0e6, 8.0e6]
    rates = [A_TRUE * p**N_TRUE for p in pressures]
    fit = characterize.fit_saint_robert(pressures, rates)
    assert fit.a == pytest.approx(A_TRUE, rel=1e-12)
    assert fit.n == pytest.approx(N_TRUE, rel=1e-12)
    assert fit.r_squared == pytest.approx(1.0)
    assert (fit.p_min, fit.p_max) == (1.0e6, 8.0e6)


def test_fit_refuses_degenerate_input():
    with pytest.raises(ValueError):
        characterize.fit_saint_robert([2.0e6, 2.0e6], [0.006, 0.006])
    with pytest.raises(ValueError):
        characterize.fit_saint_robert([1.0e6], [0.005])


# -- single test ----------------------------------------------------------------

def test_single_test_round_trips_the_true_law():
    time, pressure, web_true = _synthetic_burn()
    reg = _bates_regression()
    pressures, rates, web = characterize.single_test_rates(
        time, pressure, reg.burning_area, throat_area=AT, cd=CD,
        rho_p=RHO, c_star_ideal=CSTAR, eta_cstar=ETA)
    fit = characterize.fit_saint_robert(pressures, rates)
    assert fit.a == pytest.approx(A_TRUE, rel=1e-9)
    assert fit.n == pytest.approx(N_TRUE, rel=1e-9)
    assert fit.r_squared == pytest.approx(1.0)
    # the generator advances the web once more AFTER its last sample; the
    # method stops AT the last sample -- exactly one Euler increment apart
    assert web + rates[-1] * 2.0e-4 == pytest.approx(web_true, rel=1e-9)
    # the fit's validity range is the measured sweep, not an assumption
    assert fit.p_min >= min(pressure) and fit.p_max <= max(pressure)


def test_single_test_stops_at_burnout_instead_of_dividing_by_zero():
    time, pressure, _ = _synthetic_burn()
    # pad the record: the logger kept running after the propellant was gone
    tail = [time[-1] + 0.1 * (k + 1) for k in range(20)]
    time = time + tail
    pressure = pressure + [pressure[-1]] * 20        # stays above threshold
    reg = _bates_regression()
    pressures, rates, _ = characterize.single_test_rates(
        time, pressure, reg.burning_area, throat_area=AT, cd=CD,
        rho_p=RHO, c_star_ideal=CSTAR, eta_cstar=ETA)
    assert len(pressures) == len(rates) < len(time)
    assert all(r > 0.0 for r in rates)


# -- eta_cstar --------------------------------------------------------------------

def test_cstar_efficiency_is_exact_on_a_rectangle():
    """Constant 5 MPa for 2 s through a known throat: the integral is exact,
    so eta comes out exactly as constructed."""
    time = [0.0, 1.0, 2.0]
    pressure = [5.0e6, 5.0e6, 5.0e6]
    m_p = AT * 5.0e6 * 2.0 / (0.9 * CSTAR)     # built so eta = 0.9
    eta = characterize.cstar_efficiency(time, pressure, AT, m_p, CSTAR)
    assert eta == pytest.approx(0.9, rel=1e-12)


# -- multi test -------------------------------------------------------------------

def test_multi_test_points_recover_the_law():
    points = []
    for p_avg in (2.0e6, 4.0e6, 7.0e6):
        r_avg = A_TRUE * p_avg**N_TRUE
        burn_time = 0.015 / r_avg                 # 15 mm of web
        points.append(characterize.multi_test_point(p_avg, 0.015, burn_time))
    fit = characterize.fit_saint_robert(*zip(*points))
    assert fit.a == pytest.approx(A_TRUE, rel=1e-12)
    assert fit.n == pytest.approx(N_TRUE, rel=1e-12)


def test_average_pressure_windows_out_ignition_and_tail():
    time = [0.0, 0.1, 0.2, 1.2, 2.2, 2.3, 2.4]
    pressure = [0.0, 0.01e6, 5.0e6, 5.0e6, 5.0e6, 0.01e6, 0.0]
    p_avg, t_burn = characterize.average_pressure(time, pressure)
    assert t_burn == pytest.approx(2.0)          # 0.2 s .. 2.2 s
    assert p_avg == pytest.approx(5.0e6, rel=1e-12)


# -- table loading ----------------------------------------------------------------

def test_load_table_with_header_and_comments(tmp_path):
    path = tmp_path / "test.csv"
    path.write_text("# static test 42\ntime,Pc (MPa)\n0.0,0.1\n0.5,4.2\n")
    table = testdata.load_table(path)
    assert table.headers == ["time", "Pc (MPa)"]
    assert table.column("Pc (MPa)") == [0.1, 4.2]


def test_load_table_without_header_names_columns(tmp_path):
    path = tmp_path / "test.txt"
    path.write_text("0.0\t1.0\n0.5\t2.0\n")
    table = testdata.load_table(path)
    assert table.headers == ["column 1", "column 2"]
    assert table.columns[1] == [1.0, 2.0]


def test_load_table_refuses_bad_cells(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("t,p\n0.0,1.0\n0.1,oops\n")
    with pytest.raises(ValueError, match="row 2"):
        testdata.load_table(path)


def test_burn_window_brackets_the_burn():
    values = [0.0, 0.2, 6.0, 8.0, 7.0, 0.3, 0.0]
    assert testdata.burn_window([0, 1, 2, 3, 4, 5, 6], values) == (2, 4)
