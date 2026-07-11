"""Propellant characterization from static-test data (Step 6.1).

Analysis only: everything here consumes measured series plus the motor's own
constants and produces fitted numbers. No engine imports this module, so a
characterization can never move a golden.

Two standard methods (MASTER_PLAN section on 6.1):

* MULTI-TEST -- each test contributes one (P_avg, r_avg) point, with
  r_avg = W_total / t_burn known from the grain and the burn time. Two or
  more points fit Saint-Robert r = a P^n by least squares in log space.

* SINGLE-TEST (pressure integration) -- from one measured Pc(t) and the
  grain's Ab(w), the quasi-steady mass balance

      rho_p Ab(w) r = Cd Pc At / (eta_cstar c*_ideal)

  gives r(t) pointwise; integrating dw = r dt walks Ab along, producing
  (Pc, r) samples across the whole pressure sweep of one burn, which then
  regress like the multi-test points. This is the same chain our engines run
  forward (`mass_flow_out = cd*pc*at/c_star`, c_star = eta*c*_ideal), run
  backward.

The c* efficiency comes first and independently:

      eta_cstar = (At * integral(Pc dt) / m_p) / c*_ideal

with m_p the MEASURED loaded mass -- the classic definition (Sutton, 16th-ish
eq. 5-21; openMotor has no equivalent, its eta is fixed at 1).

Everything is SI: a in (m/s)/Pa^n. GUI dialogs convert at the glass.
"""

import math
from dataclasses import dataclass

from rocket_sim.fileio.testdata import burn_window, trapezoid


@dataclass
class SaintRobertFit:
    a: float                # (m/s)/Pa^n
    n: float
    r_squared: float        # in log space, where the fit was done
    p_min: float            # Pa; the pressure range the fit actually saw
    p_max: float
    samples: int


def fit_saint_robert(pressures, rates):
    """Least squares on ln r = ln a + n ln P. Non-positive samples are
    excluded (they carry no log-space information); fewer than two distinct
    pressures raise, since n would be undetermined."""
    points = [(p, r) for p, r in zip(pressures, rates) if p > 0.0 and r > 0.0]
    if len(points) < 2 or len({p for p, _ in points}) < 2:
        raise ValueError("need at least two samples at distinct pressures")
    lp = [math.log(p) for p, _ in points]
    lr = [math.log(r) for _, r in points]
    m = len(points)
    mean_p = sum(lp) / m
    mean_r = sum(lr) / m
    sxx = sum((x - mean_p) ** 2 for x in lp)
    sxy = sum((x - mean_p) * (y - mean_r) for x, y in zip(lp, lr))
    n = sxy / sxx
    ln_a = mean_r - n * mean_p
    ss_res = sum((y - (ln_a + n * x)) ** 2 for x, y in zip(lp, lr))
    ss_tot = sum((y - mean_r) ** 2 for y in lr)
    r_squared = 1.0 if ss_tot == 0.0 else 1.0 - ss_res / ss_tot
    return SaintRobertFit(
        a=math.exp(ln_a), n=n, r_squared=r_squared,
        p_min=min(p for p, _ in points), p_max=max(p for p, _ in points),
        samples=m)


def cstar_efficiency(time, pressure, throat_area, prop_mass, c_star_ideal):
    """eta_cstar = (At * int(Pc dt) / m_p) / c*_ideal, integrated over the
    whole record -- every pascal-second ejected mass through the throat."""
    if prop_mass <= 0.0:
        raise ValueError("propellant mass must be positive")
    c_star_delivered = throat_area * trapezoid(time, pressure) / prop_mass
    return c_star_delivered / c_star_ideal


def single_test_rates(time, pressure, burning_area, *, throat_area, cd,
                      rho_p, c_star_ideal, eta_cstar, threshold=0.05):
    """(pressures, rates, web_total) from one measured Pc(t).

    `burning_area(w)` is the grain stack's Ab at web w (regression2d objects
    compose directly). The walk runs over the burn window only (the blowdown
    tail has no burning surface to attribute mass to) with explicit Euler on
    dw = r dt -- the same discretization the 0D engine uses forward, so a
    synthetic motor round-trips exactly on the same grid. Stops early if Ab
    reaches zero (the data outlived the propellant)."""
    i0, i1 = burn_window(time, pressure, threshold)
    denominator = eta_cstar * c_star_ideal * rho_p
    web = 0.0
    pressures, rates = [], []
    for k in range(i0, i1 + 1):
        ab = burning_area(web)
        if ab <= 0.0:
            break
        r = cd * pressure[k] * throat_area / (denominator * ab)
        pressures.append(pressure[k])
        rates.append(r)
        if k < i1:
            web += r * (time[k + 1] - time[k])
    return pressures, rates, web


def multi_test_point(p_avg, web_total, burn_time):
    """One (P_avg, r_avg) fit point from one test: the whole web over the
    whole burn."""
    if burn_time <= 0.0 or web_total <= 0.0:
        raise ValueError("web and burn time must be positive")
    return p_avg, web_total / burn_time


def average_pressure(time, pressure, threshold=0.05):
    """(p_avg, t_burn) over the burn window: the time-average pressure and
    the window length -- the P̄ and t_b a multi-test row wants."""
    i0, i1 = burn_window(time, pressure, threshold)
    t_burn = time[i1] - time[i0]
    if t_burn <= 0.0:
        raise ValueError("the burn window is a single sample")
    return trapezoid(time, pressure, i0, i1) / t_burn, t_burn
