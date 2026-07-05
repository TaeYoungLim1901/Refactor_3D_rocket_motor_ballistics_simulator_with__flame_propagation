import numpy as np
import pytest

from rocket_sim import burn_rate, quasi1d


def test_cumulative_mass_flux_matches_manual_reference():
    pb = np.array([1.0, 2.0, 0.0, 3.0])
    area = np.array([0.01, 0.01, 0.01, 0.01])
    r = np.array([0.005, 0.005, 0.005, 0.005])
    dz = 0.01
    rho_p = 1000.0

    g = quasi1d._cumulative_mass_flux(pb, area, r, rho_p, dz)

    mdot_local = rho_p * r * pb * dz
    expected_upstream = np.concatenate(([0.0], np.cumsum(mdot_local)[:-1]))
    expected_g = expected_upstream / area
    assert np.allclose(g, expected_g)


def test_zero_perimeter_gives_zero_flux_and_base_rate_only():
    nz = 6
    pb = np.zeros(nz)
    area = np.full(nz, 0.001)
    p_lumped = 3.0e6
    dz = 0.01

    r_local, g_local, p_local = quasi1d.compute_local_burn_rate_profile(pb, area, p_lumped, dz)

    assert np.allclose(g_local, 0.0)
    r0 = burn_rate.burn_rate_m_per_s(p_lumped)
    assert np.allclose(r_local, r0)
    assert np.allclose(p_local, p_lumped)  # no flux anywhere -> no gradient


def test_erosive_term_increases_rate_when_flux_is_large():
    nz = 8
    pb = np.full(nz, 0.05)
    area_small = np.full(nz, 1.0e-5)  # narrow port -> high mass flux
    area_large = np.full(nz, 1.0e-2)  # wide port -> low mass flux
    p_lumped = 3.0e6
    dz = 0.01

    r_small_port, g_small_port, _ = quasi1d.compute_local_burn_rate_profile(pb, area_small, p_lumped, dz)
    r_large_port, g_large_port, _ = quasi1d.compute_local_burn_rate_profile(pb, area_large, p_lumped, dz)

    assert g_small_port[-1] > g_large_port[-1]
    assert r_small_port[-1] > r_large_port[-1]


def test_alpha_zero_disables_erosive_term():
    nz = 6
    pb = np.full(nz, 0.05)
    area = np.full(nz, 1.0e-5)
    p_lumped = 3.0e6
    dz = 0.01

    r_local, g_local, p_local = quasi1d.compute_local_burn_rate_profile(
        pb, area, p_lumped, dz, alpha=0.0)

    r0_profile = burn_rate.burn_rate_m_per_s(p_local)
    assert np.allclose(r_local, r0_profile)


def test_pressure_anchored_at_aft_end_and_monotonic_head_to_aft():
    nz = 10
    pb = np.full(nz, 0.05)
    area = np.full(nz, 1.0e-4)
    p_lumped = 4.0e6
    dz = 0.01

    r_local, g_local, p_local = quasi1d.compute_local_burn_rate_profile(pb, area, p_lumped, dz)

    assert p_local[-1] == pytest.approx(p_lumped, rel=1e-9)
    assert np.all(np.diff(p_local) <= 1e-9)  # non-increasing head(index 0) -> aft(index -1)
    assert np.all(p_local >= p_lumped - 1e-6)


def test_g_is_zero_at_closed_head_end():
    nz = 5
    pb = np.full(nz, 0.05)
    area = np.full(nz, 1.0e-4)
    p_lumped = 2.0e6
    dz = 0.01

    _, g_local, _ = quasi1d.compute_local_burn_rate_profile(pb, area, p_lumped, dz)
    assert g_local[0] == pytest.approx(0.0, abs=1e-9)
