"""ext/hardware.py (Step 6.3), headless: thin-wall sizing arithmetic."""

import math

import pytest

from rocket_sim.ext import hardware


def test_meop_is_peak_plus_margin():
    assert hardware.meop(7.0e6, 0.10) == pytest.approx(7.7e6)
    assert hardware.meop(7.0e6, 0.0) == 7.0e6


def test_min_wall_is_the_hoop_stress_result():
    # t = P SF r / sigma_y: 7.7 MPa * 1.5 * 30 mm / 276 MPa = 1.2554 mm
    t = hardware.min_wall_thickness(7.7e6, 1.5, 0.030,
                                    hardware.MATERIALS["6061-T6 aluminum"].yield_strength)
    assert t == pytest.approx(7.7e6 * 1.5 * 0.030 / 276.0e6, rel=1e-12)
    assert t == pytest.approx(1.2554e-3, rel=1e-3)


def test_burst_inverts_min_wall():
    material = hardware.MATERIALS["4130 steel (normalized)"]
    t = hardware.min_wall_thickness(10.0e6, 1.0, 0.040, material.yield_strength)
    assert hardware.burst_pressure(t, 0.040, material.yield_strength) == \
        pytest.approx(10.0e6, rel=1e-12)


def test_thin_wall_validity_boundary():
    assert hardware.thin_wall_valid(0.006, 0.060)
    assert not hardware.thin_wall_valid(0.0061, 0.060)


def test_case_tube_mass_is_the_annulus():
    mass = hardware.case_tube_mass(0.060, 0.002, 0.200, 2700.0)
    annulus = math.pi / 4.0 * (0.064**2 - 0.060**2) * 0.200
    assert mass == pytest.approx(annulus * 2700.0, rel=1e-12)


def test_max_grain_od_subtracts_both_annuli():
    assert hardware.max_grain_od(0.060, 0.002, 0.001) == pytest.approx(0.054)


def test_size_case_report_is_self_consistent():
    material = hardware.MATERIALS["6061-T6 aluminum"]
    report = hardware.size_case(7.0e6, material, wall=2.0e-3, margin=0.10,
                                safety_factor=1.5, bore=0.060, length=0.150)
    assert report.meop == pytest.approx(7.7e6)
    assert report.ok           # 2.0 mm > 1.26 mm
    assert report.thin_wall    # 2/60 < 0.1
    assert report.case_mass == pytest.approx(
        hardware.case_tube_mass(0.060, 2.0e-3, 0.150, material.density))

    undersized = hardware.size_case(7.0e6, material, wall=1.0e-3, margin=0.10,
                                    safety_factor=1.5, bore=0.060, length=0.150)
    assert not undersized.ok
