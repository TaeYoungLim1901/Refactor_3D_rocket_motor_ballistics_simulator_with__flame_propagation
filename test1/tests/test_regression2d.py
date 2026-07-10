"""The 0D engine's grain regression: closed forms, the 2D map, and the identity
that ties them together.

Two independent checks run here, and they catch different mistakes:

  * `dV/dw = -A_b(w)`. A burning surface sweeps volume at exactly its own area.
    This is self-consistency: it catches a perimeter that disagrees with the
    face area it is supposed to be the derivative of, without needing any
    reference. It does NOT catch a map that is uniformly the wrong size.
  * The map against a closed form, and against the 3D solver's marching cubes.
    That is accuracy, and it needs an outside answer.
"""

import math

import numpy as np
import pytest

from rocket_sim import geometry
from rocket_sim.grain_shapes import (
    BatesGrainParams, CGrainParams, ConicalGrainParams, DGrainParams,
    EndBurnerGrainParams, FinocylGrainParams, MoonGrainParams,
    RodTubeGrainParams, StarGrainParams, build_grain_sdf, core_boundary_radius)
from rocket_sim.regression2d import (
    BatesRegression, ConicalRegression, EndBurnerRegression,
    GrainRegressionMap, RodTubeRegression, regression_for)

MM = 1.0e-3
_BATES = BatesGrainParams(outer_radius=30 * MM, core_radius=10 * MM, length=100 * MM)
_ROD_TUBE = RodTubeGrainParams(outer_radius=30 * MM, rod_radius=10 * MM,
                               core_radius=20 * MM, length=100 * MM)
_STAR = StarGrainParams(outer_radius=30 * MM, core_radius=8 * MM,
                        point_radius=18 * MM, star_points=6,
                        fillet_radius=1.5 * MM, length=100 * MM)


def _volume_derivative(regression, web, step=1.0e-7):
    return (regression.volume(web + step) - regression.volume(web - step)) / (2 * step)


@pytest.mark.parametrize("inhibited", ["Neither", "Top", "Bottom", "Both"])
def test_bates_sweeps_volume_at_its_own_burning_area(inhibited):
    regression = BatesRegression(_BATES, inhibited)
    for web in np.linspace(1 * MM, 16 * MM, 12):
        burning = regression.burning_area(web)
        assert _volume_derivative(regression, web) == pytest.approx(-burning, rel=1e-8)


def test_rod_and_tube_sweeps_volume_at_its_own_burning_area():
    regression = RodTubeRegression(_ROD_TUBE)
    # Stop short of 10 mm: both the rod and the tube burn out there at once,
    # and the derivative is genuinely discontinuous.
    for web in np.linspace(0.5 * MM, 9 * MM, 12):
        burning = regression.burning_area(web)
        assert _volume_derivative(regression, web) == pytest.approx(-burning, rel=1e-8)


def test_end_burner_sweeps_volume_at_its_own_burning_area():
    regression = EndBurnerRegression(EndBurnerGrainParams(30 * MM, 100 * MM))
    for web in np.linspace(5 * MM, 90 * MM, 8):
        assert _volume_derivative(regression, web) == pytest.approx(
            -regression.burning_area(web), rel=1e-8)


def test_conical_inherits_openmotors_small_angle_approximation():
    """openMotor grows the core radius by w*cos(alpha) where perpendicular
    recession gives w/cos(alpha), so its conical grain is area-inconsistent by
    sin^2(alpha). We reproduce that deliberately (regression2d.ConicalRegression).
    If someone ever corrects it, this test fails and forces a parity decision.
    """
    for aft_radius, half_angle in ((8.5 * MM, math.atan(0.5 * MM / (100 * MM))),
                                   (14 * MM, math.atan(6 * MM / (100 * MM)))):
        params = ConicalGrainParams(outer_radius=30 * MM, forward_core_radius=8 * MM,
                                    aft_core_radius=aft_radius, length=100 * MM)
        regression = ConicalRegression(params, "Neither")
        worst = max(
            abs(_volume_derivative(regression, web) + regression.burning_area(web))
            / regression.burning_area(web)
            for web in np.linspace(1 * MM, 10 * MM, 10))
        # The defect is real and bounded by sin^2(alpha) -- not zero, not larger.
        assert 0.5 * math.sin(half_angle) ** 2 < worst < 1.05 * math.sin(half_angle) ** 2


def test_the_map_reproduces_the_bates_closed_form():
    """MASTER_PLAN 4.1 acceptance: map vs analytic A_b within 0.5%."""
    analytic = BatesRegression(_BATES)
    mapped = GrainRegressionMap("bates", _BATES)
    assert mapped.wall_web == pytest.approx(analytic.wall_web, rel=2e-3)
    for web in (0.0, 1 * MM, 5 * MM, 10 * MM, 15 * MM):
        assert mapped.burning_area(web) == pytest.approx(
            analytic.burning_area(web), rel=5e-3)
        assert mapped.face_area(web) == pytest.approx(
            analytic.face_area(web), rel=5e-3)


def test_the_analytic_seed_beats_a_boolean_mask_at_zero_web():
    """The Step 1.5 lesson in 2D: seeding skfmm with `r - r_core(theta)` puts
    the zero set on the true core wall, where a boolean mask quantizes it to
    whole pixels. At w=0 that is the whole difference between 0.02% and 3%.
    """
    analytic = BatesRegression(_BATES)
    mapped = GrainRegressionMap("bates", _BATES)
    exact = analytic.core_perimeter(0.0)
    assert mapped.core_perimeter(0.0) == pytest.approx(exact, rel=1e-3)


def _star_truth():
    """A_b(0) of the reference star, by quadrature on its own r(theta):
    arclength for the core perimeter, the shoelace integral for the core area.
    Independent of both the map and the 3D solver.
    """
    theta = np.linspace(-math.pi, math.pi, 400_001)
    radius = core_boundary_radius("star", _STAR, theta)
    d_radius = np.gradient(radius, theta)
    perimeter = float(np.trapezoid(np.hypot(radius, d_radius), theta))
    core_area = float(np.trapezoid(0.5 * radius**2, theta))
    face_area = math.pi * _STAR.outer_radius**2 - core_area
    return perimeter, perimeter * _STAR.length + 2 * face_area


def test_star_map_initial_burning_area_matches_analytic_quadrature():
    """MASTER_PLAN 4.1 acceptance. The plan asked for the star map's A_b(0) to
    land within 2% of the 3D solver's marching cubes; quadrature on the star's
    own boundary is the honest reference for both, and the map hits it to 0.03%
    at map_dim=375 and 0.004% at 750.
    """
    perimeter, burning = _star_truth()
    mapped = GrainRegressionMap("star", _STAR)
    assert mapped.core_perimeter(0.0) == pytest.approx(perimeter, rel=1e-3)
    assert mapped.burning_area(0.0) == pytest.approx(burning, rel=1e-3)


def _solver_burning_area(voxel):
    grid = geometry.make_grid_isotropic(_STAR.outer_radius, _STAR.length, voxel)
    x2d, y2d = grid.meshgrid_2d()
    phi = build_grain_sdf("star", _STAR, x2d, y2d, grid.z)
    inhibited = geometry.compute_inhibited_mask(grid, "star", _STAR)
    return geometry.compute_burning_surface_area(
        phi, grid.dx, grid.dy, grid.dz, inhibited_mask=inhibited)


def test_the_3d_initial_burning_area_converges_under_refinement(): #  Step 3.3
    """The 3D initial condition used to be `sdf_from_mask_2d`, an EDT of a
    boolean mask -- the construction `rocket_sim/CLAUDE.md` forbids for
    `reinitialize`. Its zero set was quantized to the voxel grid, so marching
    cubes measured a staircase: A_b(0) read +3.3/+4.3/+4.5/+4.4% at
    1.4/1.0/0.7/0.5 mm. Not merely wrong -- NOT CONVERGENT, which is the part
    that makes a solver untrustworthy.

    `build_grain_sdf` now seeds `core_zero_field_2d` (exact zero set) and
    redistances with skfmm. The error must shrink monotonically with the grid.
    """
    _, truth = _star_truth()
    errors = [abs(_solver_burning_area(voxel) / truth - 1.0)
              for voxel in (1.4 * MM, 1.0 * MM, 0.7 * MM, 0.5 * MM)]

    assert errors == sorted(errors, reverse=True), errors   # monotone convergence
    assert errors[-1] < 0.01                                # and it lands close


def test_the_3d_solver_and_the_2d_map_now_agree_on_a_star():
    """They share no code -- marching cubes on a 3D field, versus one level set
    of a 2D distance map -- so agreeing to 1% is a real cross-check. Before
    Step 3.3 they were 4.2% apart.
    """
    mapped = GrainRegressionMap("star", _STAR).burning_area(0.0)
    assert _solver_burning_area(0.5 * MM) == pytest.approx(mapped, rel=1e-2)


def test_inhibited_ends_change_the_burning_area_the_way_openmotor_says():
    """A_b = P_core * (L - e*w) + e * A_face, with e uninhibited faces."""
    web = 3 * MM
    perimeter = BatesRegression(_BATES).core_perimeter(web)
    face = BatesRegression(_BATES).face_area(web)
    for inhibited, faces in (("Neither", 2), ("Top", 1), ("Bottom", 1), ("Both", 0)):
        regression = BatesRegression(_BATES, inhibited)
        expected = perimeter * (_BATES.length - faces * web) + faces * face
        assert regression.burning_area(web) == pytest.approx(expected)
        assert regression.regressed_length(web) == _BATES.length - faces * web


def test_a_fully_inhibited_grain_keeps_its_length_and_burns_only_the_wall():
    regression = BatesRegression(_BATES, "Both")
    assert regression.regressed_length(10 * MM) == _BATES.length
    assert regression.web_left(10 * MM) == pytest.approx(10 * MM)


def _moon_closed_form(web, outer, core, offset, length):
    """A moon burner's port at depth `web` is the disk of radius core+web about
    the offset centre, clipped by the OD. So the burning perimeter is the arc of
    that circle inside the OD, and the face area is the OD disk minus the lens.
    """
    radius = core + web
    cosine = (outer**2 - offset**2 - radius**2) / (2 * offset * radius)
    if cosine >= 1.0:
        perimeter = 2 * math.pi * radius            # port wholly inside the OD
    elif cosine <= -1.0:
        perimeter = 0.0
    else:
        perimeter = radius * (2 * math.pi - 2 * math.acos(cosine))

    separation = offset
    if separation >= outer + radius:
        lens = 0.0
    elif separation <= abs(outer - radius):
        lens = math.pi * min(outer, radius) ** 2
    else:
        first = (separation**2 + radius**2 - outer**2) / (2 * separation * radius)
        second = (separation**2 + outer**2 - radius**2) / (2 * separation * outer)
        lens = (radius**2 * math.acos(first) + outer**2 * math.acos(second)
                - 0.5 * math.sqrt((-separation + radius + outer)
                                  * (separation + radius - outer)
                                  * (separation - radius + outer)
                                  * (separation + radius + outer)))
    face = math.pi * outer**2 - lens
    return perimeter, perimeter * max(length - 2 * web, 0.0) + 2 * face


def test_the_moon_map_matches_its_closed_form_all_the_way_to_burnout():
    """The moon burner is the one map shape with a tractable closed form at
    every web, so it arbitrates. It also has the nastiest geometry: its core
    circle becomes TANGENT to the case wall at burnout, where a perimeter that
    chops a fixed number of pixels off the outer diameter loses an O(1)
    fraction of the surface.
    """
    outer, core, offset, length = 30 * MM, 10 * MM, 8 * MM, 100 * MM
    params = MoonGrainParams(outer, core, offset, length)
    mapped = GrainRegressionMap("moon", params)

    for web in (0.0, 0.5 * MM, 8 * MM, 15 * MM, 21 * MM, 26 * MM, 27 * MM):
        perimeter, _ = _moon_closed_form(web, outer, core, offset, length)
        assert mapped.core_perimeter(web) == pytest.approx(perimeter, rel=1e-2)
    # ...and near the start, where nothing is tangent, it is far better than that.
    perimeter, burning = _moon_closed_form(0.0, outer, core, offset, length)
    assert mapped.core_perimeter(0.0) == pytest.approx(perimeter, rel=1e-3)
    assert mapped.burning_area(0.0) == pytest.approx(burning, rel=1e-3)


def test_a_slot_that_reaches_the_case_does_not_burn_along_it():
    """A C grain's port runs out to the case wall, and a D grain's is a chord.
    Seeding the web map from the OD-CLIPPED port would put a slice of the
    inhibited case wall into the zero set: the C grain's initial perimeter came
    out +7.1% high that way. `GrainRegressionMap` seeds `port_field_2d`, which
    is not clipped, and restricts to the OD afterwards.
    """
    half_width, outer = 4 * MM, 30 * MM
    wall_end = math.sqrt(outer**2 - half_width**2)
    expected = 2 * wall_end + 2 * half_width          # two walls plus the back
    mapped = GrainRegressionMap("cgrain", CGrainParams(outer, 2 * half_width, 0.0, 100 * MM))
    assert mapped.core_perimeter(0.0) == pytest.approx(expected, rel=2e-3)

    offset = 15 * MM
    chord = 2 * math.sqrt(outer**2 - offset**2)
    mapped = GrainRegressionMap("dgrain", DGrainParams(outer, offset, 100 * MM))
    assert mapped.core_perimeter(0.0) == pytest.approx(chord, rel=2e-3)


@pytest.mark.parametrize("shape,params", [
    ("bates", _BATES),
    ("star", _STAR),
    ("moon", MoonGrainParams(30 * MM, 10 * MM, 8 * MM, 100 * MM)),
    ("finocyl", FinocylGrainParams(30 * MM, 9 * MM, 5, 3 * MM, 8 * MM, 100 * MM)),
    ("cgrain", CGrainParams(30 * MM, 8 * MM, 0.0, 100 * MM)),
    ("dgrain", DGrainParams(30 * MM, 15 * MM, 100 * MM)),
])
def test_the_map_sweeps_face_area_at_its_own_core_perimeter(shape, params):
    """The coarea identity, dA_face/dw = -P_core(w), on the MAP rather than a
    closed form. It needs no external reference, and it is what caught the
    3-pixel outer-diameter cull this project had copied from openMotor: with
    that cull, every shape whose front reaches the case wall violated it by
    2.4% to 12.7%.

    `face_area` counts voxels against a strict `>`, so both sampled levels must
    sit OFF the grid of values the web map actually takes, or a whole column
    joins or leaves the count at once. A D grain's web map is exactly
    `slot_offset - x` (integer multiples of the cell); a C grain's is
    `|y| - slot_width/2` (half-integer multiples). The offsets below miss both,
    and the step is wide enough that one cell of quantization does not matter.
    """
    mapped = GrainRegressionMap(shape, params)
    step = 5.5 * mapped.cell
    for base in (2 * MM, 8 * MM, 14 * MM, 18 * MM):
        web = base + 0.27 * mapped.cell
        if web + step >= mapped.wall_web:
            continue
        swept = -(mapped.face_area(web + step) - mapped.face_area(web - step)) / (2 * step)
        assert swept == pytest.approx(mapped.core_perimeter(web), rel=2e-2)


def test_regression_for_picks_closed_forms_over_the_map():
    assert isinstance(regression_for("bates", _BATES), BatesRegression)
    assert isinstance(regression_for("rodtube", _ROD_TUBE), RodTubeRegression)
    assert isinstance(regression_for("star", _STAR), GrainRegressionMap)
    assert isinstance(
        regression_for("endburner", EndBurnerGrainParams(30 * MM, 100 * MM)),
        EndBurnerRegression)


def test_an_end_burner_has_no_port():
    regression = regression_for("endburner", EndBurnerGrainParams(30 * MM, 100 * MM))
    assert regression.port_area(0.0) is None
    assert regression.burning_area(0.0) == pytest.approx(math.pi * (30 * MM) ** 2)
    assert regression.burning_area(0.0) == regression.burning_area(50 * MM)
    assert regression.burning_area(100 * MM) == 0.0
    assert regression.web_left(40 * MM) == pytest.approx(60 * MM)


def test_the_map_stops_reporting_a_perimeter_after_burnout():
    mapped = GrainRegressionMap("star", _STAR)
    assert mapped.core_perimeter(mapped.wall_web + MM) == 0.0
    assert mapped.face_area(mapped.wall_web + MM) == 0.0
