import pytest

from rocket_sim.grain_shapes import BatesGrainParams, StarGrainParams


@pytest.fixture
def bates_params():
    return BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.10)


@pytest.fixture
def star_params():
    return StarGrainParams(outer_radius=0.03, inner_radius=0.008,
                            point_depth=0.010, star_points=5, length=0.10)
