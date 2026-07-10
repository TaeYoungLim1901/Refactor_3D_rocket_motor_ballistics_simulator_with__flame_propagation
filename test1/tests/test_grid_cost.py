"""Grid sizing is advisory, not capped (see MASTER_PLAN.md D11)."""

import math
import warnings

import pytest

from rocket_sim import geometry

# 60 mm OD / 100 mm long, the GUI-default grain.
_R, _L = 0.030, 0.100

# A voxel size that lands well past both soft limits.
_HUGE_VOXEL = 0.15e-3


def test_default_grid_is_under_the_soft_limit():
    cost = geometry.estimate_grid_cost(_R, _L, 1.0e-3)
    assert cost.dims == (70, 70, 101)
    assert cost.cells == 70 * 70 * 101
    assert not cost.over_soft_limit


def test_frame_cache_enters_the_estimate():
    headless = geometry.estimate_grid_cost(_R, _L, 1.0e-3)
    with_frames = geometry.estimate_grid_cost(_R, _L, 1.0e-3, frame_count=100)
    assert headless.frame_bytes == 0
    assert with_frames.frame_bytes == headless.cells * 4 * 100
    assert with_frames.total_bytes > headless.total_bytes


def test_estimate_tracks_the_measured_scale():
    """~96 B/cell of solver state above a fixed process baseline. The 1 mm
    default should read as a few hundred MB, not GB."""
    cost = geometry.estimate_grid_cost(_R, _L, 1.0e-3)
    assert cost.solver_bytes == cost.cells * geometry.BYTES_PER_CELL_SOLVER
    assert 0.1 < cost.total_gb < 0.5


def test_oversized_grid_warns_but_is_built():
    cost = geometry.estimate_grid_cost(_R, _L, _HUGE_VOXEL)
    assert cost.over_soft_limit
    assert cost.total_gb > 1.0

    # The grid object itself is cheap (no field allocation), so building one
    # past the soft limit must succeed -- it only warns.
    with pytest.warns(RuntimeWarning, match="soft limit"):
        grid = geometry.make_grid_isotropic(_R, _L, _HUGE_VOXEL)
    assert (grid.nx, grid.ny, grid.nz) == cost.dims
    assert math.isclose(grid.dx, _HUGE_VOXEL)


def test_warning_can_be_suppressed():
    with warnings.catch_warnings():
        warnings.simplefilter("error")   # any warning becomes an exception
        geometry.make_grid_isotropic(_R, _L, _HUGE_VOXEL,
                                     warn_over_soft_limit=False)


def test_normal_grid_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        geometry.make_grid_isotropic(_R, _L, 1.0e-3)
