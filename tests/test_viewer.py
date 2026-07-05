import numpy as np

from rocket_sim import geometry
from rocket_sim.grain_shapes import BatesGrainParams, build_grain_sdf
from rocket_sim.viewer import phi_to_solid_volume


def test_fully_solid_grain_returns_nonempty_volume():
    """Pre-ignition (phi >= 0 everywhere) must NOT be treated like the old
    isosurface's "no crossing" guard -- the intact grain is exactly the
    case this function most needs to render (see viewer.py docstring)."""
    phi = np.ones((10, 10, 10))
    mesh = phi_to_solid_volume(phi, 1.0, 1.0, 1.0)
    assert mesh is not None
    assert mesh.n_points > 0


def test_fully_burned_out_returns_none():
    phi = -np.ones((10, 10, 10))
    mesh = phi_to_solid_volume(phi, 1.0, 1.0, 1.0)
    assert mesh is None


def test_partial_burnback_returns_hollowed_volume_smaller_than_full():
    phi_full = np.ones((16, 16, 16))
    mesh_full = phi_to_solid_volume(phi_full, 1.0, 1.0, 1.0)

    phi_partial = np.ones((16, 16, 16))
    phi_partial[6:10, 6:10, 6:10] = -1.0  # hollow out a core region
    mesh_partial = phi_to_solid_volume(phi_partial, 1.0, 1.0, 1.0)

    assert mesh_partial is not None
    # .volume, not n_cells: clip_scalar re-triangulates cells straddling the
    # cut boundary into multiple smaller cells, so a hollowed-out (smaller
    # volume) mesh can legitimately have MORE cells than the solid block --
    # volume is the metric that actually reflects "less material remains".
    assert mesh_partial.volume < mesh_full.volume


def test_outer_radius_clip_matches_analytic_cylinder_volume():
    """Rendering fix: the simulation grid is a square Cartesian bounding
    box slightly larger than the round grain (case-bonded exterior-to-OD
    material is real solid volume in phi -- see grain_shapes.py -- so the
    unclipped render shows square corners instead of a cylinder). Passing
    outer_radius should clip those corners away in the *rendered mesh*
    without touching phi, recovering the true cylindrical annulus volume."""
    params = BatesGrainParams(outer_radius=0.03, core_radius=0.01, length=0.10)
    grid = geometry.make_grid(params.outer_radius, params.length, 40, 40, 40)
    x2d, y2d = grid.meshgrid_2d()
    phi = build_grain_sdf("bates", params, x2d, y2d, grid.z)
    origin = (grid.x[0], grid.y[0], grid.z[0])

    unclipped = phi_to_solid_volume(phi, grid.dx, grid.dy, grid.dz, origin=origin)
    clipped = phi_to_solid_volume(phi, grid.dx, grid.dy, grid.dz, origin=origin,
                                   outer_radius=params.outer_radius)

    expected = np.pi * (params.outer_radius**2 - params.core_radius**2) * params.length
    assert clipped.volume < unclipped.volume  # corners were actually removed
    assert abs(clipped.volume - expected) / expected < 0.02
