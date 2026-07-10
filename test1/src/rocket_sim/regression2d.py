"""Grain regression as a function of web distance, for the 0D engine.

A 0D motor never sees a 3D grain. It needs four scalars against a regression
depth `w` (metres burned perpendicular to every surface):

    core_perimeter(w)   the burning core outline, m
    face_area(w)        the propellant area of a cross-section, m^2
    burning_area(w)     total A_b, m^2
    volume(w)           propellant volume left, m^3

For a perforated grain those compose the same way they do in openMotor
(docs/openmotor_notes.md, section 6):

    L_reg(w) = max(L - e*w, 0)                 e = number of uninhibited faces
    A_b(w)   = P_core(w) * L_reg(w) + e * A_face(w)
    V(w)     = A_face(w) * L_reg(w)

which is self-consistent, since A_face'(w) = -P_core(w) gives exactly
dV/dw = -A_b(w). `test_regression2d.py` checks that numerically; it is the
cheapest guard against a wrong perimeter.

Shapes with a closed form get one (MASTER_PLAN D1): BATES, Rod and Tube,
Conical and End Burner. Everything else -- star, finocyl, moon, X core, C, D,
DXF -- is measured off a 2D map.

## The map, and why it is seeded the way it is

`GrainRegressionMap` rasterizes the cross-section on a `map_dim` square grid,
then computes the distance from the core wall with `skfmm.distance`. The web
map's level set at `w` IS the core outline after burning `w`, so the perimeter
is that contour's length and the face area is the area beyond it.

What matters is the SEED handed to skfmm, and this repeats the lesson of Step
1.5. openMotor seeds a boolean core map, so its zero level set is a staircase
of whole pixels and its A_b(0) runs about +5% high. We seed
`grain_shapes.core_zero_field_2d`, which vanishes exactly on the core wall for
every shape -- `r - r_core(theta)` where that exists, an exact analytic field
for the mask-only ports -- and let skfmm reinitialize it to a true distance. On
a BATES at map_dim=750 that is the difference between

    seed = boolean mask   ->  P_core(0) is +3.1% high, +0.36% at w = 1 mm
    seed = exact zero set ->  P_core(0) is +0.015% high, -0.02% thereafter

Rod and tube is given a closed form anyway, because it has one and because
openMotor computes it analytically too.

Consequence for Phase 4 parity: on star / finocyl / moon / X core / C / D we
are deliberately MORE accurate than openMotor near w=0, so the first samples
of a run will not converge to it. That is not a defect to tune away.
"""

import math

import numpy as np
import skfmm
from skimage.measure import find_contours

from rocket_sim.grain_shapes import port_field_2d

# openMotor's mapDim default. Also its floor: below this the contours are junk.
DEFAULT_MAP_DIM = 750
MIN_MAP_DIM = 64

EXPOSED_FACES = {"Neither": 2, "Top": 1, "Bottom": 1, "Both": 0}


class PerforatedRegression:
    """Composition rules shared by every grain with a port. Subclasses supply
    `core_perimeter` and `face_area`; everything else follows."""

    def __init__(self, outer_radius, length, inhibited_ends="Neither"):
        if inhibited_ends not in EXPOSED_FACES:
            raise ValueError(f"unknown inhibited_ends {inhibited_ends!r}")
        self.outer_radius = outer_radius
        self.length = length
        self.inhibited_ends = inhibited_ends
        self.exposed_faces = EXPOSED_FACES[inhibited_ends]
        self.wall_web = None            # subclass sets

    def core_perimeter(self, web):
        raise NotImplementedError

    def face_area(self, web):
        raise NotImplementedError

    def regressed_length(self, web):
        """Clamped at zero: a negative length would make A_b and V negative."""
        return max(self.length - self.exposed_faces * web, 0.0)

    def burning_area(self, web):
        return (self.core_perimeter(web) * self.regressed_length(web)
                + self.exposed_faces * self.face_area(web))

    def volume(self, web):
        return self.face_area(web) * self.regressed_length(web)

    def port_area(self, web):
        return math.pi * self.outer_radius**2 - self.face_area(web)

    def web_left(self, web):
        """How far this grain still has to regress. Goes NEGATIVE on the step
        that overshoots burnout, and must: the burnout test is
        `web_left > burnout_web_thres`, and openMotor records the negative value
        in its `web` channel. Clamping it here would silently change which step
        a grain stops regressing on. Note this uses the UNCLAMPED length, unlike
        `regressed_length`.
        """
        wall_left = self.wall_web - web
        if self.exposed_faces == 0:
            return wall_left
        return min(self.length - self.exposed_faces * web, wall_left)

    def end_positions(self, web):
        """(forward, aft) faces, measured from the unburned grain's top."""
        if self.inhibited_ends == "Neither":
            return web, self.length - web
        if self.inhibited_ends == "Top":
            return 0.0, self.length - web
        if self.inhibited_ends == "Bottom":
            return web, self.length
        return 0.0, self.length

    def peak_mass_flux(self, mass_in, timestep, web, d_web, density):
        """Mass flux at the aft end of the port, kg/(m^2*s).

        The gas crossing the aft face is what came in from the grains upstream,
        plus what this grain generated over the step: the forward face's sweep
        (unless inhibited) and the core's radial sweep along the counted length.
        openMotor evaluates it here because that is where the port is smallest
        and the flow fastest (PerforatedGrain.getMassFlux at getEndPositions[1]).
        """
        forward, aft = self.end_positions(web)
        if self.inhibited_ends in ("Top", "Both"):
            face_sweep = 0.0
            counted_core_length = aft
        else:
            face_sweep = self.face_area(web + d_web) * d_web * density
            counted_core_length = aft - (forward + d_web)

        core_sweep = density * counted_core_length * (
            self.port_area(web + d_web) - self.port_area(web))

        mass_flow = mass_in + (face_sweep + core_sweep) / timestep
        return mass_flow / self.port_area(web + d_web)


class BatesRegression(PerforatedRegression):
    """Circular core: P = 2 pi (r_c + w), A_face = pi (R^2 - (r_c + w)^2)."""

    def __init__(self, params, inhibited_ends="Neither"):
        super().__init__(params.outer_radius, params.length, inhibited_ends)
        self.core_radius = params.core_radius
        self.wall_web = params.outer_radius - params.core_radius

    def _core_radius_at(self, web):
        return min(self.core_radius + web, self.outer_radius)

    def core_perimeter(self, web):
        if web >= self.wall_web:
            return 0.0
        return 2.0 * math.pi * self._core_radius_at(web)

    def face_area(self, web):
        return math.pi * (self.outer_radius**2 - self._core_radius_at(web) ** 2)


class RodTubeRegression(PerforatedRegression):
    """An annular port: the tube bore grows outward, the center rod shrinks.
    Each stops contributing once its own web is gone -- so this is the one
    perforated grain whose perimeter is not monotone."""

    def __init__(self, params, inhibited_ends="Neither"):
        super().__init__(params.outer_radius, params.length, inhibited_ends)
        self.rod_radius = params.rod_radius
        self.core_radius = params.core_radius
        self.tube_web = params.outer_radius - params.core_radius
        self.rod_web = params.rod_radius
        self.wall_web = max(self.tube_web, self.rod_web)

    def core_perimeter(self, web):
        total = 0.0
        if web < self.tube_web:
            total += 2.0 * math.pi * (self.core_radius + web)
        if web < self.rod_web:
            total += 2.0 * math.pi * (self.rod_radius - web)
        return total

    def face_area(self, web):
        total = 0.0
        if web < self.tube_web:
            total += math.pi * (self.outer_radius**2 - (self.core_radius + web) ** 2)
        if web < self.rod_web:
            total += math.pi * (self.rod_radius - web) ** 2
        return total


class GrainRegressionMap(PerforatedRegression):
    """Regression measured off a 2D map, for shapes with no closed form."""

    def __init__(self, shape, params, inhibited_ends="Neither",
                 map_dim=DEFAULT_MAP_DIM):
        super().__init__(params.outer_radius, params.length, inhibited_ends)
        if map_dim < MIN_MAP_DIM:
            raise ValueError(f"map_dim must be >= {MIN_MAP_DIM}")
        self.shape = shape
        self.map_dim = map_dim

        radius = params.outer_radius
        self.cell = 2.0 * radius / map_dim
        centers = -radius + (np.arange(map_dim) + 0.5) * self.cell
        x, y = np.meshgrid(centers, centers, indexing="ij")

        self._inside_od = np.hypot(x, y) <= radius
        # `port_field_2d`, NOT `core_zero_field_2d`: the web is the distance
        # from the burning port wall, and for a C or D grain the port runs out
        # to the case. Clipping it at the OD (as the 3D level set must, since
        # out there is case rather than gas) would put a slice of the inhibited
        # case wall into the zero set and count it as burning surface.
        # Seeding from a boolean mask instead would quantize the zero set to
        # whole pixels, which is where openMotor's +5% A_b(0) comes from.
        seed = port_field_2d(shape, params, x, y)
        self.web_map = skfmm.distance(seed, dx=self.cell)
        self.wall_web = float(np.max(self.web_map[self._inside_od]))

        # Pixel radius of each cell center, for the OD cull on contours.
        self._center_index = (map_dim - 1) / 2.0

    def core_perimeter(self, web):
        """Length of the level set {web_map == web} that lies inside the grain.

        `web_map` is fast-marched over the whole plane, so the level set runs on
        past the outer diameter into the case, where nothing burns. Segments are
        kept when their midpoint is inside the OD -- an exact geometric cut.

        openMotor instead drops everything within THREE PIXELS of the OD
        (mathlib/_find_perimeter_cy.pyx), because its map is masked outside the
        grain and would otherwise trace the mask edge. Copying that constant
        here cost real burning surface: on the reference moon burner, whose core
        circle becomes tangent to the case wall at burnout, the perimeter ran
        1.9% low at half burn and 17.9% low at the last sample, halving with the
        grid -- an O(dx) chop, not a discretization limit. Cutting at the OD
        itself matches the closed form to 0.04% at every web.
        """
        if web >= self.wall_web:
            return 0.0
        total = 0.0
        outer_radius_px = self.map_dim / 2.0
        for contour in find_contours(self.web_map, web):
            steps = np.diff(contour, axis=0)
            midpoints = 0.5 * (contour[:-1] + contour[1:]) - self._center_index
            outside = np.hypot(midpoints[:, 0], midpoints[:, 1]) >= outer_radius_px
            lengths = np.hypot(steps[:, 0], steps[:, 1])
            total += float(np.sum(lengths[~outside]))
        return total * self.cell

    def face_area(self, web):
        remaining = (self.web_map > web) & self._inside_od
        return float(np.count_nonzero(remaining)) * self.cell**2


class EndBurnerRegression:
    """A cylinder burning on one face. No port, so no core perimeter and no
    port area; openMotor gives it no inhibitedEnds either."""

    def __init__(self, params):
        self.outer_radius = params.outer_radius
        self.length = params.length
        self.wall_web = params.length
        self.exposed_faces = 1
        self.inhibited_ends = "Neither"

    def regressed_length(self, web):
        """Clamped at zero, so the volume never goes negative."""
        return max(self.length - web, 0.0)

    def face_area(self, web):
        return math.pi * self.outer_radius**2

    def burning_area(self, web):
        return 0.0 if web >= self.length else math.pi * self.outer_radius**2

    def volume(self, web):
        return math.pi * self.outer_radius**2 * self.regressed_length(web)

    def port_area(self, web):
        return None

    def peak_mass_flux(self, mass_in, timestep, web, d_web, density):
        """Zero: there is no port for gas to accelerate through. openMotor's
        EndBurningGrain.getMassFlux returns 0 outright, and a downstream grain
        would see this grain's output as `mass_in`, not as a flux."""
        return 0.0

    def web_left(self, web):
        """Unclamped, like the perforated grains: the last step overshoots and
        openMotor reports the negative remainder."""
        return self.length - web


class ConicalRegression:
    """A frustum core, wider at one end. Both core diameters grow by
    2 w cos(alpha) as the wall burns; an uninhibited face additionally moves
    the frustum along the axis by 2 w tan(alpha), shrinking the large end and
    growing the small one. Once the large end reaches the case it clamps
    there, and the grain shortens at fixed cone angle.

    alpha is the core's half angle and does not change with regression.

    **This reproduces an approximation in openMotor, on purpose.** A cone wall
    receding a perpendicular distance w gains radius w/cos(alpha) at fixed z,
    not w*cos(alpha); openMotor uses the latter. The two agree to O(alpha^2),
    so the grain is not quite area-consistent -- dV/dw + A_b differs from zero
    by sin^2(alpha) of A_b, measured:

        half angle   0.29 deg   1.15 deg   3.43 deg   6.84 deg   11.31 deg
        sin^2(alpha)  2.0e-5     4.0e-4     3.6e-3     1.4e-2     3.8e-2
        |dV/dw+Ab|/Ab 2.0e-5     3.0e-4     2.8e-3     1.2e-2     3.2e-2

    Every other grain here satisfies the identity to 1e-11. Correcting it would
    silently break parity with the reference, so it stays and is documented
    (docs/openmotor_notes.md). Verified against the pinned clone: our A_b, V
    and web_left match openMotor's Conical to 3e-16 for all four inhibitor
    settings.
    """

    def __init__(self, params, inhibited_ends="Neither"):
        if inhibited_ends not in EXPOSED_FACES:
            raise ValueError(f"unknown inhibited_ends {inhibited_ends!r}")
        self.outer_radius = params.outer_radius
        self.length = params.length
        self.forward_core_radius = params.forward_core_radius
        self.aft_core_radius = params.aft_core_radius
        self.inhibited_ends = inhibited_ends
        self.exposed_faces = EXPOSED_FACES[inhibited_ends]

        self.inverted = params.forward_core_radius > params.aft_core_radius
        major = max(params.forward_core_radius, params.aft_core_radius)
        minor = min(params.forward_core_radius, params.aft_core_radius)
        self.half_angle = math.atan((major - minor) / params.length)
        self.wall_web = params.outer_radius - minor

    def _frustum(self, web):
        """(forward radius, aft radius, length) of the core at depth `web`."""
        forward_exposed = self.inhibited_ends in ("Neither", "Bottom")
        aft_exposed = self.inhibited_ends in ("Neither", "Top")

        if self.inverted:
            major, minor = self.forward_core_radius, self.aft_core_radius
            major_exposed, minor_exposed = forward_exposed, aft_exposed
        else:
            major, minor = self.aft_core_radius, self.forward_core_radius
            major_exposed, minor_exposed = aft_exposed, forward_exposed

        radial = web * math.cos(self.half_angle)
        axial = web * math.tan(self.half_angle)
        major_now = major + radial - major_exposed * axial
        minor_now = minor + radial + minor_exposed * axial

        # The minor end never clamps (that instant is burnout), so it fixes the
        # length once the major end has run into the case.
        major_frustum = min(major_now, self.outer_radius)
        length = (major_frustum - minor_now) / math.tan(self.half_angle)

        if self.inverted:
            return major_frustum, minor_now, length
        return minor_now, major_frustum, length

    def burning_area(self, web):
        forward, aft, length = self._frustum(web)
        if length <= 0.0:
            return 0.0
        slant = math.hypot(abs(forward - aft), length)
        area = math.pi * (forward + aft) * slant
        full_face = math.pi * self.outer_radius**2
        if self.inhibited_ends in ("Neither", "Bottom"):
            area += full_face - math.pi * forward**2
        if self.inhibited_ends in ("Neither", "Top"):
            area += full_face - math.pi * aft**2
        return area

    def volume(self, web):
        forward, aft, length = self._frustum(web)
        if length <= 0.0:
            return 0.0
        frustum = math.pi * (length / 3.0) * (forward**2 + forward * aft + aft**2)
        return math.pi * self.outer_radius**2 * length - frustum

    def face_area(self, web):
        _, aft, _ = self._frustum(web)
        return math.pi * (self.outer_radius**2 - aft**2)

    def port_area(self, web):
        _, aft, _ = self._frustum(web)
        return math.pi * aft**2

    def regressed_length(self, web):
        return self._frustum(web)[2]

    def web_left(self, web):
        forward, aft, length = self._frustum(web)
        wall_left = self.outer_radius - min(forward, aft)
        if self.inhibited_ends == "Both":
            return wall_left
        return min(wall_left, length)

    @staticmethod
    def _split(forward, aft, length, position):
        """The forward piece of a frustum cut at `position` from its forward
        face, as (forward radius, radius at the cut, length)."""
        cut = forward + (aft - forward) * (position / length)
        return forward, cut, position

    @staticmethod
    def _frustum_volume(forward, aft, length):
        return math.pi * (length / 3.0) * (forward**2 + forward * aft + aft**2)

    def _mass_flux_at(self, mass_in, timestep, web, d_web, position, density):
        unstepped = self._frustum(web)
        stepped = self._frustum(web + d_web)
        aft_open = self.inhibited_ends in ("Neither", "Top")
        forward_open = self.inhibited_ends in ("Neither", "Bottom")

        if position > d_web:
            before = self._split(*unstepped, position - d_web * aft_open)
            after = self._split(*stepped, stepped[2])
        else:
            before = self._split(*unstepped, position + d_web * forward_open)
            after = self._split(*stepped, position)

        def propellant_volume(piece):
            return math.pi * self.outer_radius**2 * piece[2] - self._frustum_volume(*piece)

        mass_flow = mass_in + (propellant_volume(before)
                               - propellant_volume(after)) * density / timestep
        return mass_flow / (math.pi * after[1] ** 2)

    def peak_mass_flux(self, mass_in, timestep, web, d_web, density):
        """A conical port narrows toward one end, so the tightest section is not
        always the aft one: openMotor evaluates both ends and takes the larger.
        """
        length = self._frustum(web)[2]
        return max(self._mass_flux_at(mass_in, timestep, web, d_web, 0.0, density),
                   self._mass_flux_at(mass_in, timestep, web, d_web, length, density))


_ANALYTIC = {"bates": BatesRegression, "rodtube": RodTubeRegression,
             "conical": ConicalRegression}


def regression_for(shape, params, inhibited_ends="Neither", map_dim=DEFAULT_MAP_DIM):
    """The regression model for one grain, closed form where one exists."""
    if shape == "endburner":
        return EndBurnerRegression(params)     # takes no inhibited_ends
    if shape in _ANALYTIC:
        return _ANALYTIC[shape](params, inhibited_ends)
    return GrainRegressionMap(shape, params, inhibited_ends, map_dim)
