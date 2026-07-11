"""Casing sizing and inert-mass estimation (Step 6.3). Analysis only: no
engine imports this module, and nothing here mutates a motor -- the one
mutating action (liner -> grain OD) is an explicit GUI button.

Material data, typical room-temperature values from MatWeb/ASM datasheets
(yield strength sigma_y, density):

  * 6061-T6 aluminum      276 MPa   2700 kg/m^3   (ASM/MatWeb typical)
  * 6063-T5 aluminum      145 MPa   2700 kg/m^3   (MatWeb typical)
  * 304 stainless (ann.)  215 MPa   8000 kg/m^3   (MatWeb typical)
  * 4130 steel (norm.)    435 MPa   7850 kg/m^3   (MatWeb typical)

Sizing model: thin-wall hoop stress. A cylinder of inner radius r_i and wall
t under internal pressure P carries sigma_theta = P r_i / t (the axial
stress is half that and end effects are ignored). Requiring
sigma_theta <= sigma_y / SF at MEOP gives

    t_min = MEOP * SF * r_i / sigma_y,      MEOP = max(Pc) * (1 + margin).

The formula is a THIN-wall result: past t/D ~ 0.1 (Lame regime) it drifts
unconservative in shape but conservative in magnitude -- flag it rather than
silently extrapolate. Mass is the plain tube annulus; closures, bolts and
the nozzle are NOT estimated (stated on the label, not hidden).
"""

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Material:
    yield_strength: float       # Pa
    density: float              # kg/m^3


MATERIALS = {
    "6061-T6 aluminum": Material(276.0e6, 2700.0),
    "6063-T5 aluminum": Material(145.0e6, 2700.0),
    "304 stainless (annealed)": Material(215.0e6, 8000.0),
    "4130 steel (normalized)": Material(435.0e6, 7850.0),
}
DEFAULT_MATERIAL = "6061-T6 aluminum"


def meop(peak_pc, margin):
    """Maximum expected operating pressure: simulated peak plus a margin for
    batch/temperature scatter (MASTER_PLAN: MEOP = max(Pc) * (1 + margin))."""
    return peak_pc * (1.0 + margin)


def min_wall_thickness(meop_pa, safety_factor, inner_radius, yield_strength):
    """Thin-wall hoop-stress minimum wall, m (see module docstring)."""
    return meop_pa * safety_factor * inner_radius / yield_strength


def thin_wall_valid(thickness, inner_diameter):
    """Whether the thin-wall formula's t/D <= 0.1 envelope holds."""
    return thickness <= 0.1 * inner_diameter


def burst_pressure(thickness, inner_radius, yield_strength):
    """First-yield internal pressure of the tube, Pa (thin-wall)."""
    return yield_strength * thickness / inner_radius


def case_tube_mass(inner_diameter, thickness, length, density):
    """Mass of the case TUBE alone (annulus x length), kg. Closures and
    nozzle hardware are deliberately not guessed."""
    outer = inner_diameter + 2.0 * thickness
    return math.pi / 4.0 * (outer**2 - inner_diameter**2) * length * density


@dataclass(frozen=True)
class SizingReport:
    """One run's case verdict -- shared by the statistics rows and the
    post-run warning so the two can never disagree."""
    meop: float             # Pa
    t_min: float            # m
    wall: float             # m, the user's choice
    ok: bool                # wall >= t_min
    thin_wall: bool         # t/D <= 0.1, formula validity
    burst: float            # Pa, first-yield pressure of the chosen wall
    case_mass: float        # kg, tube only


def size_case(peak_pc, material, wall, margin, safety_factor, bore, length):
    """Evaluate a chosen wall against the thin-wall minimum at this run's
    peak pressure. `material` is a Material; `bore`/`length` in m."""
    meop_pa = meop(peak_pc, margin)
    t_min = min_wall_thickness(meop_pa, safety_factor, bore / 2.0,
                               material.yield_strength)
    return SizingReport(
        meop=meop_pa, t_min=t_min, wall=wall,
        ok=wall >= t_min,
        thin_wall=thin_wall_valid(wall, bore),
        burst=burst_pressure(wall, bore / 2.0, material.yield_strength),
        case_mass=case_tube_mass(bore, wall, length, material.density))


def max_grain_od(bore_diameter, liner_thickness, casting_tube_thickness):
    """The grain OD the bore supports once the liner and casting tube take
    their annulus, m."""
    return bore_diameter - 2.0 * (liner_thickness + casting_tube_thickness)
