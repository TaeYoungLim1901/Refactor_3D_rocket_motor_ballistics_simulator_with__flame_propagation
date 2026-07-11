"""The motor document: grains, nozzle, propellant, and simulation settings.

This is the object the GUI edits, the file formats serialize, and both the 0D
and 3D engines are configured from. It carries no numpy arrays except a DXF
polygon, and imports nothing from Qt -- it is a plain, comparable, copyable
description of a motor.

Layout follows openMotor's .ric (config / grains / nozzle / propellant) so the
two formats stay close, with our extras quarantined in an `rsim` block that
.ric export drops. One deliberate divergence: grain properties are stored with
THIS project's field names, in SI radii, not openMotor's diameters. openMotor
parameterizes a star grain by point length and width where we use valley and
tip radii plus a fillet, so a shared property schema is not achievable; the
lossy mapping belongs in fileio/ric.py where it can warn, not in the document.
"""

import copy
import math
from dataclasses import dataclass, field, replace

import numpy as np

from rocket_sim import grain_shapes
from rocket_sim.alerts import AlertKind, AlertLevel, SimAlert
from rocket_sim.propellant import (
    DEFAULT_PROPELLANT_NAME, Propellant, PropellantTab, get_propellant)

DOCUMENT_VERSION = (1, 0)

# shape key -> (params dataclass, validator or None)
GRAIN_TYPES = {
    "bates": (grain_shapes.BatesGrainParams, grain_shapes.validate_bates_params),
    "star": (grain_shapes.StarGrainParams, grain_shapes.validate_star_params),
    "finocyl": (grain_shapes.FinocylGrainParams, grain_shapes.validate_finocyl_params),
    "moon": (grain_shapes.MoonGrainParams, grain_shapes.validate_moon_params),
    "xcore": (grain_shapes.XCoreGrainParams, grain_shapes.validate_xcore_params),
    "cgrain": (grain_shapes.CGrainParams, grain_shapes.validate_cgrain_params),
    "dgrain": (grain_shapes.DGrainParams, grain_shapes.validate_dgrain_params),
    "rodtube": (grain_shapes.RodTubeGrainParams, grain_shapes.validate_rodtube_params),
    "conical": (grain_shapes.ConicalGrainParams, grain_shapes.validate_conical_params),
    "dxf": (grain_shapes.DxfGrainParams, grain_shapes.validate_dxf_params),
    "endburner": (grain_shapes.EndBurnerGrainParams,
                  grain_shapes.validate_endburner_params),
}

# Shapes the 3D level-set stack cannot build. An end burner has no port, so it
# has no cross-section to extrude; the 0D engine treats it analytically. The
# 3D-only GUI of Phase 5 offers GRAIN_TYPES minus this set.
ZERO_D_ONLY_SHAPES = frozenset({"endburner"})

INHIBITED_ENDS = ("Neither", "Top", "Bottom", "Both")


@dataclass
class GrainSpec:
    """One grain in the stack. `properties` are the SI fields of the matching
    dataclass in GRAIN_TYPES (radii, not diameters).

    `inhibited_ends` is carried for openMotor compatibility and consumed by the
    0D engine (Phase 4). The 3D level set burns both end faces unconditionally
    today, so a non-default value there is reported as an alert rather than
    silently ignored.
    """
    type: str
    properties: dict
    inhibited_ends: str = "Neither"

    def to_params(self):
        cls, _ = GRAIN_TYPES[self.type]
        props = dict(self.properties)
        if self.type == "dxf" and props.get("polygon") is not None:
            props["polygon"] = np.asarray(props["polygon"], dtype=float)
        return cls(**props)

    @classmethod
    def from_params(cls, shape, params, inhibited_ends="Neither"):
        props = {}
        for name in params.__dataclass_fields__:
            value = getattr(params, name)
            props[name] = value.tolist() if isinstance(value, np.ndarray) else value
        return cls(type=shape, properties=props, inhibited_ends=inhibited_ends)

    def validate(self, index=0):
        where = f"grain {index + 1}"
        if self.type not in GRAIN_TYPES:
            return [SimAlert(AlertLevel.ERROR, AlertKind.GEOMETRY,
                             f"unknown grain type {self.type!r}", where)]
        if self.inhibited_ends not in INHIBITED_ENDS:
            return [SimAlert(AlertLevel.ERROR, AlertKind.VALUE,
                             f"inhibited_ends must be one of {INHIBITED_ENDS}", where)]
        try:
            params = self.to_params()
        except TypeError as exc:
            return [SimAlert(AlertLevel.ERROR, AlertKind.VALUE, str(exc), where)]

        alerts = []
        if params.outer_radius <= 0.0 or params.length <= 0.0:
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.GEOMETRY,
                                   "outer radius and length must be positive", where))
        _, validator = GRAIN_TYPES[self.type]
        if validator is not None:
            try:
                validator(params)
            except ValueError as exc:
                alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.GEOMETRY, str(exc), where))
        return alerts


@dataclass
class NozzleSpec:
    throat_diameter: float = 6.18e-3
    exit_diameter: float = 15.14e-3
    throat_length: float = 0.0
    div_angle_deg: float = 12.0
    conv_angle_deg: float = 45.0
    efficiency: float = 1.0
    # openMotor's throat erosion / slag accretion: dD/dt = 2*(e*Pc - s/Pc).
    # Zero reproduces a constant throat; consumed by the 0D engine (Phase 4).
    erosion_coeff: float = 0.0
    slag_coeff: float = 0.0

    @property
    def throat_area(self):
        return math.pi / 4.0 * self.throat_diameter**2

    @property
    def expansion_ratio(self):
        return (self.exit_diameter / self.throat_diameter) ** 2

    def validate(self):
        alerts = []
        if self.throat_diameter <= 0.0:
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.GEOMETRY,
                                   "throat diameter must be positive", "nozzle"))
        elif self.exit_diameter <= self.throat_diameter:
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.GEOMETRY,
                                   "exit diameter must exceed the throat", "nozzle"))
        if not 0.0 < self.efficiency <= 1.0:
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.VALUE,
                                   "nozzle efficiency must be in (0, 1]", "nozzle"))
        return alerts


@dataclass
class SimSettings:
    """openMotor's motor config block. Several of these are only read by the 0D
    engine (Phase 4); they live here so a document round-trips through .ric.

    Every default is the expression openMotor's uilib/defaults.py writes, at
    the pinned clone commit -- kept as an expression, not its decimal value, so
    the two agree to the last bit (docs/openmotor_notes.md).
    """
    amb_pressure: float = 101325.0
    timestep: float = 0.03
    burnout_web_thres: float = 0.001 / 39.37    # 0.001 INCH = 2.54e-5 m
    burnout_thrust_thres: float = 0.001     # FRACTION of peak thrust (openMotor stores %)
    map_dim: int = 750
    max_pressure: float = 1500.0 * 6895.0   # design check only, 1500 psi
    max_mass_flux: float = 2 / 0.001422     # 2 lb/(in^2*s) = 1406.4697609001405
    min_port_throat: float = 2.0
    # Checked after a run, not during it. openMotor warns above max_mach_number
    # and errors at M >= 1; flow separation is flagged when exit pressure falls
    # below amb_pressure * sep_pressure_ratio (Summerfield) for more than
    # flow_separation_warn_percent of the samples.
    max_mach_number: float = 0.7
    sep_pressure_ratio: float = 0.4
    flow_separation_warn_percent: float = 0.05
    # openMotor DELETED igniterPressure from its motor config in the 0.4.0 ->
    # 0.5.0 migration; it survives only in its preferences, for migration. Ours
    # seeds the design check below, and .ric export must not write it back.
    igniter_pressure: float = 150.0 * 6895.0    # 150 psi


@dataclass
class RsimExtras:
    """Everything openMotor has no field for. Dropped on .ric export."""
    engine: str = "3d"                       # 0d_qs | 0d_ode | 3d
    cd: float = 1.0                          # nozzle discharge coefficient
    cstar_eff: float = 0.976                 # openMotor implies 1.0
    igniter_mass: float = 3.0e-3
    igniter_burn_time: float = 0.3
    erosive_enabled: bool = False
    vc_extra: float = 0.0                    # chamber free volume beyond the grain
    voxel_size: float = 1.0e-3
    dt_macro: float = 0.05
    max_time: float = 5.0
    ignition_mode: str = "partial"
    ignition_height_pct: float = 0.0
    # The casing the GUI draws. `vc_extra` is what the engines read, and it
    # follows from these two and the grain envelope -- but it does not determine
    # them, so a document that carried only vc_extra could not restore the bore
    # the user typed. Zero means "unset": the chamber hugs the grain, and
    # MotorPanel.apply_motor_config folds any vc_extra into the length. Both are
    # optional, so a pre-5.1 .rsim still loads (dataclass defaults fill in).
    chamber_diameter: float = 0.0            # m, inner bore
    chamber_length: float = 0.0              # m
    # Grain soak temperature, K (Step 6.2): feeds sigma_p through
    # ext/twophase at engine intake. The default equals Propellant.t_ref's
    # default, so a pre-6.2 document loads as an exact no-op.
    grain_temp: float = 293.15
    # Hardware sizing inputs (Step 6.3) -- analysis-only state, read by
    # ext/hardware through the GUI; no engine touches them. case_wall = 0
    # means "not sized" and hides the hardware statistics.
    case_material: str = "6061-T6 aluminum"
    case_wall: float = 0.0                   # m
    meop_margin: float = 0.10                # fraction on peak Pc
    safety_factor: float = 1.5
    liner_thickness: float = 0.0             # m
    casting_tube_thickness: float = 0.0      # m

    def validate(self):
        alerts = []
        if self.engine not in ("0d_qs", "0d_ode", "3d"):
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.VALUE,
                                   f"unknown engine {self.engine!r}", "rsim"))
        if self.ignition_mode not in ("partial", "full_core"):
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.VALUE,
                                   f"unknown ignition mode {self.ignition_mode!r}", "rsim"))
        if not 0.0 < self.cstar_eff <= 1.0:
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.VALUE,
                                   "c* efficiency must be in (0, 1]", "rsim"))
        return alerts


def propellant_to_dict(prop):
    return {
        "name": prop.name,
        "density": prop.density,
        "tabs": [{"minPressure": t.min_pressure, "maxPressure": t.max_pressure,
                  "a": t.a, "n": t.n, "k": t.k, "t": t.t, "m": t.m}
                 for t in prop.tabs],
        # Step 6.2 physics; written always, optional on read (pre-6.2 files).
        "psi": prop.psi, "cs": prop.cs,
        "sigmaP": prop.sigma_p, "tRef": prop.t_ref,
    }


def propellant_from_dict(data):
    return Propellant(
        name=data["name"], density=data["density"],
        tabs=tuple(PropellantTab(d["minPressure"], d["maxPressure"], d["a"],
                                 d["n"], d["k"], d["t"], d["m"])
                   for d in data["tabs"]),
        psi=data.get("psi", 0.0), cs=data.get("cs", 0.0),
        sigma_p=data.get("sigmaP", 0.0), t_ref=data.get("tRef", 293.15))


@dataclass
class MotorConfig:
    grains: list = field(default_factory=list)
    nozzle: NozzleSpec = field(default_factory=NozzleSpec)
    settings: SimSettings = field(default_factory=SimSettings)
    propellant: Propellant = field(
        default_factory=lambda: get_propellant(DEFAULT_PROPELLANT_NAME))
    rsim: RsimExtras = field(default_factory=RsimExtras)
    # Keys an imported .ric carried that we do not model. Preserved verbatim so
    # export round-trips rather than silently dropping the other tool's data.
    ric_raw: dict = field(default_factory=dict)

    def validate(self):
        alerts = []
        if not self.grains:
            alerts.append(SimAlert(AlertLevel.ERROR, AlertKind.GEOMETRY,
                                   "a motor needs at least one grain"))
        for i, grain in enumerate(self.grains):
            alerts.extend(grain.validate(i))
            if self.rsim.engine == "3d" and grain.type in ZERO_D_ONLY_SHAPES:
                alerts.append(SimAlert(
                    AlertLevel.ERROR, AlertKind.CONSTRAINT,
                    f"the 3D engine cannot simulate a {grain.type} grain "
                    f"(it has no port to extrude); use a 0D engine",
                    f"grain {i + 1}"))
            elif self.rsim.engine == "3d" and grain.inhibited_ends != "Neither":
                alerts.append(SimAlert(
                    AlertLevel.WARNING, AlertKind.CONSTRAINT,
                    "the 3D level set burns both end faces; inhibited_ends is "
                    "honored only by the 0D engines", f"grain {i + 1}"))
            # openMotor's Motor.runSimulation refuses this outright: an end
            # burner downstream of another grain would have its burning face
            # washed by the upstream flow.
            if grain.type == "endburner" and i != 0:
                alerts.append(SimAlert(
                    AlertLevel.ERROR, AlertKind.CONSTRAINT,
                    "an end burner must be the forward-most grain",
                    f"grain {i + 1}"))
        if self.rsim.engine == "3d" and len(self.grains) > 1:
            alerts.append(SimAlert(
                AlertLevel.ERROR, AlertKind.CONSTRAINT,
                "the 3D engine simulates one grain (multi-grain 3D is Phase 7)"))
        alerts.extend(self.nozzle.validate())
        alerts.extend(self.rsim.validate())

        seed = self.settings.igniter_pressure
        if self.propellant.tabs and not self.propellant.in_range(seed):
            alerts.append(SimAlert(
                AlertLevel.WARNING, AlertKind.VALUE,
                f"igniter pressure {seed / 1e6:.2f} MPa is outside the "
                f"propellant's fitted range; the burn rate there extrapolates "
                f"the nearest tab", "propellant"))
        return alerts

    def to_dict(self):
        return {
            "version": list(DOCUMENT_VERSION),
            "type": "motor",
            "data": {
                "config": vars(self.settings).copy(),
                "nozzle": vars(self.nozzle).copy(),
                "propellant": propellant_to_dict(self.propellant),
                "grains": [{"type": g.type,
                            "properties": copy.deepcopy(g.properties),
                            "inhibitedEnds": g.inhibited_ends}
                           for g in self.grains],
            },
            "rsim": vars(self.rsim).copy(),
            **({"ricRaw": copy.deepcopy(self.ric_raw)} if self.ric_raw else {}),
        }

    @classmethod
    def from_dict(cls, doc):
        version = tuple(doc.get("version", DOCUMENT_VERSION))
        if version[0] > DOCUMENT_VERSION[0]:
            raise ValueError(
                f"document version {version} is newer than this build "
                f"({DOCUMENT_VERSION}); upgrade rocket_sim to open it")
        data = doc["data"]
        return cls(
            grains=[GrainSpec(type=g["type"], properties=dict(g["properties"]),
                              inhibited_ends=g.get("inhibitedEnds", "Neither"))
                    for g in data["grains"]],
            nozzle=NozzleSpec(**data.get("nozzle", {})),
            settings=SimSettings(**data.get("config", {})),
            propellant=propellant_from_dict(data["propellant"]),
            rsim=RsimExtras(**doc.get("rsim", {})),
            ric_raw=dict(doc.get("ricRaw", {})),
        )

    def replace_grain(self, index, **changes):
        """Return a copy with one grain's properties updated -- the GUI's edit
        path, which must not mutate the undo stack's snapshots."""
        new = copy.deepcopy(self)
        new.grains[index] = replace(new.grains[index], **changes)
        return new


def default_motor():
    """The GUI's first-launch motor: the reference 60/20/100 mm BATES."""
    return MotorConfig(grains=[GrainSpec.from_params(
        "bates", grain_shapes.BatesGrainParams(
            outer_radius=0.030, core_radius=0.010, length=0.100))])
