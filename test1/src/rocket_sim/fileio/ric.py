"""openMotor `.ric` interop.

openMotor stores grain geometry as DIAMETERS in a dict keyed by its own camelCase
property names; we store SI radii under this project's names. The mapping lives
here rather than in the document so it can be lossy out loud.

Three shapes do not survive the trip and say so instead of guessing:

  * `star` -- openMotor parameterizes it by point length and width; we use the
    valley and tip radii plus a fillet. There is no exact conversion, and the
    fillet has no openMotor counterpart at all.
  * `dxf` -- openMotor's Custom Grain carries a polygon in its own units; the
    round trip needs its `dxfUnit` handling, which Phase 3 pins from the clone.
  * anything openMotor does not have.

Property names below were read off the pinned clone's `Grain.props` dicts, not
guessed (docs/openmotor_notes.md records the transcript); an unrecognized key
is preserved in `MotorConfig.ric_raw` rather than dropped, so importing and
re-exporting a file this build does not fully understand still returns
openMotor's own data.
"""

import yaml

from rocket_sim.alerts import AlertKind, AlertLevel, SimAlert
from rocket_sim.motor import (
    GrainSpec, MotorConfig, NozzleSpec, SimSettings, propellant_from_dict,
    propellant_to_dict)

# uilib.fileIO.appVersion at the pinned commit. Files carry the app version,
# not a format version, so this rises with openMotor releases even when the
# layout does not change.
RIC_VERSION = (0, 6, 2)

# A .ric is not plain YAML. openMotor round-trips through pyyaml's FULL
# Dumper/Loader, and its header fields are Python objects: `version` is a
# tuple and `type` is the Enum member uilib.fileIO.fileTypes.MOTOR (== 3), so
# a genuine file reads
#
#     type: !!python/object/apply:uilib.fileIO.fileTypes
#     - 3
#     version: !!python/tuple
#     - 0
#     - 6
#     - 2
#
# and openMotor's loadFile compares `fileData['type'] != fileTypes.MOTOR` and
# `fileData['version'] == appVersion` (a tuple). A plain-YAML export therefore
# fails its type check outright, and a plain list version would crash its
# migration lookup (lists are unhashable). Verified against the pinned clone's
# actual saveFile/loadFile, not inferred from source.
#
# So: our EXPORT emits exactly those two tags, and our IMPORT accepts exactly
# those two tags on an otherwise-Safe loader. We do NOT use yaml.Loader --
# openMotor's full Loader will construct arbitrary Python objects from a
# malicious file, and that is a defect to quarantine, not to inherit.
_TUPLE_TAG = "tag:yaml.org,2002:python/tuple"
_FILETYPES_TAG = "tag:yaml.org,2002:python/object/apply:uilib.fileIO.fileTypes"
_MOTOR_FILETYPE_VALUE = 3       # uilib.fileIO.fileTypes.MOTOR.value


class _RicLoader(yaml.SafeLoader):
    """SafeLoader plus the two tags a genuine openMotor file carries."""


_RicLoader.add_constructor(
    _TUPLE_TAG, lambda loader, node: tuple(loader.construct_sequence(node)))
# The enum constructs to "motor" so `loads` can keep one type check for both
# our own files and openMotor's; any other fileTypes value stays an int and
# fails that check with a clear message (a .ric holding preferences is not a
# motor, whatever the extension says).
_RicLoader.add_constructor(
    _FILETYPES_TAG,
    lambda loader, node: ("motor"
                          if loader.construct_sequence(node) == [_MOTOR_FILETYPE_VALUE]
                          else "not-a-motor"))


class _OpenMotorHeader(tuple):
    """Marker for the two header values that must carry a python tag."""
    tag = None


class _VersionTuple(_OpenMotorHeader):
    tag = _TUPLE_TAG


class _MotorFileType(_OpenMotorHeader):
    tag = _FILETYPES_TAG


class _RicDumper(yaml.SafeDumper):
    """SafeDumper that can emit the two tagged header fields."""


_RicDumper.add_multi_representer(
    _OpenMotorHeader,
    lambda dumper, value: dumper.represent_sequence(value.tag, list(value)))

# our shape key -> openMotor `Grain.geomName`
GRAIN_TYPE_NAMES = {
    "bates": "BATES",
    "finocyl": "Finocyl",
    "moon": "Moon Burner",
    "xcore": "X Core",
    "cgrain": "C Grain",
    "dgrain": "D Grain",
    "rodtube": "Rod and Tube",
    "conical": "Conical",
    "star": "Star Grain",
    "dxf": "Custom Grain",
    "endburner": "End Burner",
}
_TYPE_TO_SHAPE = {v: k for k, v in GRAIN_TYPE_NAMES.items()}

# openMotor's EndBurningGrain inherits Grain, not PerforatedGrain, so it has no
# inhibitedEnds property at all. Writing one would be a key openMotor ignores,
# and reading one would invent a face it does not model.
NO_INHIBITED_ENDS = frozenset({"endburner"})

# Shapes whose parameters have no faithful openMotor equivalent. We write our
# own properties under this key so the file round-trips through us, and warn
# that openMotor will not read them.
UNMAPPABLE_SHAPES = ("star", "dxf")
ROCKET_SIM_PROPERTIES = "rocketSimProperties"

# our field -> (openMotor property, is_diameter)
_PROPERTY_MAPS = {
    "bates": {"outer_radius": ("diameter", True),
              "core_radius": ("coreDiameter", True),
              "length": ("length", False)},
    "finocyl": {"outer_radius": ("diameter", True),
                "core_radius": ("coreDiameter", True),
                "fin_count": ("numFins", False),
                "fin_width": ("finWidth", False),
                "fin_length": ("finLength", False),
                "length": ("length", False)},
    "moon": {"outer_radius": ("diameter", True),
             "core_radius": ("coreDiameter", True),
             "core_offset": ("coreOffset", False),
             "length": ("length", False)},
    "xcore": {"outer_radius": ("diameter", True),
              "slot_width": ("slotWidth", False),
              "slot_length": ("slotLength", False),
              "length": ("length", False)},
    "cgrain": {"outer_radius": ("diameter", True),
               "slot_width": ("slotWidth", False),
               "slot_offset": ("slotOffset", False),
               "length": ("length", False)},
    "dgrain": {"outer_radius": ("diameter", True),
               "slot_offset": ("slotOffset", False),
               "length": ("length", False)},
    "rodtube": {"outer_radius": ("diameter", True),
                "rod_radius": ("rodDiameter", True),
                "core_radius": ("coreDiameter", True),
                "length": ("length", False)},
    "conical": {"outer_radius": ("diameter", True),
                "forward_core_radius": ("forwardCoreDiameter", True),
                "aft_core_radius": ("aftCoreDiameter", True),
                "length": ("length", False)},
    "endburner": {"outer_radius": ("diameter", True),
                  "length": ("length", False)},
}

# openMotor properties that model a feature our geometry does not have. We
# write the value that makes openMotor's grain equal ours, and refuse to import
# anything else rather than silently simulating a different grain:
#
#   supportDiameter -- openMotor's rod may be a hollow tube around an inert
#       support; RodTubeGrainParams has a solid rod.
#   invertedFins    -- openMotor's fins may point inward from the core wall;
#       FinocylGrainParams only grows them outward.
_FIXED_PROPERTIES = {
    "rodtube": {"supportDiameter": 0.0},
    "finocyl": {"invertedFins": False},
}

_NOZZLE_MAP = {
    "throat_diameter": "throat",
    "exit_diameter": "exit",
    "throat_length": "throatLength",
    "div_angle_deg": "divAngle",
    "conv_angle_deg": "convAngle",
    "efficiency": "efficiency",
    "erosion_coeff": "erosionCoeff",
    "slag_coeff": "slagCoeff",
}

# Exactly the keys of openMotor's `MotorConfig.props`, minus burnoutThrustThres
# which needs a unit conversion and is handled separately. igniterPressure is
# NOT here: openMotor deleted it from the motor config in 0.4.0 -> 0.5.0.
#
# Completeness matters on export. openMotor's FloatProperty initializes to its
# *minimum*, and `setProperties` skips keys it does not find, so a config block
# missing maxMachNumber hands openMotor maxMachNumber = 0, not 0.7.
_CONFIG_MAP = {
    "amb_pressure": "ambPressure",
    "timestep": "timestep",
    "burnout_web_thres": "burnoutWebThres",
    "map_dim": "mapDim",
    "max_pressure": "maxPressure",
    "max_mass_flux": "maxMassFlux",
    "min_port_throat": "minPortThroat",
    "max_mach_number": "maxMachNumber",
    "sep_pressure_ratio": "sepPressureRatio",
    "flow_separation_warn_percent": "flowSeparationWarnPercent",
}


def _grain_to_ric(grain, index):
    where = f"grain {index + 1}"
    if grain.type in UNMAPPABLE_SHAPES:
        # Do not fake openMotor's property names for a shape we parameterize
        # differently -- it would import as a silently different grain.
        alert = SimAlert(
            AlertLevel.WARNING, AlertKind.GEOMETRY,
            f"openMotor parameterizes {GRAIN_TYPE_NAMES[grain.type]} differently; "
            f"this grain is written under {ROCKET_SIM_PROPERTIES!r} and openMotor "
            f"will not load it", where)
        properties = {ROCKET_SIM_PROPERTIES: dict(grain.properties),
                      "inhibitedEnds": grain.inhibited_ends}
        return {"type": GRAIN_TYPE_NAMES[grain.type], "properties": properties}, [alert]

    properties = {}
    for ours, (theirs, is_diameter) in _PROPERTY_MAPS[grain.type].items():
        value = grain.properties[ours]
        properties[theirs] = value * 2.0 if is_diameter else value
    properties.update(_FIXED_PROPERTIES.get(grain.type, {}))
    if grain.type not in NO_INHIBITED_ENDS:
        properties["inhibitedEnds"] = grain.inhibited_ends
    return {"type": GRAIN_TYPE_NAMES[grain.type], "properties": properties}, []


def _grain_from_ric(entry, index):
    where = f"grain {index + 1}"
    ric_type = entry["type"]
    if ric_type not in _TYPE_TO_SHAPE:
        raise ValueError(f"{where}: unsupported openMotor grain type {ric_type!r}")
    shape = _TYPE_TO_SHAPE[ric_type]
    incoming = dict(entry["properties"])
    inhibited = incoming.pop("inhibitedEnds", "Neither")
    if shape in NO_INHIBITED_ENDS:
        inhibited = "Neither"

    if shape in UNMAPPABLE_SHAPES:
        if ROCKET_SIM_PROPERTIES not in incoming:
            raise ValueError(
                f"{where}: {ric_type} written by openMotor cannot be imported -- "
                f"its parameters do not map onto ours (see fileio/ric.py)")
        return GrainSpec(type=shape, properties=dict(incoming[ROCKET_SIM_PROPERTIES]),
                         inhibited_ends=inhibited)

    for theirs, required in _FIXED_PROPERTIES.get(shape, {}).items():
        if theirs in incoming and incoming.pop(theirs) != required:
            raise ValueError(
                f"{where}: {ric_type} sets {theirs!r}, which this build's "
                f"geometry does not model; only {required!r} can be imported")

    properties = {}
    for ours, (theirs, is_diameter) in _PROPERTY_MAPS[shape].items():
        if theirs not in incoming:
            raise ValueError(f"{where}: {ric_type} is missing {theirs!r}")
        value = incoming.pop(theirs)
        properties[ours] = value / 2.0 if is_diameter else value
    return GrainSpec(type=shape, properties=properties, inhibited_ends=inhibited)


def to_dict(config):
    """(ric document, alerts). Warnings name every field openMotor will not
    understand; nothing is dropped silently."""
    alerts = []
    grains = []
    for i, grain in enumerate(config.grains):
        entry, grain_alerts = _grain_to_ric(grain, i)
        grains.append(entry)
        alerts.extend(grain_alerts)

    settings = vars(config.settings)
    ric_config = {theirs: settings[ours] for ours, theirs in _CONFIG_MAP.items()}
    # openMotor stores this threshold as a percentage of peak thrust.
    ric_config["burnoutThrustThres"] = settings["burnout_thrust_thres"] * 100.0

    nozzle = vars(config.nozzle)
    doc = {
        "version": list(RIC_VERSION),
        "type": "motor",
        "data": {
            "config": {**config.ric_raw.get("config", {}), **ric_config},
            "nozzle": {**config.ric_raw.get("nozzle", {}),
                       **{theirs: nozzle[ours] for ours, theirs in _NOZZLE_MAP.items()}},
            "propellant": propellant_to_dict(config.propellant),
            "grains": grains,
        },
    }
    alerts.append(SimAlert(
        AlertLevel.MESSAGE, AlertKind.VALUE,
        "engine choice, 3D grid settings, igniter, erosive flag, Cd and c* "
        "efficiency have no .ric field and are not exported"))
    if config.propellant.psi != 0.0 or config.propellant.sigma_p != 0.0:
        # The keys are written (openMotor's setProperties skips unknown keys,
        # and OUR re-import restores them), but openMotor simulates without
        # the corrections -- results will differ over there.
        alerts.append(SimAlert(
            AlertLevel.WARNING, AlertKind.VALUE,
            "two-phase (psi/Cs) and sigma_p corrections have no openMotor "
            "equivalent; openMotor will simulate this motor without them",
            "propellant"))
    return doc, alerts


def from_dict(doc):
    version = tuple(doc.get("version", RIC_VERSION))
    if version[0] > RIC_VERSION[0] or (version[0] == RIC_VERSION[0]
                                       and version[1] > RIC_VERSION[1]):
        raise ValueError(f"openMotor file version {version} is newer than the "
                         f"{RIC_VERSION} this build reads")
    data = doc["data"]

    incoming_config = dict(data.get("config", {}))
    settings = SimSettings()
    for ours, theirs in _CONFIG_MAP.items():
        if theirs in incoming_config:
            setattr(settings, ours, incoming_config.pop(theirs))
    if "burnoutThrustThres" in incoming_config:
        settings.burnout_thrust_thres = incoming_config.pop("burnoutThrustThres") / 100.0

    incoming_nozzle = dict(data.get("nozzle", {}))
    nozzle = NozzleSpec()
    for ours, theirs in _NOZZLE_MAP.items():
        if theirs in incoming_nozzle:
            setattr(nozzle, ours, incoming_nozzle.pop(theirs))

    config = MotorConfig(
        grains=[_grain_from_ric(g, i) for i, g in enumerate(data["grains"])],
        nozzle=nozzle,
        settings=settings,
        propellant=propellant_from_dict(data["propellant"]),
    )
    # An imported .ric describes an openMotor motor, so it opens in the mode
    # that reproduces openMotor: quasi-steady, no c* efficiency, no erosion.
    config.rsim.engine = "0d_qs"
    config.rsim.cstar_eff = 1.0
    config.rsim.erosive_enabled = False
    # Anything this build does not model, kept so export gives it back.
    leftovers = {k: v for k, v in
                 (("config", incoming_config), ("nozzle", incoming_nozzle)) if v}
    config.ric_raw = leftovers
    return config


def dumps(config):
    """`to_dict` stays a plain-python document; the python tags openMotor's
    loader insists on are applied here, at the serialization boundary."""
    doc, alerts = to_dict(config)
    doc["version"] = _VersionTuple(doc["version"])
    doc["type"] = _MotorFileType((_MOTOR_FILETYPE_VALUE,))
    return (yaml.dump(doc, Dumper=_RicDumper, sort_keys=False,
                      default_flow_style=False), alerts)


def loads(text):
    try:
        doc = yaml.load(text, Loader=_RicLoader)
    except yaml.YAMLError as exc:
        # Normalized so callers can treat "bad file" uniformly: pyyaml's
        # ScannerError/ConstructorError do not derive from ValueError.
        raise ValueError(f"not a readable .ric file: {exc}") from exc
    if not isinstance(doc, dict) or doc.get("type") != "motor":
        raise ValueError("not an openMotor .ric motor file")
    return from_dict(doc)


def save(config, path):
    text, alerts = dumps(config)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return alerts


def load(path):
    with open(path, encoding="utf-8") as handle:
        return loads(handle.read())
