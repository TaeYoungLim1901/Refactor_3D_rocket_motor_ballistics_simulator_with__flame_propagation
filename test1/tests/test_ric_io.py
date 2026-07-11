"""openMotor .ric interop.

The property names here were read off the pinned clone's `Grain.props` dicts
(docs/openmotor_notes.md). What these tests pin is the shape of the conversion:
diameters vs radii, what survives a round trip, and that the lossy cases refuse
rather than guess.
"""

import numpy as np
import pytest
import yaml

from rocket_sim.alerts import AlertLevel
from rocket_sim.fileio import ric
from rocket_sim.grain_shapes import (
    BatesGrainParams, DxfGrainParams, MoonGrainParams, StarGrainParams)
from rocket_sim.motor import GrainSpec, default_motor
from rocket_sim.propellant import get_propellant


def _openmotor_bates_ric():
    """Hand-written the way openMotor would: diameters, camelCase, percent."""
    return {
        "version": [0, 4, 0],
        "type": "motor",
        "data": {
            "config": {"ambPressure": 101325.0, "timestep": 0.03,
                       "burnoutWebThres": 2.54e-4, "burnoutThrustThres": 0.1,
                       "mapDim": 750, "igniterPressure": 1034250.0},
            "nozzle": {"throat": 0.01, "exit": 0.025, "efficiency": 0.9,
                       "divAngle": 15.0, "convAngle": 45.0,
                       "throatLength": 0.0025, "slagCoeff": 0.0,
                       "erosionCoeff": 0.0},
            "propellant": {"name": "Nakka - KNSB", "density": 1750.0,
                           "tabs": [{"minPressure": 103425.0, "maxPressure": 10673460.0,
                                     "a": 1.9253259619746373e-06, "n": 0.625,
                                     "k": 1.1361, "t": 1520.0, "m": 39.9}]},
            "grains": [{"type": "BATES",
                        "properties": {"diameter": 0.06, "coreDiameter": 0.02,
                                       "length": 0.1, "inhibitedEnds": "Both"}}],
        },
    }


def test_import_converts_diameters_to_radii():
    config = ric.from_dict(_openmotor_bates_ric())
    params = config.grains[0].to_params()
    assert (params.outer_radius, params.core_radius, params.length) == (0.03, 0.01, 0.1)
    assert config.grains[0].inhibited_ends == "Both"


def test_import_converts_the_thrust_threshold_from_percent():
    config = ric.from_dict(_openmotor_bates_ric())
    assert config.settings.burnout_thrust_thres == pytest.approx(0.001)


def test_import_reads_the_nozzle_and_leaves_no_cstar_efficiency():
    config = ric.from_dict(_openmotor_bates_ric())
    assert config.nozzle.throat_diameter == 0.01
    assert config.nozzle.exit_diameter == 0.025
    assert config.nozzle.efficiency == 0.9
    assert config.nozzle.throat_length == 0.0025
    # openMotor has no c* efficiency, and opens in the mode that reproduces it
    assert config.rsim.cstar_eff == 1.0
    assert config.rsim.engine == "0d_qs"
    assert config.rsim.erosive_enabled is False


def test_export_round_trips_the_mappable_shapes():
    for shape, params in (
            ("bates", BatesGrainParams(0.030, 0.010, 0.100)),
            ("moon", MoonGrainParams(0.030, 0.010, 0.004, 0.100))):
        motor = default_motor()
        motor.grains = [GrainSpec.from_params(shape, params, "Top")]
        doc, _ = ric.to_dict(motor)
        back = ric.from_dict(doc)
        assert back.grains[0].type == shape
        assert back.grains[0].inhibited_ends == "Top"
        for key, value in motor.grains[0].properties.items():
            assert back.grains[0].properties[key] == pytest.approx(value)


def test_export_writes_openmotor_diameters():
    motor = default_motor()
    doc, _ = ric.to_dict(motor)
    props = doc["data"]["grains"][0]["properties"]
    assert props == {"diameter": 0.06, "coreDiameter": 0.02,
                     "length": 0.1, "inhibitedEnds": "Neither"}
    assert doc["data"]["config"]["burnoutThrustThres"] == pytest.approx(0.1)


def test_export_says_out_loud_what_it_cannot_carry():
    motor = default_motor()
    motor.rsim.erosive_enabled = True
    _, alerts = ric.to_dict(motor)
    text = " ".join(a.message for a in alerts)
    assert "erosive" in text and "c*" in text
    assert all(a.level is not AlertLevel.ERROR for a in alerts)


def test_a_star_grain_warns_and_still_round_trips_through_us():
    motor = default_motor()
    motor.grains = [GrainSpec.from_params(
        "star", StarGrainParams(0.030, 0.008, 0.018, 5, 0.001, 0.100))]
    doc, alerts = ric.to_dict(motor)
    assert any(a.level is AlertLevel.WARNING and "openMotor" in a.message
               for a in alerts)
    back = ric.from_dict(doc)
    assert back.grains[0].properties == motor.grains[0].properties


def test_an_openmotor_star_is_refused_rather_than_misread():
    doc = _openmotor_bates_ric()
    doc["data"]["grains"] = [{"type": "Star Grain",
                              "properties": {"diameter": 0.06, "numPoints": 5,
                                             "pointLength": 0.01, "pointWidth": 0.005}}]
    with pytest.raises(ValueError, match="do not map onto ours"):
        ric.from_dict(doc)


def test_a_hollow_rod_and_tube_support_is_refused():
    """openMotor's rod may be a tube around an inert support; ours is solid."""
    doc = _openmotor_bates_ric()
    doc["data"]["grains"] = [{"type": "Rod and Tube",
                              "properties": {"diameter": 0.06, "coreDiameter": 0.04,
                                             "rodDiameter": 0.02, "supportDiameter": 0.005,
                                             "length": 0.1, "inhibitedEnds": "Neither"}}]
    with pytest.raises(ValueError, match="supportDiameter"):
        ric.from_dict(doc)
    doc["data"]["grains"][0]["properties"]["supportDiameter"] = 0.0
    assert ric.from_dict(doc).grains[0].properties["rod_radius"] == 0.01


def test_inverted_finocyl_fins_are_refused():
    doc = _openmotor_bates_ric()
    doc["data"]["grains"] = [{"type": "Finocyl",
                              "properties": {"diameter": 0.06, "coreDiameter": 0.02,
                                             "numFins": 4, "finWidth": 0.003,
                                             "finLength": 0.008, "invertedFins": True,
                                             "length": 0.1, "inhibitedEnds": "Neither"}}]
    with pytest.raises(ValueError, match="invertedFins"):
        ric.from_dict(doc)
    doc["data"]["grains"][0]["properties"]["invertedFins"] = False
    assert ric.from_dict(doc).grains[0].properties["fin_count"] == 4


def test_export_writes_every_config_key_openmotor_reads():
    """openMotor's FloatProperty initializes to its MINIMUM and setProperties
    skips unknown keys, so an omitted maxMachNumber silently becomes 0, not
    0.7. Export must therefore be complete -- and must not resurrect
    igniterPressure, which openMotor deleted from the motor config in 0.5.0."""
    out, _ = ric.to_dict(default_motor())
    written = set(out["data"]["config"])
    assert written == {
        "ambPressure", "timestep", "burnoutWebThres", "burnoutThrustThres",
        "mapDim", "maxPressure", "maxMassFlux", "minPortThroat",
        "maxMachNumber", "sepPressureRatio", "flowSeparationWarnPercent"}
    assert "igniterPressure" not in written


def test_an_unknown_grain_type_is_refused():
    doc = _openmotor_bates_ric()
    doc["data"]["grains"] = [{"type": "Spiral Grain", "properties": {}}]
    with pytest.raises(ValueError, match="unsupported openMotor grain type"):
        ric.from_dict(doc)


def test_an_end_burner_round_trips_without_an_inhibited_ends_key():
    """openMotor's EndBurningGrain inherits Grain, not PerforatedGrain, so it
    has no inhibitedEnds property. Writing one would be noise openMotor drops;
    reading one would invent a face it does not model."""
    doc = _openmotor_bates_ric()
    doc["data"]["grains"] = [{"type": "End Burner",
                              "properties": {"diameter": 0.06, "length": 0.1}}]
    config = ric.from_dict(doc)
    grain = config.grains[0]
    assert grain.type == "endburner"
    assert grain.properties == {"outer_radius": 0.03, "length": 0.1}

    out, _ = ric.to_dict(config)
    assert out["data"]["grains"][0] == {
        "type": "End Burner", "properties": {"diameter": 0.06, "length": 0.1}}


def test_a_missing_property_is_refused_rather_than_defaulted():
    doc = _openmotor_bates_ric()
    del doc["data"]["grains"][0]["properties"]["coreDiameter"]
    with pytest.raises(ValueError, match="missing 'coreDiameter'"):
        ric.from_dict(doc)


def test_unmodelled_openmotor_fields_survive_import_and_export():
    doc = _openmotor_bates_ric()
    doc["data"]["config"]["someFutureLimit"] = 0.7
    doc["data"]["nozzle"]["someFutureKnob"] = 3
    config = ric.from_dict(doc)
    out, _ = ric.to_dict(config)
    assert out["data"]["config"]["someFutureLimit"] == 0.7
    assert out["data"]["nozzle"]["someFutureKnob"] == 3


def test_a_newer_ric_version_is_refused():
    doc = _openmotor_bates_ric()
    doc["version"] = [0, 7, 0]
    with pytest.raises(ValueError, match="newer than"):
        ric.from_dict(doc)


def test_the_version_openmotor_writes_today_is_accepted():
    doc = _openmotor_bates_ric()
    doc["version"] = list(ric.RIC_VERSION)
    assert ric.from_dict(doc).grains[0].type == "bates"


def test_the_file_carries_openmotors_python_tags(tmp_path):
    """A .ric is NOT plain YAML, and an earlier version of this test asserted
    that it was -- which is exactly why export was broken. openMotor round-trips
    through pyyaml's FULL Dumper/Loader: its `version` is a Python tuple and its
    `type` is the Enum uilib.fileIO.fileTypes.MOTOR, and its loadFile checks
    `fileData['type'] != fileTypes.MOTOR` and `fileData['version'] == (0,6,2)`.
    A plain-YAML export fails the type check outright ("Loaded data type did
    not match expected type", verified against the pinned clone's own
    loadFile), and a plain-list version would crash its migration lookup
    (lists are unhashable). The two header tags are the contract."""
    motor = default_motor()
    motor.propellant = get_propellant("Nakka - KNDX")
    path = tmp_path / "motor.ric"
    alerts = ric.save(motor, path)
    assert alerts                                   # always reports the dropped rsim block
    text = path.read_text(encoding="utf-8")
    assert "version: !!python/tuple" in text
    assert "type: !!python/object/apply:uilib.fileIO.fileTypes" in text
    # ... and the tags are confined to those two header fields: the data block
    # alone is still safe YAML.
    assert yaml.safe_load(text.split("data:", 1)[1])

    back = ric.load(path)
    assert back.propellant == motor.propellant
    assert back.grains == motor.grains


def test_a_genuine_openmotor_file_with_python_tags_imports():
    """The byte-level format of the pinned clone's own saveFile: yaml.dump of a
    dict holding the version tuple and the fileTypes Enum. yaml.safe_load
    raises ConstructorError on it, so accepting it takes our extended loader --
    and refusing to accept it is what "import openMotor file" failing looked
    like."""
    doc = _openmotor_bates_ric()
    text = (
        "data:\n"
        + "\n".join("  " + line for line in
                    yaml.safe_dump(doc["data"], default_flow_style=False).splitlines())
        + "\ntype: !!python/object/apply:uilib.fileIO.fileTypes\n- 3\n"
        + "version: !!python/tuple\n- 0\n- 6\n- 2\n")
    with pytest.raises(yaml.YAMLError):
        yaml.safe_load(text)                        # the tags really do need us
    config = ric.loads(text)
    assert config.grains[0].type == "bates"
    assert config.rsim.engine == "0d_qs"


def test_a_tagged_non_motor_filetype_is_refused():
    """fileTypes.PROPELLANTS is 2: a propellant library saved by openMotor is a
    .ric-shaped file that is not a motor."""
    with pytest.raises(ValueError, match="not an openMotor"):
        ric.loads("data: {}\n"
                  "type: !!python/object/apply:uilib.fileIO.fileTypes\n- 2\n"
                  "version: !!python/tuple\n- 0\n- 6\n- 2\n")


def test_corrupted_yaml_raises_valueerror_not_a_pyyaml_type():
    """gui/document.py catches (OSError, ValueError, KeyError); pyyaml's
    ScannerError/ConstructorError are none of those, so an unwrapped parse
    error would escape a Qt slot as an unhandled exception. The second case is
    also the security line: openMotor's own loader executes arbitrary tags, and
    ours must refuse them instead."""
    with pytest.raises(ValueError, match="not a readable"):
        ric.loads("{unclosed: [")
    with pytest.raises(ValueError, match="not a readable"):
        ric.loads("data: {}\ntype: !!python/object/apply:os.system ['echo pwned']\n"
                  "version: !!python/tuple [0, 6, 2]\n")


def test_a_foreign_file_is_refused():
    with pytest.raises(ValueError, match="not an openMotor"):
        ric.loads("version: [0, 4, 0]\ntype: propellant\ndata: {}\n")


def test_dxf_polygon_survives_our_own_ric_round_trip():
    motor = default_motor()
    motor.grains = [GrainSpec.from_params(
        "dxf", DxfGrainParams(0.030, 0.100,
                              np.array([[0.0, 0.0], [0.01, 0.0], [0.0, 0.01]])))]
    doc, alerts = ric.to_dict(motor)
    assert any(a.level is AlertLevel.WARNING for a in alerts)
    back = ric.from_dict(doc)
    np.testing.assert_array_equal(back.grains[0].to_params().polygon,
                                  motor.grains[0].to_params().polygon)
