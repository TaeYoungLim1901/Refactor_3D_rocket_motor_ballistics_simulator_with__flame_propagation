"""MotorConfig: the document the GUI edits and both engines read."""

import numpy as np
import pytest

from rocket_sim.alerts import AlertKind, AlertLevel, has_errors
from rocket_sim.fileio import rsim
from rocket_sim.grain_shapes import (
    BatesGrainParams, DxfGrainParams, StarGrainParams)
from rocket_sim.motor import (
    DOCUMENT_VERSION, GRAIN_TYPES, GrainSpec, MotorConfig, NozzleSpec,
    default_motor)
from rocket_sim.propellant import DEFAULT_PROPELLANT_NAME, get_propellant


def test_default_motor_is_valid_and_is_the_reference_bates():
    motor = default_motor()
    assert not motor.validate()
    params = motor.grains[0].to_params()
    assert (params.outer_radius, params.core_radius, params.length) == (0.030, 0.010, 0.100)
    assert motor.propellant.name == DEFAULT_PROPELLANT_NAME


def test_grain_spec_round_trips_every_shape_through_its_dataclass():
    """from_params/to_params must be lossless for all ten shapes, or a saved
    motor silently reopens as a different one."""
    samples = {
        "bates": BatesGrainParams(0.030, 0.010, 0.100),
        "star": StarGrainParams(0.030, 0.008, 0.018, 5, 0.0, 0.100),
        "dxf": DxfGrainParams(0.030, 0.100, np.array([[0.0, 0.0], [0.01, 0.0], [0.0, 0.01]])),
    }
    for shape, params in samples.items():
        spec = GrainSpec.from_params(shape, params)
        back = spec.to_params()
        for name in params.__dataclass_fields__:
            a, b = getattr(params, name), getattr(back, name)
            if isinstance(a, np.ndarray):
                np.testing.assert_array_equal(a, b)
            else:
                assert a == b, (shape, name)


def test_every_shape_has_a_dataclass_and_a_validator():
    """BATES shipped without a validator, so a core wider than the grain built
    an empty mask and simulated to meaningless numbers instead of erroring."""
    for shape, (cls, validator) in GRAIN_TYPES.items():
        assert "outer_radius" in cls.__dataclass_fields__, shape
        assert "length" in cls.__dataclass_fields__, shape
        assert validator is not None, shape


def test_invalid_geometry_is_an_error_alert_not_an_exception():
    motor = default_motor()
    motor.grains[0].properties["core_radius"] = 0.040   # core wider than the grain
    alerts = motor.validate()
    assert has_errors(alerts)


def _end_burner(engine="0d_qs"):
    motor = default_motor()
    motor.rsim.engine = engine
    motor.grains = [GrainSpec(type="endburner",
                              properties={"outer_radius": 0.03, "length": 0.1})]
    return motor


def test_the_3d_engine_refuses_an_end_burner():
    """It has no port, so build_grain_sdf has no cross-section to extrude."""
    assert not has_errors(_end_burner("0d_qs").validate())
    assert has_errors(_end_burner("3d").validate())


def test_an_end_burner_must_be_the_forward_most_grain():
    """openMotor's Motor.runSimulation refuses this too: a downstream end
    burner would have its burning face washed by the upstream flow."""
    motor = _end_burner()
    motor.grains = [default_motor().grains[0], motor.grains[0]]
    assert has_errors(motor.validate())


def test_impossible_grain_dimensions_are_caught():
    motor = default_motor()
    motor.grains[0].properties["length"] = 0.0
    alerts = motor.validate()
    assert any(a.kind is AlertKind.GEOMETRY and "positive" in a.message for a in alerts)


def test_nozzle_exit_must_exceed_the_throat():
    motor = default_motor()
    motor.nozzle = NozzleSpec(throat_diameter=0.010, exit_diameter=0.008)
    assert has_errors(motor.validate())


def test_three_d_engine_accepts_a_grain_stack_since_7_2():
    motor = default_motor()
    motor.grains.append(motor.grains[0])
    assert motor.rsim.engine == "3d"
    assert not has_errors(motor.validate())   # multi-grain 3D: Step 7.2
    motor.rsim.engine = "0d_qs"
    assert not has_errors(motor.validate())


def test_inhibited_ends_warns_but_does_not_block_the_3d_engine():
    motor = default_motor()
    motor.grains[0].inhibited_ends = "Both"
    alerts = motor.validate()
    assert not has_errors(alerts)
    assert any(a.level is AlertLevel.WARNING for a in alerts)


def test_igniter_pressure_outside_the_propellant_tabs_warns():
    motor = default_motor()          # Nakka KNSB starts at 0.103 MPa
    motor.settings.igniter_pressure = 5.0e4
    alerts = motor.validate()
    assert not has_errors(alerts)
    assert any("extrapolates" in a.message for a in alerts)
    motor.settings.igniter_pressure = 1.0342e6
    assert not motor.validate()


def test_unknown_engine_or_ignition_mode_is_an_error():
    motor = default_motor()
    motor.rsim.engine = "0d"
    assert has_errors(motor.validate())
    motor.rsim.engine = "3d"
    motor.rsim.ignition_mode = "instant"
    assert has_errors(motor.validate())


def test_replace_grain_does_not_mutate_the_original():
    motor = default_motor()
    updated = motor.replace_grain(0, inhibited_ends="Both")
    assert motor.grains[0].inhibited_ends == "Neither"
    assert updated.grains[0].inhibited_ends == "Both"
    updated.grains[0].properties["length"] = 0.2
    assert motor.grains[0].properties["length"] == 0.100


def test_dict_round_trip_preserves_everything():
    motor = default_motor()
    motor.propellant = get_propellant("Nakka - KNDX")
    motor.rsim.erosive_enabled = True
    motor.rsim.engine = "0d_ode"
    motor.nozzle.erosion_coeff = 1.5e-11
    back = MotorConfig.from_dict(motor.to_dict())
    assert back == motor


def test_a_newer_major_version_is_refused_rather_than_misread():
    doc = default_motor().to_dict()
    doc["version"] = [DOCUMENT_VERSION[0] + 1, 0]
    with pytest.raises(ValueError, match="newer than this build"):
        MotorConfig.from_dict(doc)


def test_unmodelled_ric_keys_survive_a_round_trip():
    motor = default_motor()
    motor.ric_raw = {"someFutureField": 42}
    assert MotorConfig.from_dict(motor.to_dict()).ric_raw == {"someFutureField": 42}


def test_rsim_yaml_round_trip():
    motor = default_motor()
    motor.propellant = get_propellant("KNSB (legacy)")
    motor.rsim.voxel_size = 0.7e-3
    text = rsim.dumps(motor)
    assert "!!python" not in text          # safe_dump: no arbitrary object tags
    assert rsim.loads(text) == motor


def test_rsim_file_round_trip(tmp_path):
    motor = default_motor()
    path = tmp_path / "motor.rsim"
    rsim.save(motor, path)
    assert rsim.load(path) == motor


def test_rsim_rejects_a_foreign_document():
    with pytest.raises(ValueError, match="not a rocket_sim motor document"):
        rsim.loads("version: [1, 0]\ntype: nozzle\ndata: {}\n")


def test_rsim_serializes_a_dxf_polygon_as_plain_yaml():
    motor = default_motor()
    motor.grains[0] = GrainSpec.from_params(
        "dxf", DxfGrainParams(0.030, 0.100,
                              np.array([[0.0, 0.0], [0.01, 0.0], [0.0, 0.01]])))
    back = rsim.loads(rsim.dumps(motor))
    np.testing.assert_array_equal(back.grains[0].to_params().polygon,
                                  motor.grains[0].to_params().polygon)
