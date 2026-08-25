from __future__ import annotations

from copy import deepcopy

import pytest
import yaml

from condensin_ii.config import (
    ConfigError,
    SimulationConfig,
    config_from_dict,
    dump_config,
    load_config,
)


@pytest.fixture
def valid_raw() -> dict:
    return {
        "schema_version": 2,
        "condition": {
            "condition_id": "E3",
            "motor_activity": "mixed",
            "bridge_present": True,
        },
        "polymer": {
            "dna_length_bp": 48_500,
            "bp_per_bead": 10,
            "bond_length_nm": 3.4,
            "persistence_length_nm": 50.0,
            "excluded_diameter_nm": 4.0,
            "maximum_bond_extension_nm": 0.4,
            "bond_stiffness_kj_per_mol_nm2": 2000.0,
            "excluded_epsilon_kj_per_mol": 4.0,
            "particle_mass_dalton": 100.0,
            "endpoint_guard_beads": 2,
        },
        "dynamics": {
            "temperature_kelvin": 300.0,
            "timestep_femtoseconds": 10.0,
            "collision_rate_per_picosecond": 0.01,
            "md_steps_per_block": 1_000,
            "blocks_per_motor_update": 2,
            "total_blocks": 1000,
            "save_every_blocks": 10,
            "crossing_check_every_blocks": 1,
        },
        "motor": {
            "enabled": True,
            "mode": "mixed",
            "initial_left_bead": 2_400,
            "initial_right_bead": 2_450,
            "step_size_bp": 100,
            "max_updates": 1_000,
            "two_sided_fraction": 0.5,
            "unbind_after_updates": 800,
        },
        "slip_link": {
            "enabled": True,
            "equilibrium_length_nm": 5.0,
            "stiffness_kj_per_mol_nm2": 20.0,
            "pre_equilibration_blocks": 10,
            "capture_radius_nm": 10.0,
            "activation_ramp_blocks": 10,
        },
        "geometry": {
            "geometry_id": "G00",
            "endpoint_separation_nm": 1000.0,
            "endpoint_tether_k_kj_per_mol_nm2": 20.0,
            "plane_enabled": False,
            "plane_z_nm": None,
            "plane_k_kj_per_mol_nm2": 0.0,
            "body_force_pn": [0.0, 0.0, 0.0],
            "endpoint_constant_force_pn": 0.0,
        },
        "platform": {"name": "cuda", "precision": "mixed", "device_index": 0},
        "seeds": {
            "initialization_seed": 11,
            "integrator_seed": 22,
            "motor_seed": 33,
        },
        "output": {
            "run_name": "mixed_rep00",
            "directory": "04-coupled-pilot/outfile",
            "checkpoint_every_blocks": 100,
        },
    }


def test_constructs_typed_config_and_derived_discretization(valid_raw):
    config = config_from_dict(valid_raw)

    assert isinstance(config, SimulationConfig)
    assert config.polymer.n_beads == 4_850
    assert config.motor_step_beads == 10
    assert config.motor.uses_mixture
    assert config.condition.active_extrusion
    assert config.condition.scientific_role == "active_mixed_extrusion"


def test_yaml_load_and_dump_round_trip(valid_raw, tmp_path):
    source = tmp_path / "input.yaml"
    source.write_text(yaml.safe_dump(valid_raw), encoding="utf-8")

    config = load_config(source)
    destination = dump_config(config, tmp_path / "canonical.yaml")

    assert load_config(destination) == config
    assert "schema_version: 2" in destination.read_text(encoding="utf-8")


@pytest.mark.parametrize("version", [0, 3, "2", True])
def test_rejects_unsupported_or_noninteger_schema_version(valid_raw, version):
    valid_raw["schema_version"] = version
    with pytest.raises(ConfigError, match="schema_version"):
        config_from_dict(valid_raw)


def test_schema_v1_active_config_migrates_to_v2(valid_raw):
    legacy = deepcopy(valid_raw)
    legacy["schema_version"] = 1
    del legacy["condition"]
    config = config_from_dict(legacy)
    assert config.schema_version == 2
    assert config.condition.condition_id == "E3"


def test_schema_v1_ambiguous_bridge_control_requires_annotation(valid_raw):
    legacy = deepcopy(valid_raw)
    legacy["schema_version"] = 1
    del legacy["condition"]
    legacy["motor"]["enabled"] = False
    legacy["motor"]["mode"] = "two_sided"
    legacy["motor"]["unbind_after_updates"] = None
    legacy["slip_link"]["enabled"] = True
    with pytest.raises(ConfigError, match="ambiguous between C1 and C2"):
        config_from_dict(legacy)


def test_rejects_empty_yaml(tmp_path):
    source = tmp_path / "empty.yaml"
    source.write_text("", encoding="utf-8")

    with pytest.raises(ConfigError, match="root must be a mapping"):
        load_config(source)


@pytest.mark.parametrize(
    ("section", "unit_key", "wrong_key"),
    [
        ("polymer", "bond_length_nm", "bond_length"),
        ("polymer", "maximum_bond_extension_nm", "maximum_bond_extension"),
        ("dynamics", "timestep_femtoseconds", "timestep"),
        ("slip_link", "stiffness_kj_per_mol_nm2", "stiffness"),
    ],
)
def test_unitless_physical_keys_are_rejected_as_unknown(
    valid_raw, section, unit_key, wrong_key
):
    valid_raw[section][wrong_key] = valid_raw[section].pop(unit_key)

    with pytest.raises(ConfigError, match=f"unknown {section} keys"):
        config_from_dict(valid_raw)


def test_rejects_unknown_top_level_key(valid_raw):
    valid_raw["legacy_options"] = {}
    with pytest.raises(ConfigError, match="unknown top-level keys"):
        config_from_dict(valid_raw)


def test_requires_all_top_level_sections(valid_raw):
    del valid_raw["seeds"]
    with pytest.raises(ConfigError, match="missing top-level keys: seeds"):
        config_from_dict(valid_raw)


def test_requires_exact_bead_discretization(valid_raw):
    valid_raw["polymer"]["dna_length_bp"] = 48_501
    with pytest.raises(ConfigError, match="must be divisible"):
        config_from_dict(valid_raw)


def test_requires_motor_steps_to_resolve_to_whole_beads(valid_raw):
    valid_raw["motor"]["step_size_bp"] = 95
    with pytest.raises(ConfigError, match="step_size_bp must be divisible"):
        config_from_dict(valid_raw)


@pytest.mark.parametrize(
    ("left", "right", "message"),
    [(1, 2_450, "endpoint guards"), (2_450, 2_450, "must be less")],
)
def test_checks_motor_indices_against_polymer(valid_raw, left, right, message):
    valid_raw["motor"]["initial_left_bead"] = left
    valid_raw["motor"]["initial_right_bead"] = right
    with pytest.raises(ConfigError, match=message):
        config_from_dict(valid_raw)


@pytest.mark.parametrize("fraction", [-0.01, 1.01, None])
def test_mixed_mode_requires_a_probability(valid_raw, fraction):
    valid_raw["motor"]["two_sided_fraction"] = fraction
    with pytest.raises(ConfigError, match="two_sided_fraction"):
        config_from_dict(valid_raw)


def test_nonmixed_mode_rejects_silently_ignored_mixture_fraction(valid_raw):
    valid_raw["motor"]["mode"] = "two_sided"
    with pytest.raises(ConfigError, match="only valid"):
        config_from_dict(valid_raw)


def test_unbind_cannot_be_scheduled_after_run_ends(valid_raw):
    valid_raw["motor"]["unbind_after_updates"] = 1_001
    with pytest.raises(ConfigError, match="cannot exceed"):
        config_from_dict(valid_raw)


def test_device_index_requires_a_device_platform(valid_raw):
    valid_raw["platform"]["name"] = "cpu"
    with pytest.raises(ConfigError, match="device_index is only valid"):
        config_from_dict(valid_raw)


def test_seed_streams_must_be_distinct(valid_raw):
    valid_raw["seeds"]["motor_seed"] = valid_raw["seeds"]["integrator_seed"]
    with pytest.raises(ConfigError, match="distinct values"):
        config_from_dict(valid_raw)


def test_zero_integrator_seed_is_rejected_as_nonreplayable(valid_raw):
    valid_raw["seeds"]["integrator_seed"] = 0
    with pytest.raises(ConfigError, match="integrator_seed"):
        config_from_dict(valid_raw)


@pytest.mark.parametrize("directory", ["/tmp/out", "../out", "phase/../../out"])
def test_output_directory_must_be_portable(valid_raw, directory):
    valid_raw["output"]["directory"] = directory
    with pytest.raises(ConfigError, match="must be relative"):
        config_from_dict(valid_raw)


def test_boolean_is_not_accepted_as_an_integer(valid_raw):
    valid_raw["dynamics"]["md_steps_per_block"] = True
    with pytest.raises(ConfigError, match="must be an integer"):
        config_from_dict(valid_raw)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf")])
def test_physical_values_must_be_finite(valid_raw, value):
    valid_raw["polymer"]["bond_length_nm"] = value
    with pytest.raises(ConfigError, match="must be finite"):
        config_from_dict(valid_raw)


def test_failed_validation_does_not_mutate_input(valid_raw):
    snapshot = deepcopy(valid_raw)
    config_from_dict(valid_raw)
    assert valid_raw == snapshot


def test_rejects_topologically_unsafe_maximum_bond_length(valid_raw):
    valid_raw["polymer"]["maximum_bond_extension_nm"] = 0.6
    with pytest.raises(ConfigError, match="maximum bond length"):
        config_from_dict(valid_raw)


def test_geometry_id_must_match_plane_and_body_force(valid_raw):
    valid_raw["geometry"]["geometry_id"] = "G11"
    with pytest.raises(ConfigError, match="does not match"):
        config_from_dict(valid_raw)


def test_enabled_observation_plane_is_the_u_shape_z0_surface(valid_raw):
    valid_raw["geometry"].update(
        geometry_id="G10",
        plane_enabled=True,
        plane_z_nm=1.0,
        plane_k_kj_per_mol_nm2=20.0,
    )
    with pytest.raises(ConfigError, match="plane_z_nm=0"):
        config_from_dict(valid_raw)


def test_endpoint_constant_force_is_independent_of_curtain_geometry(valid_raw):
    valid_raw["geometry"]["endpoint_constant_force_pn"] = 0.07
    config = config_from_dict(valid_raw)

    assert config.geometry.geometry_id == "G00"
    assert config.geometry.body_force_pn == [0.0, 0.0, 0.0]
    assert config.geometry.endpoint_constant_force_pn == pytest.approx(0.07)


def test_slip_link_activation_protocol_is_explicit_and_bounded(valid_raw):
    valid_raw["slip_link"]["capture_radius_nm"] = 4.0
    with pytest.raises(ConfigError, match="at least the equilibrium"):
        config_from_dict(valid_raw)

    valid_raw["slip_link"]["capture_radius_nm"] = 10.0
    valid_raw["slip_link"]["pre_equilibration_blocks"] = 995
    with pytest.raises(ConfigError, match="cannot exceed"):
        config_from_dict(valid_raw)


def test_cadences_must_divide_total_and_checkpoint_intervals(valid_raw):
    valid_raw["dynamics"]["total_blocks"] = 999
    with pytest.raises(ConfigError, match="must be divisible"):
        config_from_dict(valid_raw)
    valid_raw["dynamics"]["total_blocks"] = 1000
    valid_raw["output"]["checkpoint_every_blocks"] = 101
    with pytest.raises(ConfigError, match="checkpoint_every_blocks"):
        config_from_dict(valid_raw)


def test_active_motor_requires_slip_link(valid_raw):
    valid_raw["slip_link"]["enabled"] = False
    valid_raw["slip_link"]["pre_equilibration_blocks"] = 0
    valid_raw["slip_link"]["activation_ramp_blocks"] = 0
    with pytest.raises(ConfigError, match="requires slip_link"):
        config_from_dict(valid_raw)


@pytest.mark.parametrize(
    ("condition_id", "motor_activity", "bridge_present"),
    [
        ("C0", "none", False),
        ("C1", "frozen", True),
        ("C2", "atp_off", True),
        ("E1", "one_sided", True),
        ("E2", "two_sided", True),
        ("E3", "mixed", True),
    ],
)
def test_condition_ids_have_strict_machine_readable_semantics(
    valid_raw, condition_id, motor_activity, bridge_present
):
    valid_raw["condition"] = {
        "condition_id": condition_id,
        "motor_activity": motor_activity,
        "bridge_present": bridge_present,
    }
    if condition_id in {"C0", "C1", "C2"}:
        valid_raw["motor"].update(
            enabled=False,
            mode="two_sided",
            two_sided_fraction=None,
            unbind_after_updates=None,
        )
        valid_raw["slip_link"]["enabled"] = bridge_present
        if not bridge_present:
            valid_raw["slip_link"]["pre_equilibration_blocks"] = 0
            valid_raw["slip_link"]["activation_ramp_blocks"] = 0
    elif condition_id == "E1":
        valid_raw["motor"].update(
            mode="one_sided_left", two_sided_fraction=None
        )
    elif condition_id == "E2":
        valid_raw["motor"].update(mode="two_sided", two_sided_fraction=None)

    config = config_from_dict(valid_raw)

    assert config.condition.condition_id == condition_id
    assert config.condition.motor_activity == motor_activity
    assert config.condition.bridge_present is bridge_present


def test_condition_rejects_semantic_label_drift(valid_raw):
    valid_raw["condition"]["condition_id"] = "C2"
    with pytest.raises(ConfigError, match="condition fields do not match"):
        config_from_dict(valid_raw)


@pytest.mark.parametrize(
    ("condition_id", "motor_enabled", "slip_enabled", "motor_mode"),
    [
        ("C0", False, True, "two_sided"),
        ("C1", True, True, "two_sided"),
        ("C2", False, True, "mixed"),
        ("E1", True, True, "two_sided"),
        ("E2", True, True, "one_sided_left"),
        ("E3", True, False, "mixed"),
    ],
)
def test_condition_cross_validates_motor_slip_and_mode(
    valid_raw, condition_id, motor_enabled, slip_enabled, motor_mode
):
    semantics = {
        "C0": ("none", False),
        "C1": ("frozen", True),
        "C2": ("atp_off", True),
        "E1": ("one_sided", True),
        "E2": ("two_sided", True),
        "E3": ("mixed", True),
    }[condition_id]
    valid_raw["condition"] = {
        "condition_id": condition_id,
        "motor_activity": semantics[0],
        "bridge_present": semantics[1],
    }
    valid_raw["motor"]["enabled"] = motor_enabled
    valid_raw["motor"]["mode"] = motor_mode
    valid_raw["motor"]["two_sided_fraction"] = (
        0.5 if motor_mode == "mixed" else None
    )
    valid_raw["motor"]["unbind_after_updates"] = (
        None if condition_id in {"C0", "C1", "C2"} else 800
    )
    valid_raw["slip_link"]["enabled"] = slip_enabled
    if not slip_enabled:
        valid_raw["slip_link"]["pre_equilibration_blocks"] = 0
        valid_raw["slip_link"]["activation_ramp_blocks"] = 0

    with pytest.raises(ConfigError, match="requires|incompatible"):
        config_from_dict(valid_raw)
