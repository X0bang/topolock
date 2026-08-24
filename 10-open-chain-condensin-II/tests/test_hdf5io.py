from __future__ import annotations

import h5py
import numpy as np
import pytest

from condensin_ii.hdf5io import (
    ANCHORS_DTYPE,
    ANCHOR_UNIT,
    BOUND_DTYPE,
    BOUND_UNIT,
    HDF5SchemaError,
    LEF_FORMAT,
    LEFTrajectory,
    MD_BLOCK_DTYPE,
    MD_BLOCK_UNIT,
    POLYMER_FORMAT,
    POSITION_UNIT,
    POSITIONS_DTYPE,
    PolymerTrajectory,
    SCHEMA_VERSION,
    UPDATE_ID_DTYPE,
    UPDATE_ID_UNIT,
    read_lef_trajectory,
    read_polymer_trajectory,
    write_lef_trajectory,
    write_polymer_trajectory,
)


CONFIG_SHA = "4" * 64
OTHER_SHA = "a" * 64


def polymer_trajectory() -> PolymerTrajectory:
    positions = np.arange(4 * 5 * 3, dtype=np.float64).reshape(4, 5, 3) / 10
    return PolymerTrajectory(
        positions_nm=positions,
        md_block=np.array([0, 10, 20, 30], dtype=np.int32),
        config_sha256=CONFIG_SHA,
    )


def lef_trajectory() -> LEFTrajectory:
    return LEFTrajectory(
        anchors_bead=np.array([[4, 6], [3, 7], [2, 8], [2, 8]], dtype=np.int64),
        bound=np.array([True, True, True, False], dtype=bool),
        update_id=np.array([0, 1, 2, 3], dtype=np.int32),
        md_block=np.array([0, 10, 20, 30], dtype=np.int64),
        config_sha256=CONFIG_SHA,
    )


def test_polymer_hdf5_round_trip(tmp_path):
    source = polymer_trajectory()
    path = write_polymer_trajectory(tmp_path / "polymer_trajectory.h5", source)

    restored = read_polymer_trajectory(path, expected_config_sha256=CONFIG_SHA)

    np.testing.assert_allclose(restored.positions_nm, source.positions_nm, rtol=1e-6)
    np.testing.assert_array_equal(restored.md_block, source.md_block)
    assert restored.config_sha256 == CONFIG_SHA
    assert np.asarray(restored.positions_nm).dtype == POSITIONS_DTYPE
    assert np.asarray(restored.md_block).dtype == MD_BLOCK_DTYPE


def test_lef_hdf5_round_trip(tmp_path):
    source = lef_trajectory()
    path = write_lef_trajectory(tmp_path / "lef_trajectory.h5", source)

    restored = read_lef_trajectory(path, expected_config_sha256=CONFIG_SHA)

    np.testing.assert_array_equal(restored.anchors_bead, source.anchors_bead)
    np.testing.assert_array_equal(restored.bound, source.bound)
    np.testing.assert_array_equal(restored.update_id, source.update_id)
    np.testing.assert_array_equal(restored.md_block, source.md_block)
    assert np.asarray(restored.anchors_bead).dtype == ANCHORS_DTYPE
    assert np.asarray(restored.bound).dtype == BOUND_DTYPE
    assert np.asarray(restored.update_id).dtype == UPDATE_ID_DTYPE


@pytest.mark.parametrize(
    ("writer", "trajectory", "format_name", "datasets"),
    [
        (
            write_polymer_trajectory,
            polymer_trajectory,
            POLYMER_FORMAT,
            {
                "positions_nm": (POSITIONS_DTYPE, POSITION_UNIT),
                "md_block": (MD_BLOCK_DTYPE, MD_BLOCK_UNIT),
            },
        ),
        (
            write_lef_trajectory,
            lef_trajectory,
            LEF_FORMAT,
            {
                "anchors_bead": (ANCHORS_DTYPE, ANCHOR_UNIT),
                "bound": (BOUND_DTYPE, BOUND_UNIT),
                "update_id": (UPDATE_ID_DTYPE, UPDATE_ID_UNIT),
                "md_block": (MD_BLOCK_DTYPE, MD_BLOCK_UNIT),
            },
        ),
    ],
)
def test_raw_contract_has_version_config_sha_units_and_fixed_dtypes(
    tmp_path, writer, trajectory, format_name, datasets
):
    path = writer(tmp_path / "trajectory.h5", trajectory())

    with h5py.File(path, "r") as handle:
        assert handle.attrs["format"] == format_name
        assert int(handle.attrs["schema_version"]) == SCHEMA_VERSION
        assert handle.attrs["config_sha256"] == CONFIG_SHA
        assert "md_block" in handle
        for name, (dtype, unit) in datasets.items():
            assert handle[name].dtype == dtype
            assert handle[name].attrs["unit"] == unit


@pytest.mark.parametrize(
    ("writer", "reader", "trajectory"),
    [
        (write_polymer_trajectory, read_polymer_trajectory, polymer_trajectory),
        (write_lef_trajectory, read_lef_trajectory, lef_trajectory),
    ],
)
def test_reader_rejects_wrong_expected_config_sha(tmp_path, writer, reader, trajectory):
    path = writer(tmp_path / "trajectory.h5", trajectory())
    with pytest.raises(HDF5SchemaError, match="does not match expected"):
        reader(path, expected_config_sha256=OTHER_SHA)


@pytest.mark.parametrize("bad_sha", ["short", "A" * 64, "g" * 64, 4])
def test_writer_rejects_invalid_config_sha(tmp_path, bad_sha):
    source = polymer_trajectory()
    invalid = PolymerTrajectory(source.positions_nm, source.md_block, bad_sha)
    with pytest.raises(HDF5SchemaError, match="lowercase SHA-256"):
        write_polymer_trajectory(tmp_path / "polymer.h5", invalid)


@pytest.mark.parametrize(
    ("positions", "message"),
    [
        (np.zeros((3, 4)), "shape"),
        (np.zeros((0, 4, 3)), "at least one frame"),
        (np.full((2, 4, 3), np.nan), "finite"),
        (np.full((2, 4, 3), np.finfo(np.float64).max), "fit finite float32"),
    ],
)
def test_polymer_validation_rejects_invalid_frames(tmp_path, positions, message):
    source = PolymerTrajectory(positions, np.arange(len(positions)), CONFIG_SHA)
    with pytest.raises(HDF5SchemaError, match=message):
        write_polymer_trajectory(tmp_path / "polymer.h5", source)


@pytest.mark.parametrize(
    ("md_block", "message"),
    [
        ([0, 10, 10, 30], "strictly increasing"),
        ([0, -1, 20, 30], "non-negative"),
        ([0.0, 10.0, 20.0, 30.0], "integer array"),
    ],
)
def test_md_block_contract_is_strict(tmp_path, md_block, message):
    source = polymer_trajectory()
    invalid = PolymerTrajectory(source.positions_nm, md_block, CONFIG_SHA)
    with pytest.raises(HDF5SchemaError, match=message):
        write_polymer_trajectory(tmp_path / "polymer.h5", invalid)


def test_lef_validation_rejects_reversed_anchors(tmp_path):
    source = lef_trajectory()
    anchors = np.asarray(source.anchors_bead).copy()
    anchors[1] = [8, 2]
    invalid = LEFTrajectory(
        anchors, source.bound, source.update_id, source.md_block, CONFIG_SHA
    )
    with pytest.raises(HDF5SchemaError, match="left < right"):
        write_lef_trajectory(tmp_path / "lef.h5", invalid)


def test_lef_validation_requires_boolean_bound(tmp_path):
    source = lef_trajectory()
    invalid = LEFTrajectory(
        source.anchors_bead,
        np.array([1, 1, 1, 0], dtype=np.int8),
        source.update_id,
        source.md_block,
        CONFIG_SHA,
    )
    with pytest.raises(HDF5SchemaError, match="boolean array"):
        write_lef_trajectory(tmp_path / "lef.h5", invalid)


def test_writer_refuses_to_overwrite_by_default(tmp_path):
    path = write_polymer_trajectory(tmp_path / "polymer.h5", polymer_trajectory())
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        write_polymer_trajectory(path, polymer_trajectory())


def test_reader_rejects_future_schema_version(tmp_path):
    path = write_polymer_trajectory(tmp_path / "polymer.h5", polymer_trajectory())
    with h5py.File(path, "r+") as handle:
        handle.attrs["schema_version"] = np.uint16(SCHEMA_VERSION + 1)
    with pytest.raises(HDF5SchemaError, match="unsupported HDF5 schema_version"):
        read_polymer_trajectory(path)


def test_reader_rejects_changed_units(tmp_path):
    path = write_polymer_trajectory(tmp_path / "polymer.h5", polymer_trajectory())
    with h5py.File(path, "r+") as handle:
        handle["positions_nm"].attrs["unit"] = "angstrom"
    with pytest.raises(HDF5SchemaError, match="expected 'nanometer'"):
        read_polymer_trajectory(path)
