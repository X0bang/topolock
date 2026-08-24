"""Strict, schema-versioned HDF5 contracts for polymer and LEF trajectories.

The project writes polymer coordinates and one-dimensional loop-extrusion
states to separate files.  Both formats carry the full-configuration SHA-256,
the completed MD block for every frame, explicit dataset units, and fixed-width
dtypes.  Readers validate that contract instead of accepting a plausible but
semantically incompatible HDF5 file.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Final

import h5py
import numpy as np
from numpy.typing import ArrayLike, NDArray


SCHEMA_VERSION: Final = 1
POLYMER_FORMAT: Final = "condensin_ii.polymer_trajectory"
LEF_FORMAT: Final = "condensin_ii.lef_trajectory"

POSITIONS_DTYPE: Final = np.dtype("<f4")
MD_BLOCK_DTYPE: Final = np.dtype("<i8")
ANCHORS_DTYPE: Final = np.dtype("<i4")
UPDATE_ID_DTYPE: Final = np.dtype("<i8")
BOUND_DTYPE: Final = np.dtype("bool")

POSITION_UNIT: Final = "nanometer"
MD_BLOCK_UNIT: Final = "simulation_block"
ANCHOR_UNIT: Final = "zero_based_bead_index"
UPDATE_ID_UNIT: Final = "motor_update"
BOUND_UNIT: Final = "boolean"

_REQUIRED_HEADER = {"format", "schema_version", "config_sha256"}
_HEX_DIGITS = frozenset("0123456789abcdef")


class HDF5SchemaError(ValueError):
    """Raised for invalid input data or an incompatible trajectory file."""


@dataclass(frozen=True)
class PolymerTrajectory:
    """Polymer frames in nanometers and their completed MD block indices."""

    positions_nm: ArrayLike
    md_block: ArrayLike
    config_sha256: str


@dataclass(frozen=True)
class LEFTrajectory:
    """One-dimensional LEF state sampled at specified MD blocks."""

    anchors_bead: ArrayLike
    bound: ArrayLike
    update_id: ArrayLike
    md_block: ArrayLike
    config_sha256: str


def _validate_sha256(value: object, name: str = "config_sha256") -> str:
    if not isinstance(value, str):
        raise HDF5SchemaError(f"{name} must be a lowercase SHA-256 hex string")
    if len(value) != 64 or any(char not in _HEX_DIGITS for char in value):
        raise HDF5SchemaError(f"{name} must be a lowercase SHA-256 hex string")
    return value


def _numeric_array(value: ArrayLike, name: str) -> NDArray[np.generic]:
    array = np.asarray(value)
    if array.dtype.kind not in "iuf":
        raise HDF5SchemaError(f"{name} must be a numeric array")
    return array


def _integer_array(
    value: ArrayLike,
    name: str,
    dtype: np.dtype,
) -> NDArray[np.signedinteger]:
    array = np.asarray(value)
    if array.dtype.kind not in "iu" or array.dtype.kind == "b":
        raise HDF5SchemaError(f"{name} must be an integer array")
    if array.size:
        limits = np.iinfo(dtype)
        minimum = int(array.min())
        maximum = int(array.max())
        if minimum < limits.min or maximum > limits.max:
            raise HDF5SchemaError(f"{name} values do not fit {dtype.name}")
    return np.asarray(array, dtype=dtype)


def _validate_md_block(value: ArrayLike, n_frames: int) -> NDArray[np.signedinteger]:
    md_block = _integer_array(value, "md_block", MD_BLOCK_DTYPE)
    if md_block.ndim != 1 or len(md_block) != n_frames:
        raise HDF5SchemaError("md_block must have shape (n_frames,)")
    if np.any(md_block < 0):
        raise HDF5SchemaError("md_block values must be non-negative")
    if len(md_block) > 1 and np.any(np.diff(md_block) <= 0):
        raise HDF5SchemaError("md_block values must be strictly increasing")
    return md_block


def _normalize_polymer(
    trajectory: PolymerTrajectory,
) -> tuple[NDArray[np.floating], NDArray[np.signedinteger], str]:
    positions = _numeric_array(trajectory.positions_nm, "positions_nm")
    if positions.ndim != 3 or positions.shape[2] != 3:
        raise HDF5SchemaError("positions_nm must have shape (n_frames, n_beads, 3)")
    if positions.shape[0] < 1 or positions.shape[1] < 2:
        raise HDF5SchemaError("positions_nm requires at least one frame and two beads")
    if not np.all(np.isfinite(positions)):
        raise HDF5SchemaError("positions_nm must contain only finite values")
    with np.errstate(over="ignore", invalid="ignore"):
        positions = np.asarray(positions, dtype=POSITIONS_DTYPE)
    if not np.all(np.isfinite(positions)):
        raise HDF5SchemaError("positions_nm values must fit finite float32 storage")
    md_block = _validate_md_block(trajectory.md_block, len(positions))
    config_sha256 = _validate_sha256(trajectory.config_sha256)
    return positions, md_block, config_sha256


def _normalize_lef(
    trajectory: LEFTrajectory,
) -> tuple[
    NDArray[np.signedinteger],
    NDArray[np.bool_],
    NDArray[np.signedinteger],
    NDArray[np.signedinteger],
    str,
]:
    anchors = _integer_array(trajectory.anchors_bead, "anchors_bead", ANCHORS_DTYPE)
    if anchors.ndim != 2 or anchors.shape[1] != 2 or anchors.shape[0] < 1:
        raise HDF5SchemaError("anchors_bead must have shape (n_frames, 2)")
    if np.any(anchors < 0):
        raise HDF5SchemaError("anchors_bead values must be non-negative")
    if np.any(anchors[:, 0] >= anchors[:, 1]):
        raise HDF5SchemaError("each LEF anchor pair must satisfy left < right")

    bound_raw = np.asarray(trajectory.bound)
    if bound_raw.dtype.kind != "b" or bound_raw.ndim != 1 or len(bound_raw) != len(anchors):
        raise HDF5SchemaError("bound must be a boolean array with shape (n_frames,)")
    bound = np.asarray(bound_raw, dtype=BOUND_DTYPE)

    update_id = _integer_array(trajectory.update_id, "update_id", UPDATE_ID_DTYPE)
    if update_id.ndim != 1 or len(update_id) != len(anchors):
        raise HDF5SchemaError("update_id must have shape (n_frames,)")
    if np.any(update_id < 0):
        raise HDF5SchemaError("update_id values must be non-negative")
    if len(update_id) > 1 and np.any(np.diff(update_id) < 0):
        raise HDF5SchemaError("update_id values must be non-decreasing")

    md_block = _validate_md_block(trajectory.md_block, len(anchors))
    config_sha256 = _validate_sha256(trajectory.config_sha256)
    return anchors, bound, update_id, md_block, config_sha256


def _open_for_write(path: str | Path, overwrite: bool) -> tuple[Path, h5py.File]:
    destination = Path(path)
    if destination.exists() and not overwrite:
        raise FileExistsError(f"refusing to overwrite existing trajectory: {destination}")
    try:
        handle = h5py.File(destination, "w" if overwrite else "x")
    except OSError as exc:
        raise HDF5SchemaError(f"cannot create trajectory {destination}: {exc}") from exc
    return destination, handle


def _write_header(handle: h5py.File, format_name: str, config_sha256: str) -> None:
    handle.attrs["format"] = format_name
    handle.attrs["schema_version"] = np.uint16(SCHEMA_VERSION)
    handle.attrs["config_sha256"] = config_sha256


def _create_dataset(
    handle: h5py.File,
    name: str,
    data: NDArray[np.generic],
    unit: str,
) -> h5py.Dataset:
    dataset = handle.create_dataset(
        name,
        data=data,
        dtype=data.dtype,
        compression="gzip",
        shuffle=True,
    )
    dataset.attrs["unit"] = unit
    return dataset


def write_polymer_trajectory(
    path: str | Path,
    trajectory: PolymerTrajectory,
    *,
    overwrite: bool = False,
) -> Path:
    """Validate and write a polymer trajectory using schema version 1."""

    positions, md_block, config_sha256 = _normalize_polymer(trajectory)
    destination, handle = _open_for_write(path, overwrite)
    with handle:
        _write_header(handle, POLYMER_FORMAT, config_sha256)
        _create_dataset(handle, "positions_nm", positions, POSITION_UNIT)
        _create_dataset(handle, "md_block", md_block, MD_BLOCK_UNIT)
    return destination


def write_lef_trajectory(
    path: str | Path,
    trajectory: LEFTrajectory,
    *,
    overwrite: bool = False,
) -> Path:
    """Validate and write a LEF trajectory using schema version 1."""

    anchors, bound, update_id, md_block, config_sha256 = _normalize_lef(trajectory)
    destination, handle = _open_for_write(path, overwrite)
    with handle:
        _write_header(handle, LEF_FORMAT, config_sha256)
        _create_dataset(handle, "anchors_bead", anchors, ANCHOR_UNIT)
        _create_dataset(handle, "bound", bound, BOUND_UNIT)
        _create_dataset(handle, "update_id", update_id, UPDATE_ID_UNIT)
        _create_dataset(handle, "md_block", md_block, MD_BLOCK_UNIT)
    return destination


def _text_attribute(value: object, name: str) -> str:
    if isinstance(value, bytes):
        value = value.decode("utf-8")
    if not isinstance(value, str):
        raise HDF5SchemaError(f"HDF5 attribute {name!r} must be text")
    return value


def _read_header(
    handle: h5py.File,
    expected_format: str,
    expected_config_sha256: str | None,
) -> str:
    missing = _REQUIRED_HEADER - set(handle.attrs)
    if missing:
        raise HDF5SchemaError(f"missing HDF5 header attributes: {', '.join(sorted(missing))}")
    format_name = _text_attribute(handle.attrs["format"], "format")
    if format_name != expected_format:
        raise HDF5SchemaError(
            f"wrong HDF5 format {format_name!r}; expected {expected_format!r}"
        )
    version = handle.attrs["schema_version"]
    if not isinstance(version, np.integer) or int(version) != SCHEMA_VERSION:
        raise HDF5SchemaError(
            f"unsupported HDF5 schema_version {version!r}; expected {SCHEMA_VERSION}"
        )
    config_sha256 = _validate_sha256(
        _text_attribute(handle.attrs["config_sha256"], "config_sha256")
    )
    if expected_config_sha256 is not None:
        expected = _validate_sha256(expected_config_sha256, "expected_config_sha256")
        if config_sha256 != expected:
            raise HDF5SchemaError("trajectory config_sha256 does not match expected config")
    return config_sha256


def _read_dataset(
    handle: h5py.File,
    name: str,
    dtype: np.dtype,
    unit: str,
) -> NDArray[np.generic]:
    if name not in handle or not isinstance(handle[name], h5py.Dataset):
        raise HDF5SchemaError(f"missing HDF5 dataset {name!r}")
    dataset = handle[name]
    if dataset.dtype != dtype:
        raise HDF5SchemaError(
            f"dataset {name!r} has dtype {dataset.dtype}; expected {dtype}"
        )
    if "unit" not in dataset.attrs:
        raise HDF5SchemaError(f"dataset {name!r} is missing its unit")
    actual_unit = _text_attribute(dataset.attrs["unit"], f"{name}.unit")
    if actual_unit != unit:
        raise HDF5SchemaError(
            f"dataset {name!r} has unit {actual_unit!r}; expected {unit!r}"
        )
    return np.asarray(dataset[...])


def read_polymer_trajectory(
    path: str | Path,
    *,
    expected_config_sha256: str | None = None,
) -> PolymerTrajectory:
    """Read and fully validate a schema-version-1 polymer trajectory."""

    try:
        with h5py.File(path, "r") as handle:
            config_sha256 = _read_header(
                handle, POLYMER_FORMAT, expected_config_sha256
            )
            positions = _read_dataset(
                handle, "positions_nm", POSITIONS_DTYPE, POSITION_UNIT
            )
            md_block = _read_dataset(handle, "md_block", MD_BLOCK_DTYPE, MD_BLOCK_UNIT)
    except OSError as exc:
        raise HDF5SchemaError(f"cannot read polymer trajectory {path}: {exc}") from exc

    trajectory = PolymerTrajectory(positions, md_block, config_sha256)
    positions, md_block, config_sha256 = _normalize_polymer(trajectory)
    return PolymerTrajectory(positions, md_block, config_sha256)


def read_lef_trajectory(
    path: str | Path,
    *,
    expected_config_sha256: str | None = None,
) -> LEFTrajectory:
    """Read and fully validate a schema-version-1 LEF trajectory."""

    try:
        with h5py.File(path, "r") as handle:
            config_sha256 = _read_header(handle, LEF_FORMAT, expected_config_sha256)
            anchors = _read_dataset(handle, "anchors_bead", ANCHORS_DTYPE, ANCHOR_UNIT)
            bound = _read_dataset(handle, "bound", BOUND_DTYPE, BOUND_UNIT)
            update_id = _read_dataset(
                handle, "update_id", UPDATE_ID_DTYPE, UPDATE_ID_UNIT
            )
            md_block = _read_dataset(handle, "md_block", MD_BLOCK_DTYPE, MD_BLOCK_UNIT)
    except OSError as exc:
        raise HDF5SchemaError(f"cannot read LEF trajectory {path}: {exc}") from exc

    trajectory = LEFTrajectory(anchors, bound, update_id, md_block, config_sha256)
    anchors, bound, update_id, md_block, config_sha256 = _normalize_lef(trajectory)
    return LEFTrajectory(anchors, bound, update_id, md_block, config_sha256)
