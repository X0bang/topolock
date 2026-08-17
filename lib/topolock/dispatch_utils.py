"""Small helpers shared by step dispatchers.

These functions deliberately contain no model physics.  Keeping them here lets
parallel model lines share identical config flattening, CLI-list validation,
progress detection, and wall-time formatting without importing one line's
entry point from another.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Callable, TypeVar

from . import datafile, driver

T = TypeVar("T")


def leaf_paths(node, prefix: tuple[str, ...] = ()) -> list[tuple[tuple[str, ...], object]]:
    """Flatten nested dictionaries; lists and scalars remain leaf values."""
    out: list[tuple[tuple[str, ...], object]] = []
    if isinstance(node, dict):
        for key, value in node.items():
            out.extend(leaf_paths(value, prefix + (str(key),)))
    else:
        out.append((prefix, node))
    return out


def fmt_wall(seconds: float) -> str:
    """Format a duration compactly for dispatcher dry-run tables."""
    if seconds < 90:
        return f"{seconds:.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.1f} min"
    return f"{seconds / 3600:.1f} h"


def progress(out_dir: Path) -> int | None:
    """Return the latest restart/dump step, or ``None`` for a fresh run."""
    checkpoint = out_dir / driver.CHECKPOINT_FILE
    if checkpoint.exists():
        try:
            return int(json.loads(checkpoint.read_text(encoding="utf-8"))["step"])
        except (ValueError, KeyError):
            pass
    parts = datafile.run_parts(out_dir, datafile.TRAJ_FILE)
    if not parts:
        return None
    last = None
    with open(parts[-1], encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("ITEM: TIMESTEP"):
                last = int(next(handle))
    return last


def parse_list(text: str, cast: Callable[[str], T], what: str, allowed: list[T]) -> list[T]:
    """Parse a comma-separated CLI subset and validate it against the YAML axis."""
    try:
        values = [cast(token.strip()) for token in text.split(",") if token.strip()]
    except ValueError as exc:
        raise ValueError(f"--{what}: cannot parse {text!r} ({exc})") from exc
    if not values:
        raise ValueError(f"--{what}: empty list")
    unknown = [value for value in values if value not in allowed]
    if unknown:
        raise ValueError(
            f"--{what} contains values not in the YAML list: {unknown} "
            f"(available: {allowed})"
        )
    return values
