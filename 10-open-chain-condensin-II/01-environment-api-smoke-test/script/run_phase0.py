"""Thin Phase-0 CLI wrapper; shared implementation lives in condensin_ii."""

from __future__ import annotations

import sys

from condensin_ii.cli import main


raise SystemExit(main(["phase0-smoke", *sys.argv[1:]]))
