"""Thin Phase-2 CLI wrapper; shared implementation lives in condensin_ii."""

from __future__ import annotations

import sys

from condensin_ii.cli import main


raise SystemExit(main(["motor-generate", *sys.argv[1:]]))
