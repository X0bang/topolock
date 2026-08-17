#!/usr/bin/env python
"""Run the shared step-04 compaction analysis on the explicit-particle line."""

from __future__ import annotations

import os
import runpy
from pathlib import Path

_LINE_ROOT = Path(__file__).resolve().parents[1]
if "TOPOLOCK_STAGE_OUT" not in os.environ:
    _external_out = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    _line_out = (Path(_external_out).expanduser() / "04-exp2-ctd" / _LINE_ROOT.name
                 if _external_out else _LINE_ROOT / "outfile")
    os.environ["TOPOLOCK_STAGE_OUT"] = str(_line_out.resolve())
runpy.run_path(str(_LINE_ROOT.parent / "analysis" / "compaction.py"), run_name="__main__")
