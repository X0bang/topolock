#!/usr/bin/env python3
"""Check local Markdown links under 05 without accessing the network."""

from __future__ import annotations

import re
from pathlib import Path
from urllib.parse import unquote


STAGE_DIR = Path(__file__).resolve().parents[1]
PATTERN = re.compile(r"(?<!!)\[[^\]]*\]\(([^)]+)\)")


def main() -> int:
    errors = []
    checked = 0
    for document in sorted(STAGE_DIR.rglob("*.md")):
        text = document.read_text(encoding="utf-8")
        for target in PATTERN.findall(text):
            target = target.strip().strip("<>")
            if not target or target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            local = unquote(target.split("#", 1)[0])
            if not local:
                continue
            checked += 1
            path = (document.parent / local).resolve()
            if not path.exists():
                errors.append(f"{document.relative_to(STAGE_DIR)} -> {target}")
    print(f"checked={checked} broken={len(errors)}")
    for error in errors:
        print(error)
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
