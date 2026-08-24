#!/usr/bin/env python3
"""Reject broken repository-relative links in stage-06 Markdown."""

from __future__ import annotations

import re
from urllib.parse import unquote
import unittest

from _support import STAGE_ROOT


LINK_PATTERN = re.compile(r"(?<!!)\[[^\]]*\]\(([^)]+)\)")


class MarkdownLinkTests(unittest.TestCase):
    def test_all_local_markdown_links_resolve(self) -> None:
        broken = []
        for document in sorted(STAGE_ROOT.rglob("*.md")):
            text = document.read_text(encoding="utf-8")
            for raw_target in LINK_PATTERN.findall(text):
                target = raw_target.strip().strip("<>").split("#", 1)[0]
                if not target or target.startswith(("http://", "https://", "mailto:")):
                    continue
                path = (document.parent / unquote(target)).resolve()
                if not path.exists():
                    broken.append(f"{document.relative_to(STAGE_ROOT)} -> {raw_target}")
        self.assertEqual(broken, [], "broken Markdown links:\n" + "\n".join(broken))


if __name__ == "__main__":
    unittest.main()
