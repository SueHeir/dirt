#!/usr/bin/env python3
"""No example or crate may put the machine's own name in a record.

    python3 examples/test_machine_name.py
"""

import re
import unittest
from pathlib import Path


class TestNoMachineName(unittest.TestCase):
    """A record says the platform, `<os>-<arch>`, or a label the caller gave."""

    READS = re.compile(r"hostname|nodename|getfqdn|platform\.(node|uname)\b|uname\(\)\[1\]"
                       r"|\buname +(-[a-z]*[an]|--(all|nodename))", re.I)
    ALLOWED = {"test_machine_name.py"}  # tests that fake or search for a machine name

    def test_no_script_or_program_reads_the_machine_name(self):
        root = Path(__file__).resolve().parents[1]
        found, seen = [], 0
        for path in (p for d in ("examples", "crates") for p in (root / d).rglob("*")):
            if path.suffix not in (".py", ".rs", ".sh", ".c") or path.name in self.ALLOWED:
                continue
            seen += 1
            for n, line in enumerate(path.read_text(errors="replace").splitlines(), 1):
                if self.READS.search(line):
                    found.append(f"{path.relative_to(root)}:{n}: {line.strip()}")
        self.assertGreater(seen, 0)
        self.assertEqual(found, [], "record the platform instead")


if __name__ == "__main__":
    unittest.main()
