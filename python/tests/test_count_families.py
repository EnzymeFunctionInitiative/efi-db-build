"""Unit tests for bounded-memory family & clan membership counting."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from efi_db_build.count_families import count_families


class TestCountFamilies(unittest.TestCase):
    """Tests for ``count_families`` deduplication and legacy off-by-one fixes."""

    def test_fixes_off_by_one_and_empty_seed_inflation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            pfam = td_p / "PFAM.tab"
            pfam.write_text(
                "PF00001\tA1\t1\t10\n"
                "PF00001\tA1\t20\t30\n"  # repeated domain on A1
                "PF00001\tA2\t1\t10\n"
                "PF00002\tA3\t5\t15\n",  # singleton family (legacy reported 0)
                encoding="utf-8",
            )
            uniref = td_p / "uniref.tab"
            # Note: A1 has ur50 only (ur90 empty), A2 has ur90 only (ur50 empty), A3 has neither
            uniref.write_text(
                "A1\tU50_1\t\n"
                "A2\t\tU90_2\n",
                encoding="utf-8",
            )
            clans = td_p / "clans.tsv"
            clans.write_text(
                "PF00001\tCL0001\tClan1\tF1\tFam 1\n"
                "PF00002\tCL0001\tClan1\tF2\tFam 2\n",
                encoding="utf-8",
            )

            out = td_p / "counts.tab"
            count_families(pfam, out, "PFAM", uniref_path=uniref, clan_path=clans)

            lines = out.read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                lines,
                [
                    "PFAM\tPF00001\t2\t1\t1",
                    "PFAM\tPF00002\t1\t0\t0",
                    "CLAN\tCL0001\t3\t1\t1",
                ],
            )


if __name__ == "__main__":
    unittest.main()
