"""Unit tests for family_info.tab and PFAM_clans.tab generation."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from efi_db_build.build_family_info import build_family_info


class TestFamilyInfo(unittest.TestCase):
    """Tests for 6-column family_info emission and match_names fallback."""

    def test_six_columns_fallback_and_no_backslash_quote(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            pfam_clans = td_p / "Pfam-A.clans.tsv"
            pfam_clans.write_text(
                "PF00001\tCL0001\tGPCR\t7tm_1\t7tm receptor\n",
                encoding="utf-8",
            )

            ip_s = td_p / "short.dat"
            ip_s.write_text("IPR000001\tKringle's\n", encoding="utf-8")
            ip_l = td_p / "long.dat"
            ip_l.write_text("IPR000001\tKringle's domain\n", encoding="utf-8")

            mnames = td_p / "match_names.tsv"
            mnames.write_text(
                "NCBIFAM\tTIGR01821\tTIGR fallback desc\n"
                "SSF\tSSF53383\tPLP-dependent transferases\n",
                encoding="utf-8",
            )

            c_pfam = td_p / "fc_pfam.tab"
            c_pfam.write_text(
                "PFAM\tPF00001\t10\t2\t5\nCLAN\tCL0001\t10\t2\t5\n",
                encoding="utf-8",
            )
            c_ip = td_p / "fc_ip.tab"
            c_ip.write_text("INTERPRO\tIPR000001\t20\t3\t8\n", encoding="utf-8")
            c_ncbi = td_p / "fc_ncbi.tab"
            c_ncbi.write_text("TIGRFAM\tTIGR01821\t4\t1\t2\n", encoding="utf-8")
            c_ssf = td_p / "fc_ssf.tab"
            c_ssf.write_text("SSF\tSSF53383\t12\t2\t6\n", encoding="utf-8")

            out_fi = td_p / "family_info.tab"
            out_pc = td_p / "PFAM_clans.tab"

            build_family_info(
                family_info_dbs=["PFAM", "INTERPRO", "NCBIFAM", "SSF"],
                counts_by_db={
                    "PFAM": c_pfam,
                    "INTERPRO": c_ip,
                    "NCBIFAM": c_ncbi,
                    "SSF": c_ssf,
                },
                output_family_info=out_fi,
                pfam_clans_tsv=pfam_clans,
                output_pfam_clans=out_pc,
                interpro_short=ip_s,
                interpro_long=ip_l,
                match_names_tsv=mnames,
            )

            lines = out_fi.read_text(encoding="utf-8").splitlines()
            for line in lines:
                self.assertEqual(len(line.split("\t")), 6)

            self.assertIn("IPR000001\tKringle's\tKringle's domain\t20\t3\t8", lines)
            self.assertIn("TIGR01821\tTIGR fallback desc\tTIGR fallback desc\t4\t1\t2", lines)
            self.assertIn(
                "SSF53383\tPLP-dependent transferases\tPLP-dependent transferases\t12\t2\t6",
                lines,
            )
            self.assertEqual(
                out_pc.read_text(encoding="utf-8").splitlines(),
                ["PF00001\tCL0001"],
            )


if __name__ == "__main__":
    unittest.main()
