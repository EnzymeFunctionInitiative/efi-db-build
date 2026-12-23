"""Unit tests for single-pass InterPro match_complete.xml parsing."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from efi_db_build import io_utils
from efi_db_build.parse_match_complete import parse_match_complete

SAMPLE_MATCH_XML = """\
<?xml version="1.0" encoding="UTF-8"?>
<interpromatch>
  <protein id="A0A001" name="A0A001_TEST" length="300">
    <match id="PF00155" name="Aminotran_1_2" dbname="PFAM">
      <ipr id="IPR004839" name="Aminotransferase" type="Domain"/>
      <lcn start="10" end="100"/>
      <lcn start="150" end="250"/>
    </match>
    <match id="TIGR01821" name="tigr_test_name" dbname="NCBIFAM">
      <ipr id="IPR010961" name="ChildFam" type="Family"/>
      <lcn start="12" end="280"/>
    </match>
    <match id="PTHR10000" name="Panther_test" dbname="PANTHER">
      <ipr id="IPR004839" name="Aminotransferase" type="Domain"/>
      <lcn start="5" end="290"/>
    </match>
  </protein>
</interpromatch>
"""

ENTRY_LIST = """\
ENTRY_AC\tENTRY_TYPE\tENTRY_NAME
IPR004839\tDomain\tAminotransferase
IPR010961\tFamily\tChildFam
"""

TREE_TXT = """\
IPR004839::Aminotransferase::
--IPR010961::ChildFam::
"""


class TestParseMatchComplete(unittest.TestCase):
    """Tests for dual legacy/unified outputs and leaf/interval legacy fixes."""

    def test_single_pass_dual_output_and_fixes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            xml_p = td_p / "match.xml"
            xml_p.write_text(SAMPLE_MATCH_XML, encoding="utf-8")
            entry_p = td_p / "entry.list"
            entry_p.write_text(ENTRY_LIST, encoding="utf-8")
            tree_p = td_p / "tree.txt"
            tree_p.write_text(TREE_TXT, encoding="utf-8")

            out_dir = td_p / "out"
            fam_acc = out_dir / "family_accession.tab"
            ip_meta = out_dir / "interpro_meta.tab"
            mnames = out_dir / "match_names.tsv"

            n = parse_match_complete(
                xml_path=xml_p,
                entry_list_path=entry_p,
                tree_path=tree_p,
                output_dir=out_dir,
                family_accession_path=fam_acc,
                interpro_meta_path=ip_meta,
                match_names_path=mnames,
                lcn_mode="all",
            )
            self.assertEqual(n, 1)

            # PFAM gets both <lcn> intervals under default --lcn-mode=all
            pfam_lines = (out_dir / "PFAM.tab").read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                pfam_lines,
                ["PF00155\tA0A001\t10\t100", "PF00155\tA0A001\t150\t250"],
            )

            # NCBIFAM row emitted
            ncbi_lines = (out_dir / "NCBIFAM.tab").read_text(encoding="utf-8").splitlines()
            self.assertEqual(ncbi_lines, ["TIGR01821\tA0A001\t12\t280"])

            # INTERPRO preserves PANTHER <ipr> hit & parent/is_leaf metadata
            ip_lines = (out_dir / "INTERPRO.tab").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(ip_lines), 4)
            self.assertIn("IPR004839\tA0A001\t5\t290\tDomain\t\t0", ip_lines)
            self.assertIn("IPR010961\tA0A001\t12\t280\tFamily\tIPR004839\t1", ip_lines)

            # Unified 5-col family_accession.tab includes db_type
            fa_lines = fam_acc.read_text(encoding="utf-8").splitlines()
            self.assertIn("PF00155\tA0A001\t10\t100\tPFAM", fa_lines)
            self.assertIn("IPR004839\tA0A001\t10\t100\tINTERPRO", fa_lines)
            self.assertIn("TIGR01821\tA0A001\t12\t280\tNCBIFAM", fa_lines)

            # interpro_meta.tab marks root IPR004839 (which has child IPR010961) as is_leaf=0
            meta_lines = ip_meta.read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                meta_lines,
                ["IPR004839\tDomain\t\t0", "IPR010961\tFamily\tIPR004839\t1"],
            )

            # match_names.tsv captures NCBIFAM and PFAM names
            mn_lines = mnames.read_text(encoding="utf-8").splitlines()
            self.assertIn("NCBIFAM\tTIGR01821\ttigr_test_name", mn_lines)
            self.assertIn("PFAM\tPF00155\tAminotran_1_2", mn_lines)

    def test_stdlib_elementtree_fallback_matches_default(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            xml_p = td_p / "match.xml"
            xml_p.write_text(SAMPLE_MATCH_XML, encoding="utf-8")
            entry_p = td_p / "entry.list"
            entry_p.write_text(ENTRY_LIST, encoding="utf-8")
            tree_p = td_p / "tree.txt"
            tree_p.write_text(TREE_TXT, encoding="utf-8")

            def_dir = td_p / "def_out"
            std_dir = td_p / "std_out"

            n_def = parse_match_complete(
                xml_path=xml_p,
                entry_list_path=entry_p,
                tree_path=tree_p,
                output_dir=def_dir,
                family_accession_path=def_dir / "family_accession.tab",
                interpro_meta_path=def_dir / "interpro_meta.tab",
                match_names_path=def_dir / "match_names.tsv",
                lcn_mode="all",
            )
            with mock.patch.object(io_utils, "_lxml_etree", None):
                n_std = parse_match_complete(
                    xml_path=xml_p,
                    entry_list_path=entry_p,
                    tree_path=tree_p,
                    output_dir=std_dir,
                    family_accession_path=std_dir / "family_accession.tab",
                    interpro_meta_path=std_dir / "interpro_meta.tab",
                    match_names_path=std_dir / "match_names.tsv",
                    lcn_mode="all",
                )

            self.assertEqual(n_def, 1)
            self.assertEqual(n_std, 1)
            for fname in (
                "PFAM.tab",
                "NCBIFAM.tab",
                "INTERPRO.tab",
                "family_accession.tab",
                "interpro_meta.tab",
                "match_names.tsv",
            ):
                self.assertEqual(
                    (def_dir / fname).read_text(encoding="utf-8"),
                    (std_dir / fname).read_text(encoding="utf-8"),
                )


if __name__ == "__main__":
    unittest.main()
