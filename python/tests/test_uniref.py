"""Unit tests for streaming UniRef XML parsing and external sort-merge join."""

from __future__ import annotations

import tempfile
import unittest
import xml.etree.ElementTree as et
from pathlib import Path
from unittest import mock

from efi_db_build import io_utils
from efi_db_build.merge_uniref import merge_uniref_tables
from efi_db_build.parse_uniref import parse_uniref_xml

UNIREF50_XML = """\
<?xml version="1.0" encoding="ISO-8859-1"?>
<UniRef50 xmlns="http://uniprot.org/uniref">
  <entry id="UniRef50_P11111">
    <representativeMember>
      <dbReference type="UniProtKB ID" id="P11111_TEST">
        <property type="UniProtKB accession" value="P11111-1"/>
      </dbReference>
      <sequence length="4">MKTL</sequence>
    </representativeMember>
    <member>
      <dbReference type="UniProtKB ID" id="A0A002_TEST">
        <property type="UniProtKB accession" value="A0A002"/>
      </dbReference>
    </member>
    <member>
      <dbReference type="UniParc ID" id="UPI00001"/>
    </member>
  </entry>
</UniRef50>
"""

UNIREF90_XML = """\
<?xml version="1.0" encoding="ISO-8859-1"?>
<UniRef90 xmlns="http://uniprot.org/uniref">
  <entry id="UniRef90_P11111">
    <representativeMember>
      <dbReference type="UniProtKB ID" id="P11111_TEST">
        <property type="UniProtKB accession" value="P11111"/>
      </dbReference>
      <sequence length="4">MKTL</sequence>
    </representativeMember>
  </entry>
  <entry id="UniRef90_Q99999">
    <representativeMember>
      <dbReference type="UniProtKB ID" id="Q99999_TEST">
        <property type="UniProtKB accession" value="Q99999"/>
      </dbReference>
      <sequence length="3">ACD</sequence>
    </representativeMember>
  </entry>
</UniRef90>
"""


class TestUniRef(unittest.TestCase):
    """Tests for UniRef50/90 XML extraction and outer merge-join."""

    def test_parse_and_merge(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            x50 = td_p / "ur50.xml"
            x90 = td_p / "ur90.xml"
            x50.write_text(UNIREF50_XML, encoding="utf-8")
            x90.write_text(UNIREF90_XML, encoding="utf-8")

            m50 = td_p / "ur50.tab"
            m90 = td_p / "ur90.tab"
            seq50 = td_p / "ur50.fasta"

            n50 = parse_uniref_xml(x50, td_p / "ur50.list", m50, seq50)
            n90 = parse_uniref_xml(x90, td_p / "ur90.list", m90)
            self.assertEqual(n50, 1)
            self.assertEqual(n90, 2)

            self.assertEqual(seq50.read_text(encoding="utf-8"), ">P11111\nMKTL\n")
            self.assertEqual(
                m50.read_text(encoding="utf-8").splitlines(),
                ["P11111\tA0A002", "P11111\tP11111"],
            )

            merged = td_p / "uniref.tab"
            total = merge_uniref_tables(m50, m90, merged)
            self.assertEqual(total, 3)
            self.assertEqual(
                merged.read_text(encoding="utf-8").splitlines(),
                [
                    "A0A002\tP11111\t",
                    "P11111\tP11111\tP11111",
                    "Q99999\t\tQ99999",
                ],
            )

    def test_merge_preserves_last_seen_rep_on_duplicate_member(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            m50 = td_p / "ur50.tab"
            m90 = td_p / "ur90.tab"
            merged = td_p / "uniref.tab"

            # Later representative accession is lexicographically smaller than earlier rep
            m50.write_text("Q9CS84\tA1XQY1\nA1XQY1\tA1XQY1\n", encoding="utf-8")
            m90.write_text("P30260\tA2A6Q5\nA2A6Q5\tA2A6Q5\n", encoding="utf-8")

            total = merge_uniref_tables(m50, m90, merged)
            self.assertEqual(total, 2)
            self.assertEqual(
                merged.read_text(encoding="utf-8").splitlines(),
                [
                    "A1XQY1\tA1XQY1\t",
                    "A2A6Q5\t\tA2A6Q5",
                ],
            )

    def test_clear_xml_element_stdlib_clears_root(self) -> None:
        root = et.Element("UniRef50")
        for idx in range(5):
            child = et.SubElement(root, "entry", id=f"UniRef50_P{idx:05d}")
            et.SubElement(child, "sequence").text = "MKTL"
            io_utils.clear_xml_element(child, root=root)

        with mock.patch.object(io_utils, "_lxml_etree", None):
            extra = et.SubElement(root, "entry", id="UniRef50_P99999")
            et.SubElement(extra, "sequence").text = "AAAA"
            io_utils.clear_xml_element(extra, root=root)
            self.assertEqual(len(root), 0)

    def test_parse_uniref_multichunk_both_backends(self) -> None:
        # Generate >64 KB XML so iterparse crosses multiple 16 KB read buffers
        entries = []
        for idx in range(300):
            acc = f"P{idx:05d}"
            mem = f"M{idx:05d}"
            entries.append(
                f'  <entry id="UniRef50_{acc}">\n'
                f"    <representativeMember>\n"
                f'      <dbReference type="UniProtKB ID" id="{acc}_TEST">\n'
                f'        <property type="UniProtKB accession" value="{acc}"/>\n'
                f"      </dbReference>\n"
                f'      <sequence length="40">{"MKTL" * 10}</sequence>\n'
                f"    </representativeMember>\n"
                f"    <member>\n"
                f'      <dbReference type="UniProtKB ID" id="{mem}_TEST">\n'
                f'        <property type="UniProtKB accession" value="{mem}"/>\n'
                f"      </dbReference>\n"
                f"    </member>\n"
                f"  </entry>\n"
            )
        xml_text = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<UniRef50 xmlns="http://uniprot.org/uniref">\n'
            + "".join(entries)
            + "</UniRef50>\n"
        )
        self.assertGreater(len(xml_text.encode("utf-8")), 65536)

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            xml_p = td_p / "large_ur50.xml"
            xml_p.write_text(xml_text, encoding="utf-8")

            n_default = parse_uniref_xml(
                xml_p,
                td_p / "def.list",
                td_p / "def.tab",
                td_p / "def.fasta",
            )
            with mock.patch.object(io_utils, "_lxml_etree", None):
                n_stdlib = parse_uniref_xml(
                    xml_p,
                    td_p / "std.list",
                    td_p / "std.tab",
                    td_p / "std.fasta",
                )

            self.assertEqual(n_default, 300)
            self.assertEqual(n_stdlib, 300)
            self.assertEqual(
                (td_p / "def.list").read_text(encoding="utf-8"),
                (td_p / "std.list").read_text(encoding="utf-8"),
            )
            self.assertEqual(
                (td_p / "def.tab").read_text(encoding="utf-8"),
                (td_p / "std.tab").read_text(encoding="utf-8"),
            )
            self.assertEqual(
                (td_p / "def.fasta").read_text(encoding="utf-8"),
                (td_p / "std.fasta").read_text(encoding="utf-8"),
            )


if __name__ == "__main__":
    unittest.main()
