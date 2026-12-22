"""Unit tests for streaming UniRef XML parsing and external sort-merge join."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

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


if __name__ == "__main__":
    unittest.main()
