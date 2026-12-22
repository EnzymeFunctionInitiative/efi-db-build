"""Unit tests for streaming taxonomy.xml parsing."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from efi_db_build.parse_taxonomy import parse_taxonomy_xml

TAX_XML = """\
<?xml version="1.0" encoding="UTF-8"?>
<taxonSet>
  <taxon scientificName="root" taxId="1" hidden="true" taxonomicDivision="UNC" geneticCode="1">
    <children>
      <taxon scientificName="Bacteria" taxId="2" rank="domain"/>
    </children>
  </taxon>
  <taxon scientificName="Escherichia coli" taxId="562" rank="species" taxonomicDivision="PRO" geneticCode="11">
    <lineage>
      <taxon scientificName="Bacteria" taxId="2" rank="domain"/>
      <taxon scientificName="Pseudomonadota" taxId="1224" rank="phylum"/>
      <taxon scientificName="Escherichia" taxId="561" rank="genus"/>
    </lineage>
  </taxon>
</taxonSet>
"""


class TestTaxonomy(unittest.TestCase):
    """Tests for 9-column taxonomy formatting and explicit --include-root handling."""

    def test_parse_taxonomy_and_root_toggle(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            x = td_p / "tax.xml"
            x.write_text(TAX_XML, encoding="utf-8")

            out_no_root = td_p / "tax.tab"
            parse_taxonomy_xml(x, out_no_root, include_root=False)
            lines = out_no_root.read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                lines,
                [
                    "2\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tBacteria",
                    "562\tBacteria\tNA-Bacteria\tPseudomonadota\tNA\tNA\tNA\tEscherichia\tEscherichia coli",
                ],
            )

            out_with_root = td_p / "tax_root.tab"
            parse_taxonomy_xml(x, out_with_root, include_root=True)
            self.assertEqual(
                len(out_with_root.read_text(encoding="utf-8").splitlines()),
                3,
            )


if __name__ == "__main__":
    unittest.main()
