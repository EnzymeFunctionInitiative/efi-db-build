"""Unit tests for streaming taxonomy.xml parsing."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from efi_db_build import io_utils
from efi_db_build.parse_taxonomy import parse_taxonomy_xml

TAX_XML = """\
<?xml version="1.0" encoding="UTF-8"?>
<taxonSet>
  <taxon scientificName="root" taxId="1" hidden="true" taxonomicDivision="UNC" geneticCode="1">
    <children>
      <taxon scientificName="Bacteria" taxId="2" rank="domain"/>
    </children>
  </taxon>
  <taxon scientificName="Escherichia coli" taxId="562" rank="species" hidden="false" taxonomicDivision="PRO" geneticCode="11">
    <lineage>
      <taxon scientificName="Escherichia" taxId="561" rank="genus" hidden="false"/>
      <taxon scientificName="Bacteria" taxId="2" rank="domain" hidden="false"/>
      <taxon scientificName="Pseudomonadota" taxId="1224" rank="phylum" hidden="false"/>
      <taxon scientificName="root" taxId="1" hidden="true"/>
    </lineage>
  </taxon>
  <taxon scientificName="Dolichopodidae" taxId="7150" rank="family" hidden="false" taxonomicDivision="INV" geneticCode="1">
    <lineage>
      <taxon scientificName="Diptera" taxId="7147" rank="order" hidden="false"/>
      <taxon scientificName="Insecta" taxId="50557" rank="class" hidden="false"/>
      <taxon scientificName="Arthropoda" taxId="6656" rank="phylum" hidden="false"/>
      <taxon scientificName="Metazoa" taxId="33208" rank="kingdom" hidden="false"/>
      <taxon scientificName="Eukaryota" taxId="2759" rank="domain" hidden="false"/>
      <taxon scientificName="cellular organisms" taxId="131567" rank="cellular root" hidden="true"/>
      <taxon scientificName="root" taxId="1" hidden="true"/>
    </lineage>
    <children>
      <taxon scientificName="unclassified Dolichopodidae" taxId="7151"/>
    </children>
  </taxon>
  <taxon scientificName="Dolichopodidae sp. BIOUG14910-E12" taxId="2533942" rank="species" hidden="true" taxonomicDivision="INV" geneticCode="1">
    <lineage>
      <taxon scientificName="unclassified Dolichopodidae" taxId="7151" hidden="true"/>
      <taxon scientificName="Dolichopodidae" taxId="7150" rank="family" hidden="false"/>
      <taxon scientificName="Diptera" taxId="7147" rank="order" hidden="false"/>
      <taxon scientificName="Insecta" taxId="50557" rank="class" hidden="false"/>
      <taxon scientificName="Arthropoda" taxId="6656" rank="phylum" hidden="false"/>
      <taxon scientificName="Metazoa" taxId="33208" rank="kingdom" hidden="false"/>
      <taxon scientificName="Eukaryota" taxId="2759" rank="domain" hidden="false"/>
      <taxon scientificName="root" taxId="1" hidden="true"/>
    </lineage>
  </taxon>
</taxonSet>
"""


class TestTaxonomy(unittest.TestCase):
    """Tests for 9-column taxonomy formatting, nested lineage attributes, and --include-root."""

    def test_parse_taxonomy_lineage_inference_and_root_toggle(self) -> None:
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
                    "7150\tEukaryota\tMetazoa\tArthropoda\tInsecta\tDiptera\tNA\tNA\tDolichopodidae",
                    "7151\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tunclassified Dolichopodidae",
                    (
                        "2533942\tEukaryota\tMetazoa\tArthropoda\tInsecta\tDiptera\t"
                        "Dolichopodidae\tunclassified Dolichopodidae\t"
                        "Dolichopodidae sp. BIOUG14910-E12"
                    ),
                ],
            )

            out_with_root = td_p / "tax_root.tab"
            parse_taxonomy_xml(x, out_with_root, include_root=True)
            root_lines = out_with_root.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(root_lines), 6)
            self.assertEqual(root_lines[0], "1\tNA\tNA\tNA\tNA\tNA\tNA\tNA\troot")

    def test_stdlib_elementtree_fallback_matches_default(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            xml_p = td_p / "tax.xml"
            xml_p.write_text(TAX_XML, encoding="utf-8")

            def_out = td_p / "def.tab"
            std_out = td_p / "std.tab"

            n_def = parse_taxonomy_xml(xml_p, def_out, include_root=False)
            with mock.patch.object(io_utils, "_lxml_etree", None):
                n_std = parse_taxonomy_xml(xml_p, std_out, include_root=False)

            self.assertEqual(n_def, 5)
            self.assertEqual(n_std, 5)
            self.assertEqual(
                def_out.read_text(encoding="utf-8"),
                std_out.read_text(encoding="utf-8"),
            )


if __name__ == "__main__":
    unittest.main()
