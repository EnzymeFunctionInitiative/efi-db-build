"""Unit tests for standalone and single-pass proteome membership extraction."""

from __future__ import annotations

import gzip
import tempfile
import unittest
from pathlib import Path

from efi_db_build.extract_proteomes import extract_proteomes
from efi_db_build.parse_annotations import parse_uniprot_dat

SAMPLE_DAT = """\
ID   A0A150IIS2_9EURY        Unreviewed;       100 AA.
AC   A0A150IIS2; A0A999ZZZ9;
AC   A0A888YYY8;
OX   NCBI_TaxID=1001;
DE   SubName: Full=Shared protein;
DR   EMBL; AAA00001; KAB00001.1; -; Genomic_DNA.
DR   Proteomes; UP000091929; Unassembled WGS sequence.
DR   Proteomes; UP000092401; Chromosome 1.
DR   Proteomes; UP000092401; Chromosome 2.
DR   Proteomes; UP000092403; Unassembled WGS sequence.
KW   Reference proteome {ECO:0000313|Proteomes:UP000091929}.
SQ   SEQUENCE   100 AA;  11000 MW;  0000000000000000 CRC64;
     MKKKKKKKKK
//
ID   Q00002_NOPROT           Unreviewed;        50 AA.
AC   Q00002;
OX   NCBI_TaxID=1002;
DE   SubName: Full=Orphan protein;
SQ   SEQUENCE   50 AA;  5000 MW;  0000000000000000 CRC64;
     MKKKKKKKKK
//
ID   A0A846N5S5_9BACT        Unreviewed;       200 AA.
AC   A0A846N5S5;
OX   NCBI_TaxID=1003;
DE   SubName: Full=Another protein;
DR   Proteomes; UP000615634; Unassembled WGS sequence.
DR   Proteomes; UP000651336; Unassembled WGS sequence.
SQ   SEQUENCE   200 AA;  22000 MW;  0000000000000000 CRC64;
     MKKKKKKKKK
//
"""

EXPECTED = [
    "UP000091929\tA0A150IIS2",
    "UP000092401\tA0A150IIS2",
    "UP000092403\tA0A150IIS2",
    "UP000615634\tA0A846N5S5",
    "UP000651336\tA0A846N5S5",
]


class TestExtractProteomes(unittest.TestCase):
    """Tests ensuring standalone and annotations-pass proteome extraction agree."""

    def test_extract_plain_and_gz(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            plain = td_p / "a.dat"
            plain.write_text(SAMPLE_DAT, encoding="utf-8")
            gz = td_p / "b.dat.gz"
            with gzip.open(gz, "wt", encoding="utf-8") as fh:
                fh.write(SAMPLE_DAT)

            out = td_p / "proteomes.tab"
            n = extract_proteomes([plain], out)
            self.assertEqual(n, 5)
            # Primary accession only; multi-component proteomes collapsed; entries without proteomes omitted
            self.assertEqual(out.read_text(encoding="utf-8").splitlines(), EXPECTED)

            out2 = td_p / "proteomes2.tab"
            n2 = extract_proteomes([plain, gz], out2)
            self.assertEqual(n2, 10)
            self.assertEqual(
                out2.read_text(encoding="utf-8").splitlines(),
                EXPECTED + EXPECTED,
            )

    def test_matches_annotation_pass(self) -> None:
        """Standalone extractor and the single-pass annotations parser agree."""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            dat = td_p / "x.dat"
            dat.write_text(SAMPLE_DAT, encoding="utf-8")

            standalone = td_p / "standalone.tab"
            extract_proteomes([dat], standalone)

            via_anno = td_p / "via_anno.tab"
            parse_uniprot_dat(
                dat_paths=[dat],
                output_path=td_p / "annotations.tab",
                proteome_path=via_anno,
            )
            self.assertEqual(
                standalone.read_text(encoding="utf-8"),
                via_anno.read_text(encoding="utf-8"),
            )


if __name__ == "__main__":
    unittest.main()
