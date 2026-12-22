"""Unit tests for streaming UniProtKB .dat annotation parsing."""

from __future__ import annotations

import gzip
import json
import tempfile
import unittest
from pathlib import Path

from efi_db_build.parse_annotations import parse_uniprot_dat

SAMPLE_TREMBL = """\
ID   A0A001_TEST             Unreviewed;       120 AA.
AC   A0A001; A0A999;
OX   NCBI_TaxID=1001;
DE   SubName: Full=Beta & gamma hydrolase {ECO:0000313|EMBL:AAA};
DE   Flags: Fragment;
DE   EC=3.1.1.1 {ECO:0000256|RuleBase:RU1};
DE   EC=3.1.1.2;
OS   Escherichia coli (strain K12) (extra).
GN   Name=yabA {ECO:0000313}; Synonyms=oldA, oldB;
GN   ORFNames=b0001;
CC   -!- FUNCTION: Does A & B.
CC       Reaction=ATP + H2O = ADP; Xref=Rhea:RHEA:99999;
CC   -!- CATALYTIC ACTIVITY:
CC       Reaction=Substrate + H2O = Product;
CC         Xref=Rhea:RHEA:11111, ChEBI:CHEBI:123;
CC       PhysiologicalDirection=left-to-right; Xref=Rhea:RHEA:11112;
CC   -!- SUBCELLULAR LOCATION: Cytoplasm.
CC       Reaction=Ignored; Xref=Rhea:RHEA:88888;
CC   -!- CATALYTIC ACTIVITY:
CC       Reaction=Second reaction; Xref=Rhea:RHEA:22222;
DR   PFAM; PF00001; 7tm_1; 1.
DR   GO; GO:0005524; F:ATP binding, Mg; IDA:UniProtKB.
DR   GO; GO:0006412; P:translation; IEA:InterPro.
DR   Proteomes; UP000000625; Chromosome.
//
"""

SAMPLE_SPROT = """\
ID   P00001_TEST             Reviewed;         250 AA.
AC   P00001;
OX   NCBI_TaxID=2002;
DE   RecName: Full=Alpha <kinase> & co {ECO:0000255};
OS   Bacillus subtilis.
DR   PDB; 1XYZ; X-ray; 2.0 A; A=1-250.
//
"""


class TestParseAnnotations(unittest.TestCase):
    """Regression suite for ``parse_uniprot_dat`` and legacy behavioral fixes."""

    def test_legacy_fixes_and_xgmml_escaping(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            trembl = td_p / "trembl.dat"
            sprot = td_p / "sprot.dat.gz"
            trembl.write_text(SAMPLE_TREMBL, encoding="utf-8")
            with gzip.open(sprot, "wt", encoding="utf-8") as gz:
                gz.write(SAMPLE_SPROT)

            af = td_p / "alphafold.csv"
            af.write_text("P00001,1,250,AF-P00001-F1,4\n", encoding="utf-8")
            gdna = td_p / "gdna.tab"
            gdna.write_text("1001 \n", encoding="utf-8")
            hmp = td_p / "hmp.tab"
            cols = [""] * 48
            cols[5] = "1001"
            cols[16] = "Gut, Oral"
            cols[47] = "Anaerobe"
            hmp.write_text("\t".join(cols) + "\n", encoding="utf-8")

            out_tab = td_p / "annotations.tab"
            frag_list = td_p / "fragment_ids.list"
            prot_tab = td_p / "proteomes.tab"

            count = parse_uniprot_dat(
                dat_paths=[trembl, sprot],
                output_path=out_tab,
                fragment_ids_path=frag_list,
                proteome_path=prot_tab,
                alphafold_path=af,
                hmp_path=hmp,
                gdna_path=gdna,
                pack_json=True,
            )
            self.assertEqual(count, 2)

            rows = [
                line.split("\t")
                for line in out_tab.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(len(rows), 2)

            # Row 1: TrEMBL fragment
            r1 = rows[0]
            self.assertEqual(r1[:5], ["A0A001", "0", "1", "120", "1001"])
            m1 = json.loads(r1[5])
            self.assertEqual(m1["d"], "Beta and gamma hydrolase")
            self.assertEqual(m1["o"], "Escherichia coli (strain K12)")
            # Multi-EC joined by '; ', evidence stripped, deduplicated
            self.assertEqual(m1["ec"], "3.1.1.1; 3.1.1.2")
            # GN continuation preserved primary name
            self.assertEqual(m1["gn"], "yabA")
            # CC state reset prevents FUNCTION/SUBCELLULAR LOCATION bleed, keeps both CATALYTIC ACTIVITY blocks
            self.assertEqual(m1["rh"], "RHEA:11111,RHEA:11112,RHEA:22222")
            # GO molecular function only, comma replaced with space
            self.assertEqual(m1["go"], "0005524 ATP binding  Mg")
            self.assertEqual(m1["gd"], "1")
            self.assertEqual(m1["hs"], "Gut,Oral")
            self.assertEqual(m1["ho"], "Anaerobe")

            # Row 2: Swiss-Prot non-fragment, gd=0 omitted under --pack-json
            r2 = rows[1]
            self.assertEqual(r2[:5], ["P00001", "1", "0", "250", "2002"])
            m2 = json.loads(r2[5])
            self.assertEqual(m2["d"], "Alpha kinase and co")
            self.assertEqual(m2["af"], "AF-P00001-F1")
            self.assertEqual(m2["pdb"], "1XYZ")
            self.assertNotIn("gd", m2)

            self.assertEqual(frag_list.read_text(encoding="utf-8").splitlines(), ["A0A001"])
            self.assertEqual(
                prot_tab.read_text(encoding="utf-8").splitlines(),
                ["UP000000625\tA0A001"],
            )

    def test_alphafold_v6_numeric_duplicates_brenda_and_gn_fallback(self) -> None:
        sample = """\
ID   A0AA47_TEST             Unreviewed;       221 AA.
AC   A0AA47KVD5;
OX   NCBI_TaxID=9606;
DE   SubName: Full=Inosine-5\\'-monophosphate dehydrogenase {ECO:0000313|EMBL:AAA};
OS   Homo sapiens (Human).
GN   ORFNames=LOC123_45 {ECO:0000313|EMBL:AAA00001.1};
DR   BRENDA; 3.1.1.1; 123.
//
ID   P99999_TEST             Reviewed;         100 AA.
AC   P99999;
OX   NCBI_TaxID=9606;
DE   RecName: Full=Duplicate AF protein;
OS   Homo sapiens.
GN   Synonyms=alt1, alt2; OrderedLocusNames=OL1;
//
"""
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            dat_p = td_p / "test.dat"
            dat_p.write_text(sample, encoding="utf-8")
            af_p = td_p / "accession_ids.csv"
            af_p.write_bytes(
                (
                    "P99999,1,100,AF-P99999-F1,4\r\n"
                    "A0AA47KVD5,1,221,AF-0000000365842984,1\r\n"
                    "P99999,1,100,AF-P99999-F2,4\r\n"
                ).encode("utf-8"),
            )
            out_tab = td_p / "annotations.tab"

            count = parse_uniprot_dat(
                dat_paths=[dat_p],
                output_path=out_tab,
                alphafold_path=af_p,
                pack_json=True,
            )
            self.assertEqual(count, 2)

            rows = [
                line.split("\t")
                for line in out_tab.read_text(encoding="utf-8").splitlines()
            ]
            m1 = json.loads(rows[0][5])
            self.assertEqual(m1["d"], "Inosine-5'-monophosphate dehydrogenase")
            self.assertEqual(m1["af"], "AF-0000000365842984")
            self.assertEqual(m1["gn"], "LOC123_45")
            self.assertEqual(m1["br"], "3.1.1.1 123")
            self.assertEqual(m1["o"], "Homo sapiens")

            m2 = json.loads(rows[1][5])
            self.assertEqual(m2["af"], "AF-P99999-F2")
            self.assertEqual(m2["gn"], "alt1")


if __name__ == "__main__":
    unittest.main()
