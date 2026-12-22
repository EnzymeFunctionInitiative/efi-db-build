"""Unit tests for custom and hybrid FASTA + metadata ingestion."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from efi_db_build.ingest_custom_annotations import ingest_custom_annotations


class TestCustomDataset(unittest.TestCase):
    """Tests for custom schemas, XGMML escaping, and hybrid collision policies."""

    def test_custom_fasta_tsv_schema_and_xgmml(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            fa = td_p / "custom.fasta"
            fa.write_text(
                ">PROP_ENZYME_00000001 proprietary enzyme A\n"
                "MKTLLILTCL\n"
                "VAVAL\n"
                ">PROP_ENZYME_00000002 proprietary enzyme B\n"
                "ACDEFGHIK\n",
                encoding="utf-8",
            )
            meta = td_p / "meta.tsv"
            meta.write_text(
                "accession\treviewed\tis_fragment\ttax_id\tdescription\tproject_tags\tassay_score\n"
                "PROP_ENZYME_00000001\t1\t0\t0\tOxidoreductase & <cofactor>\talpha;beta\t9.5\n"
                "PROP_ENZYME_00000002\t0\t1\t9606\tFragment peptide\tgamma\t1.2\n",
                encoding="utf-8",
            )
            schema = td_p / "schema.json"
            schema.write_text(
                json.dumps(
                    {
                        "dataset_name": "internal_enzymes",
                        "id_column": "accession",
                        "core_columns": {
                            "status_col": "reviewed",
                            "is_fragment_col": "is_fragment",
                            "taxonomy_id_col": "tax_id",
                        },
                        "fields": [
                            {
                                "source_col": "description",
                                "json_key": "d",
                                "display_name": "Description",
                                "type": "str",
                                "xgmml_escape": True,
                            },
                            {
                                "source_col": "project_tags",
                                "json_key": "ptags",
                                "display_name": "Project Tags",
                                "type": "array",
                                "is_list": True,
                                "list_delim": ";",
                                "xgmml_escape": True,
                            },
                            {
                                "source_col": "assay_score",
                                "json_key": "ascore",
                                "display_name": "Score",
                                "type": "float",
                                "xgmml_escape": False,
                            },
                        ],
                    },
                ),
                encoding="utf-8",
            )

            out_anno = td_p / "annotations.tab"
            out_frags = td_p / "fragment_ids.list"
            out_ms = td_p / "metadata_schema.tab"
            out_di = td_p / "dataset_info.tab"

            n = ingest_custom_annotations(
                fasta_paths=[fa],
                output_path=out_anno,
                metadata_path=meta,
                schema_path=schema,
                accession_max_len=32,
                id_parser="first_token",
                fragment_ids_path=out_frags,
                out_metadata_schema_path=out_ms,
                out_dataset_info_path=out_di,
            )
            self.assertEqual(n, 2)

            rows = [
                line.split("\t")
                for line in out_anno.read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(rows[0][:5], ["PROP_ENZYME_00000001", "1", "0", "15", "0"])
            m0 = json.loads(rows[0][5])
            self.assertEqual(m0["d"], "Oxidoreductase and cofactor")
            self.assertEqual(m0["ptags"], "alpha,beta")
            self.assertEqual(m0["ascore"], 9.5)

            self.assertEqual(
                out_frags.read_text(encoding="utf-8").splitlines(),
                ["PROP_ENZYME_00000002"],
            )
            ms_lines = out_ms.read_text(encoding="utf-8").splitlines()
            self.assertIn("ptags\tProject Tags\tarray\t1", ms_lines)
            di_lines = out_di.read_text(encoding="utf-8").splitlines()
            self.assertIn("dataset_name\tinternal_enzymes", di_lines)

    def test_hybrid_collision_policies_and_length_check(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            fa = td_p / "c.fasta"
            fa.write_text(">P00001\nMKT\n>CUST_01\nACD\n", encoding="utf-8")
            base = td_p / "base.tab"
            base.write_text(
                'P00001\t1\t0\t99\t9606\t{"d":"Base"}\n',
                encoding="utf-8",
            )

            with self.assertRaises(ValueError):
                ingest_custom_annotations(
                    fasta_paths=[fa],
                    output_path=td_p / "err.tab",
                    base_annotations_path=base,
                    collision_policy="error",
                    dataset_mode="hybrid",
                )

            out_pref_cust = td_p / "pref_cust.tab"
            ingest_custom_annotations(
                fasta_paths=[fa],
                output_path=out_pref_cust,
                base_annotations_path=base,
                collision_policy="prefer_custom",
                dataset_mode="hybrid",
            )
            lines = out_pref_cust.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            self.assertTrue(lines[0].startswith("P00001\t0\t0\t3\t"))

            out_pref_up = td_p / "pref_up.tab"
            ingest_custom_annotations(
                fasta_paths=[fa],
                output_path=out_pref_up,
                base_annotations_path=base,
                collision_policy="prefer_uniprot",
                dataset_mode="hybrid",
            )
            lines_up = out_pref_up.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines_up), 2)
            self.assertTrue(lines_up[0].startswith("P00001\t1\t0\t99\t"))


if __name__ == "__main__":
    unittest.main()
