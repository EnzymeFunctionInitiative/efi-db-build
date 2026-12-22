"""Unit tests for efi_db_build.annotations schema definitions and overlays."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from efi_db_build.annotations import (
    AnnotationField,
    DEFAULT_ANNOTATION_SCHEMA,
    FieldValueType,
    MetadataFieldSpec,
    MetadataSchema,
    get_schema,
)
from efi_db_build.parse_annotations import parse_uniprot_dat

SAMPLE_DAT = """\
ID   P00001_TEST             Reviewed;         100 AA.
AC   P00001;
OX   NCBI_TaxID=562;
DE   RecName: Full=Test kinase;
OS   Escherichia coli.
DR   PDB; 1XYZ; X-ray; 2.0 A; A=1-100.
DR   Proteomes; UP000000625; Chromosome.
//
"""


class TestAnnotationsSchema(unittest.TestCase):
    """Tests for ``MetadataSchema``, YAML/JSON overlays, and parser integration."""

    def test_default_schema_immutability_and_duplicate_rejection(self) -> None:
        self.assertEqual(len(DEFAULT_ANNOTATION_SCHEMA.fields), 18)
        self.assertEqual(len(DEFAULT_ANNOTATION_SCHEMA.by_name), 18)
        self.assertEqual(len(DEFAULT_ANNOTATION_SCHEMA.by_short_name), 18)
        self.assertTrue(
            DEFAULT_ANNOTATION_SCHEMA.by_name[AnnotationField.GDNA].omit_zero_when_packed,
        )

        with self.assertRaises(TypeError):
            DEFAULT_ANNOTATION_SCHEMA.by_name["custom"] = MetadataFieldSpec(  # type: ignore[index]
                "custom",
                "cu",
            )

        with self.assertRaises(ValueError):
            MetadataSchema(
                fields=(
                    MetadataFieldSpec("organism", "o"),
                    MetadataFieldSpec("organism", "o2"),
                ),
            )

        with self.assertRaises(ValueError):
            MetadataSchema(
                fields=(
                    MetadataFieldSpec("organism", "o"),
                    MetadataFieldSpec("other", "o"),
                ),
            )

    def test_encode_row_and_decode_packed_json(self) -> None:
        schema = MetadataSchema(
            fields=(
                MetadataFieldSpec(AnnotationField.ORGANISM, "o", FieldValueType.STR),
                MetadataFieldSpec(AnnotationField.PDB, "pdb", FieldValueType.ARRAY),
                MetadataFieldSpec(
                    AnnotationField.GDNA,
                    "gd",
                    FieldValueType.STR,
                    omit_zero_when_packed=True,
                ),
                MetadataFieldSpec(
                    "hidden_field",
                    "hf",
                    FieldValueType.STR,
                    enabled=False,
                ),
            ),
        )
        meta = {
            AnnotationField.ORGANISM: "Escherichia coli",
            AnnotationField.PDB: ["1ABC", "2DEF"],
            AnnotationField.GDNA: "0",
            "hidden_field": "secret",
        }

        # Packed with allow_omit_zero=True omits gd="0" and skips enabled=False
        packed_default, tab_default = schema.encode_row(
            meta,
            pack_json=True,
            include_tab=True,
            allow_omit_zero=True,
        )
        self.assertEqual(packed_default, {"o": "Escherichia coli", "pdb": "1ABC,2DEF"})
        self.assertEqual(tab_default, ["Escherichia coli", "1ABC,2DEF", "0"])

        # allow_omit_zero=False keeps gd="0" (--keep-zero-gdna)
        packed_keep_zero, tab_no_include = schema.encode_row(
            meta,
            pack_json=True,
            include_tab=False,
            allow_omit_zero=False,
        )
        self.assertEqual(
            packed_keep_zero,
            {"o": "Escherichia coli", "pdb": "1ABC,2DEF", "gd": "0"},
        )
        self.assertEqual(tab_no_include, [])

        # Unpacked includes all enabled fields with canonical names
        unpacked, _ = schema.encode_row(meta, pack_json=False, include_tab=False)
        self.assertEqual(
            unpacked,
            {"organism": "Escherichia coli", "pdb": "1ABC,2DEF", "gdna": "0"},
        )

        # decode_packed_json maps short names to canonical names and keeps unknown keys
        packed_with_extra = {"o": "E. coli", "pdb": "1ABC,2DEF", "extra_k": "val"}
        self.assertEqual(
            schema.decode_packed_json(packed_with_extra, split_arrays=False),
            {"organism": "E. coli", "pdb": "1ABC,2DEF", "extra_k": "val"},
        )
        self.assertEqual(
            schema.decode_packed_json(packed_with_extra, split_arrays=True),
            {"organism": "E. coli", "pdb": ["1ABC", "2DEF"], "extra_k": "val"},
        )

    def test_get_schema_yaml_standalone_overlays_and_overrides(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)

            # Standalone YAML (core non-JSON fields without json_name are skipped)
            standalone_yaml = td_p / "standalone.yaml"
            standalone_yaml.write_text(
                """\
fields:
  - name: accession
    display: Accession
  - name: organism
    display: Organism
    db:
      json_name: o
      json_type: str
  - name: pdb
    db:
      json_name: pdb
      json_type: array
  - name: legacy_unused
    enabled: false
    db:
      json_name: lu
      json_type: str
""",
                encoding="utf-8",
            )
            s_standalone = get_schema(overlay_path=standalone_yaml)
            self.assertEqual([f.name for f in s_standalone.fields], ["organism", "pdb"])

            # Overlay YAML extending DEFAULT_ANNOTATION_SCHEMA
            overlay_yaml = td_p / "overlay.yaml"
            overlay_yaml.write_text(
                """\
extends: default
disabled_fields:
  - pdb
  - gdna
fields:
  - name: organism
    db:
      json_name: org
      json_type: str
  - name: custom_tag
    db:
      json_name: ctag
      json_type: array
""",
                encoding="utf-8",
            )
            s_overlay = get_schema(overlay_path=overlay_yaml)
            self.assertNotIn("pdb", s_overlay.by_name)
            self.assertNotIn("gdna", s_overlay.by_name)
            self.assertEqual(s_overlay.by_name["organism"].short_name, "org")
            self.assertIn("custom_tag", s_overlay.by_name)
            self.assertEqual(
                s_overlay.by_name["custom_tag"].value_type,
                FieldValueType.ARRAY,
            )

            # JSON overlay + programmatic overrides
            overlay_json = td_p / "overlay.json"
            overlay_json.write_text(
                json.dumps(
                    {
                        "overlay": True,
                        "fields": [
                            {
                                "name": "project_code",
                                "short_name": "pcode",
                                "value_type": "str",
                            },
                        ],
                    },
                ),
                encoding="utf-8",
            )
            s_json = get_schema(
                overlay_path=overlay_json,
                overrides={
                    "active_fields": ["organism", "description", "project_code"],
                    "disabled_fields": ["description"],
                    "extra_fields": [
                        MetadataFieldSpec("batch", "bch", FieldValueType.STR),
                    ],
                },
            )
            self.assertEqual([f.name for f in s_json.fields], ["organism", "project_code"])

            # extra_fields included when in active_fields
            s_with_extra = get_schema(
                overrides={
                    "active_fields": ["organism", "batch"],
                    "extra_fields": [
                        MetadataFieldSpec("batch", "bch", FieldValueType.STR),
                    ],
                },
            )
            self.assertEqual([f.name for f in s_with_extra.fields], ["organism", "batch"])

    def test_parse_uniprot_dat_with_schema_overlay_and_keep_zero_gdna(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            dat_p = td_p / "sample.dat"
            dat_p.write_text(SAMPLE_DAT, encoding="utf-8")

            # 1. --keep-zero-gdna (omit_zero_gdna=False) retains gd="0"
            out_keep_zero = td_p / "keep_zero.tab"
            parse_uniprot_dat(
                dat_paths=[dat_p],
                output_path=out_keep_zero,
                pack_json=True,
                omit_zero_gdna=False,
            )
            m_keep = json.loads(
                out_keep_zero.read_text(encoding="utf-8").splitlines()[0].split("\t")[5],
            )
            self.assertEqual(m_keep.get("gd"), "0")

            # 2. schema_overlay disabling pdb and renaming description short_name to 'desc'
            overlay_p = td_p / "overlay.yaml"
            overlay_p.write_text(
                """\
extends: default
disabled_fields:
  - pdb
fields:
  - name: description
    db:
      json_name: desc
      json_type: str
""",
                encoding="utf-8",
            )
            out_overlay = td_p / "overlay.tab"
            prot_p = td_p / "proteomes.tab"
            parse_uniprot_dat(
                dat_paths=[dat_p],
                output_path=out_overlay,
                proteome_path=prot_p,
                pack_json=True,
                schema_overlay=overlay_p,
            )
            m_over = json.loads(
                out_overlay.read_text(encoding="utf-8").splitlines()[0].split("\t")[5],
            )
            self.assertEqual(m_over["desc"], "Test kinase;")
            self.assertNotIn("d", m_over)
            self.assertNotIn("pdb", m_over)
            self.assertEqual(m_over["pr"], "UP000000625")
            # proteomes.tab emission remains unaffected
            self.assertEqual(
                prot_p.read_text(encoding="utf-8").splitlines(),
                ["UP000000625\tP00001"],
            )


if __name__ == "__main__":
    unittest.main()
