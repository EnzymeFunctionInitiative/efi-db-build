"""Unit tests for schema-driven SQL DDL and bulk import script generation."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from efi_db_build.generate_sql import (
    discover_tables_from_outputs,
    generate_sql_files,
    load_schema,
)

SCHEMA_PATH = Path(__file__).resolve().parents[2] / "schemas" / "efi_tables.json"


class TestGenerateSql(unittest.TestCase):
    """Tests for output table discovery, column sizing, and MySQL load syntax."""

    def test_schema_discovery_custom_len_and_widened_family_info(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            out_dir = td_p / "out"
            out_dir.mkdir()
            for fname in (
                "annotations.tab",
                "family_info.tab",
                "metadata_schema.tab",
                "colors.tab",
            ):
                (out_dir / fname).write_text("", encoding="utf-8")

            schema = load_schema(SCHEMA_PATH)
            tables = discover_tables_from_outputs(
                schema,
                out_dir,
                sql_family_tables=["PFAM"],
            )
            self.assertEqual(
                tables,
                ["annotations", "colors", "version", "family_info", "metadata_schema"],
            )

            mysql_sql = td_p / "mysql.sql"
            generate_sql_files(
                SCHEMA_PATH,
                mysql_sql,
                tables=tables,
                data_dir="output",
                db_type="mysql",
                accession_max_len=64,
            )
            txt = mysql_sql.read_text(encoding="utf-8")
            self.assertIn("accession VARCHAR(64) PRIMARY KEY", txt)
            self.assertIn("family VARCHAR(24) PRIMARY KEY", txt)
            self.assertIn(
                "LOAD DATA LOCAL INFILE 'output/annotations.tab' INTO TABLE annotations"
                " FIELDS TERMINATED BY '\\t' ESCAPED BY '' LINES TERMINATED BY '\\n';",
                txt,
            )
            self.assertEqual(txt.count("taxonomy_id INT"), 1)


if __name__ == "__main__":
    unittest.main()
