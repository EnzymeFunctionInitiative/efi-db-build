"""Schema-driven SQL DDL + bulk import generator for MySQL and SQLite."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from .io_utils import open_text_write

FAMILY_DB_TO_SQL_TABLE = {
    "PFAM": "PFAM",
    "INTERPRO": "INTERPRO",
    "NCBIFAM": "TIGRFAMs",
    "TIGRFAM": "TIGRFAMs",
    "TIGRFAMS": "TIGRFAMs",
    "CATHGENE3D": "GENE3D",
    "GENE3D": "GENE3D",
    "SSF": "SSF",
}


def load_schema(schema_path: str | Path) -> dict[str, Any]:
    with open(schema_path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def _substitute_type(type_spec: str, accession_max_len: int) -> str:
    idmap_len = max(15, accession_max_len)
    return (
        type_spec.replace("${accession_max_len}", str(accession_max_len))
        .replace("${idmapping_acc_len}", str(idmap_len))
    )


def render_table_sql(
    table_name: str,
    table_def: dict[str, Any],
    data_dir: str,
    db_type: str,
    accession_max_len: int,
    file_override: str | None = None,
) -> str:
    """Render DROP/CREATE/INDEX/LOAD transaction block for one table."""
    start_tx = "BEGIN TRANSACTION;" if db_type == "sqlite" else "START TRANSACTION;"
    col_lines = []
    for col in table_def["columns"]:
        ctype = _substitute_type(col["type"], accession_max_len)
        pk = " PRIMARY KEY" if col.get("primary_key") else ""
        col_lines.append(f"    {col['name']} {ctype}{pk}")

    lines = [
        start_tx,
        f"SELECT 'CREATING {table_name}' AS '';",
        f"DROP TABLE IF EXISTS {table_name};",
        f"CREATE TABLE {table_name}(",
        ",\n".join(col_lines),
        ");",
    ]

    for idx in table_def.get("indexes", []):
        cols = ", ".join(idx["columns"])
        lines.append(f"CREATE INDEX {idx['name']} ON {table_name} ({cols});")

    for stmt in table_def.get("static_inserts", []):
        lines.append(stmt)

    data_file = file_override if file_override is not None else table_def.get("file")
    if data_file:
        full_path = str(Path(data_dir) / data_file) if not Path(data_file).is_absolute() else data_file
        lines.append(f"SELECT 'LOADING {table_name}' AS '';")
        if db_type == "sqlite":
            lines.append(f".import '{full_path}' {table_name}")
        else:
            # # LEGACY_FIX: load-data-infile-syntax — Legacy builddb.pl omitted
            # the space between INFILE and path on proteome, hardcoded stale
            # paths, and left MySQL's default backslash unescaping enabled.
            lines.append(
                f"LOAD DATA LOCAL INFILE '{full_path}' INTO TABLE {table_name}"
                " FIELDS TERMINATED BY '\\t' ESCAPED BY '' LINES TERMINATED BY '\\n';"
            )

    lines.append("COMMIT;")
    lines.append("")
    return "\n".join(lines)


def generate_sql_files(
    schema_path: str | Path,
    output_sql: str | Path,
    tables: list[str],
    data_dir: str = "output",
    db_type: str = "mysql",
    accession_max_len: int = 10,
    file_overrides: dict[str, str] | None = None,
) -> int:
    """Write DDL + bulk load SQL script for the specified tables."""
    schema = load_schema(schema_path)
    all_tables = schema["tables"]
    overrides = file_overrides or {}

    chunks: list[str] = []
    if db_type == "sqlite":
        chunks.append('.separator "\\t"\n\n')

    rendered = 0
    for tname in tables:
        if tname not in all_tables:
            raise KeyError(f"Table '{tname}' is not defined in {schema_path}")
        chunks.append(
            render_table_sql(
                table_name=tname,
                table_def=all_tables[tname],
                data_dir=data_dir,
                db_type=db_type,
                accession_max_len=accession_max_len,
                file_override=overrides.get(tname),
            )
        )
        rendered += 1

    with open_text_write(output_sql) as fh:
        fh.write("\n".join(chunks))

    return rendered


def discover_tables_from_outputs(
    schema: dict[str, Any],
    output_dir: Path,
    sql_family_tables: list[str],
    include_unified_families: bool = True,
) -> list[str]:
    """Determine which tables to emit based on existing output files and params."""
    all_tables = schema["tables"]
    family_allowed = {
        FAMILY_DB_TO_SQL_TABLE.get(d.strip().upper(), d.strip().upper())
        for d in sql_family_tables
        if d.strip()
    }

    ordered: list[str] = []
    for tname, tdef in all_tables.items():
        cat = tdef.get("category", "")
        fname = tdef.get("file")
        if tname == "version":
            ordered.append(tname)
            continue
        if not fname:
            continue
        fpath = output_dir / fname
        if not fpath.exists():
            continue
        if cat == "family" and tname not in family_allowed:
            continue
        if cat == "family_unified" and not include_unified_families:
            continue
        ordered.append(tname)

    return ordered


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Generate MySQL or SQLite DDL + load SQL scripts")
    parser.add_argument("--schema", required=True, help="Path to schemas/efi_tables.json")
    parser.add_argument("--output", required=True, help="Output .sql file path")
    parser.add_argument("--db-type", choices=["mysql", "sqlite"], default="mysql")
    parser.add_argument(
        "--data-dir",
        default="output",
        help="Path prefix used in LOAD DATA LOCAL INFILE / .import statements",
    )
    parser.add_argument(
        "--output-dir",
        help="Directory to scan for present .tab files when --tables is omitted",
    )
    parser.add_argument(
        "--tables",
        help="Explicit comma-separated list of table names to emit",
    )
    parser.add_argument(
        "--sql-family-tables",
        default="PFAM,INTERPRO,NCBIFAM",
        help="Family DBs whose per-DB SQL tables should be emitted when auto-discovering",
    )
    parser.add_argument("--no-unified-families", action="store_true")
    parser.add_argument("--accession-max-len", type=int, default=10)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    schema = load_schema(args.schema)

    if args.tables:
        tables = [t.strip() for t in args.tables.split(",") if t.strip()]
    elif args.output_dir:
        fam_list = [d.strip() for d in args.sql_family_tables.split(",") if d.strip()]
        tables = discover_tables_from_outputs(
            schema=schema,
            output_dir=Path(args.output_dir),
            sql_family_tables=fam_list,
            include_unified_families=not args.no_unified_families,
        )
    else:
        raise ValueError("Either --tables or --output-dir must be provided")

    generate_sql_files(
        schema_path=args.schema,
        output_sql=args.output,
        tables=tables,
        data_dir=args.data_dir,
        db_type=args.db_type,
        accession_max_len=args.accession_max_len,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
