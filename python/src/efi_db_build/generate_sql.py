"""Schema-driven SQL DDL + bulk import generator for MySQL and SQLite."""

from __future__ import annotations

import argparse
import json
import os
import sys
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


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for SQL DDL and load script generation.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--schema",
        required=True,
        help="Path to schemas/efi_tables.json",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output .sql file path",
    )
    parser.add_argument(
        "--db-type",
        choices=["mysql", "sqlite"],
        default="mysql",
        help="Target SQL dialect for DDL and bulk import statements",
    )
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
    parser.add_argument(
        "--no-unified-families",
        action="store_true",
        help="Omit unified family tables when auto-discovering outputs",
    )
    parser.add_argument(
        "--accession-max-len",
        type=int,
        default=10,
        help="Maximum accession length substituted into VARCHAR schema types",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Generate MySQL or SQLite DDL + load SQL scripts",
    )
    add_args(parser)
    return parser


def check_args(args: argparse.Namespace) -> argparse.Namespace:
    """
    Validate parsed CLI arguments and normalize filesystem paths.

    Leaves ``args.data_dir`` untouched so relative SQL import prefixes such as
    ``"output"`` remain relative inside generated ``LOAD DATA`` / ``.import``
    statements.

    Parameters
    ----------
        args
            Parsed command-line arguments from create_parser()

    Returns
        Validated arguments with normalized schema/output filesystem paths
    """
    fail = False

    if not args.schema or not os.path.isfile(args.schema):
        print(f"Error: schema file not found: {args.schema}", file=sys.stderr)
        fail = True

    if not args.tables and not args.output_dir:
        print("Error: either --tables or --output-dir must be provided", file=sys.stderr)
        fail = True

    if args.output_dir is not None and not os.path.isdir(args.output_dir):
        print(f"Error: --output-dir directory not found: {args.output_dir}", file=sys.stderr)
        fail = True

    if args.accession_max_len < 1:
        print(
            f"Error: --accession-max-len must be >= 1, got {args.accession_max_len}",
            file=sys.stderr,
        )
        fail = True

    if fail:
        sys.exit(1)

    args.schema = os.path.abspath(args.schema)
    args.output = os.path.abspath(args.output)
    if args.output_dir is not None:
        args.output_dir = os.path.abspath(args.output_dir)

    return args


def load_schema(schema_path: str | Path) -> dict[str, Any]:
    """
    Load the JSON table schema definition file.

    Parameters
    ----------
        schema_path
            Path to ``efi_tables.json``

    Returns
    -------
        Parsed JSON dictionary containing ``tables`` definitions
    """
    with open(schema_path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def _substitute_type(type_spec: str, accession_max_len: int) -> str:
    """Expand parameterized VARCHAR length placeholders inside a SQL column type."""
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
    """
    Render DROP/CREATE/INDEX/LOAD transaction block for one SQL table.

    Parameters
    ----------
        table_name
            Target SQL table name
        table_def
            Table definition dictionary from ``efi_tables.json``
        data_dir
            Path prefix prepended to relative TSV filenames in import statements
        db_type
            Target SQL dialect (``"mysql"`` or ``"sqlite"``)
        accession_max_len
            Maximum accession width substituted into SQL column types
        file_override
            Optional TSV filename override replacing ``table_def["file"]``

    Returns
    -------
        Formatted SQL transaction block string
    """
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
        full_path = (
            str(Path(data_dir) / data_file)
            if not Path(data_file).is_absolute()
            else data_file
        )
        lines.append(f"SELECT 'LOADING {table_name}' AS '';")
        if db_type == "sqlite":
            lines.append(f".import '{full_path}' {table_name}")
        else:
            # # LEGACY_FIX: load-data-infile-syntax — Legacy builddb.pl omitted
            # the space between INFILE and path on proteome, hardcoded stale
            # paths, and left MySQL's default backslash unescaping enabled.
            lines.append(
                f"LOAD DATA LOCAL INFILE '{full_path}' INTO TABLE {table_name}"
                " FIELDS TERMINATED BY '\\t' ESCAPED BY '' LINES TERMINATED BY '\\n';",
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
    """
    Write DDL and bulk load SQL script for the specified tables.

    Parameters
    ----------
        schema_path
            Path to ``efi_tables.json``
        output_sql
            Destination ``.sql`` output path
        tables
            Ordered list of SQL table names to render
        data_dir
            Path prefix used in SQL bulk-import commands
        db_type
            Target SQL dialect (``"mysql"`` or ``"sqlite"``)
        accession_max_len
            Maximum accession width substituted into column types
        file_overrides
            Optional mapping of ``table_name -> data_file`` overrides

    Returns
    -------
        Number of table blocks rendered
    """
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
            ),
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
    """
    Determine which SQL tables to emit based on present output ``.tab`` files.

    Parameters
    ----------
        schema
            Parsed schema dictionary from ``load_schema()``
        output_dir
            Directory scanned for generated ``.tab`` files
        sql_family_tables
            Allowed family DB identifiers for per-database family tables
        include_unified_families
            When False, skip ``category == "family_unified"`` tables

    Returns
    -------
        Ordered list of table names whose backing files exist
    """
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

        # Always emit the static schema version table even though it has no .tab file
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


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and generate MySQL/SQLite DDL and import scripts.

    Parameters
    ----------
        argv
            Optional argument vector; defaults to sys.argv when None

    Returns
    -------
        Process exit status code (0 on success)
    """
    parser = create_parser()
    args = check_args(parser.parse_args(argv))

    schema = load_schema(args.schema)

    if args.tables:
        tables = [t.strip() for t in args.tables.split(",") if t.strip()]
    else:
        fam_list = [d.strip() for d in args.sql_family_tables.split(",") if d.strip()]
        tables = discover_tables_from_outputs(
            schema=schema,
            output_dir=Path(args.output_dir),
            sql_family_tables=fam_list,
            include_unified_families=not args.no_unified_families,
        )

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
