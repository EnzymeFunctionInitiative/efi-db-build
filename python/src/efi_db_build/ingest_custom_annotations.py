"""Ingest custom or hybrid FASTA + metadata (TSV/CSV/JSONL) into annotations.tab."""

from __future__ import annotations

import argparse
import contextlib
import csv
import datetime as dt
import json
import os
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from .io_utils import (
    extract_fasta_id,
    json_dumps_canonical,
    open_text_read,
    open_text_write,
    xgmml_sanitize,
)


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for custom/hybrid annotation ingestion.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--fasta",
        nargs="+",
        required=True,
        help="One or more FASTA[.gz] files",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output annotations.tab path",
    )
    parser.add_argument(
        "--metadata",
        help="Optional TSV/CSV/JSONL metadata file",
    )
    parser.add_argument(
        "--metadata-format",
        choices=["auto", "tsv", "csv", "jsonl"],
        default="auto",
        help="Metadata file format (auto infers from filename suffix)",
    )
    parser.add_argument(
        "--metadata-schema",
        help="Optional metadata_schema.json path",
    )
    parser.add_argument(
        "--base-annotations",
        help="Optional existing annotations.tab for hybrid mode",
    )
    parser.add_argument(
        "--collision-policy",
        choices=["error", "prefer_custom", "prefer_uniprot"],
        default="error",
        help="How to resolve duplicate accessions in hybrid mode",
    )
    parser.add_argument(
        "--accession-max-len",
        type=int,
        default=64,
        help="Maximum allowed accession string length",
    )
    parser.add_argument(
        "--id-parser",
        choices=["uniprot", "first_token", "regex"],
        default="first_token",
        help="Strategy used to extract sequence IDs from FASTA headers",
    )
    parser.add_argument(
        "--id-regex",
        help="Regex with capture group when --id-parser=regex",
    )
    parser.add_argument(
        "--fragment-ids",
        help="Optional output fragment_ids.list",
    )
    parser.add_argument(
        "--out-metadata-schema",
        help="Optional output metadata_schema.tab",
    )
    parser.add_argument(
        "--out-dataset-info",
        help="Optional output dataset_info.tab",
    )
    parser.add_argument(
        "--dataset-mode",
        default="custom",
        help="Dataset mode recorded in dataset_info.tab",
    )
    parser.add_argument(
        "--dataset-name",
        default="custom",
        help="Fallback dataset name recorded in dataset_info.tab",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Ingest custom/hybrid FASTA + metadata into annotations.tab",
    )
    add_args(parser)
    return parser


def check_args(args: argparse.Namespace) -> argparse.Namespace:
    """
    Validate parsed CLI arguments and normalize filesystem paths.

    Parameters
    ----------
        args
            Parsed command-line arguments from create_parser()

    Returns
    -------
        Validated arguments with normalized absolute paths
    """
    fail = False

    for fasta_path in args.fasta:
        if not os.path.isfile(fasta_path):
            print(f"Error: input FASTA file not found: {fasta_path}", file=sys.stderr)
            fail = True

    optional_input_flags = (
        ("metadata", "--metadata"),
        ("metadata_schema", "--metadata-schema"),
        ("base_annotations", "--base-annotations"),
    )
    for attr, flag in optional_input_flags:
        val = getattr(args, attr)
        if val is not None and not os.path.isfile(val):
            print(f"Error: {flag} file not found: {val}", file=sys.stderr)
            fail = True

    if args.accession_max_len < 1:
        print(
            f"Error: --accession-max-len must be >= 1, got {args.accession_max_len}",
            file=sys.stderr,
        )
        fail = True

    if args.id_parser == "regex" and not args.id_regex:
        print("Error: --id-regex is required when --id-parser=regex", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.fasta = [os.path.abspath(path) for path in args.fasta]
    args.output = os.path.abspath(args.output)

    for attr in (
        "metadata",
        "metadata_schema",
        "base_annotations",
        "fragment_ids",
        "out_metadata_schema",
        "out_dataset_info",
    ):
        val = getattr(args, attr)
        if val is not None:
            setattr(args, attr, os.path.abspath(val))

    return args


def _iter_fasta_lengths(
    fasta_paths: Iterable[str | Path],
    id_parser: str,
    id_regex: str | None,
) -> list[tuple[str, int]]:
    """
    Stream FASTA file(s) and return ordered ``(accession, seq_len)`` pairs.

    Parameters
    ----------
        fasta_paths
            Input FASTA[.gz] file paths
        id_parser
            Header ID extraction strategy
        id_regex
            Optional regex used when ``id_parser == "regex"``

    Returns
    -------
        Ordered list of ``(accession, sequence_length)`` pairs
    """
    records: list[tuple[str, int]] = []

    for fpath in fasta_paths:
        cur_id: str | None = None
        cur_len = 0

        with open_text_read(fpath) as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    if cur_id is not None:
                        records.append((cur_id, cur_len))
                    cur_id = extract_fasta_id(line, parser=id_parser, regex=id_regex)
                    if not cur_id:
                        raise ValueError(
                            f"Failed to extract sequence ID from header: {line}",
                        )
                    if "\t" in cur_id or "\n" in cur_id:
                        raise ValueError(
                            f"Invalid whitespace in sequence ID: {cur_id!r}",
                        )
                    cur_len = 0
                else:
                    cur_len += len(line)

        if cur_id is not None:
            records.append((cur_id, cur_len))

    return records


def _load_metadata_records(
    metadata_path: str | Path,
    id_column: str,
    fmt: str = "auto",
) -> dict[str, dict[str, Any]]:
    """
    Load TSV, CSV, or JSONL metadata rows keyed by ``id_column``.

    Parameters
    ----------
        metadata_path
            Path to metadata file (plain or ``.gz``)
        id_column
            Column or JSON property name containing the sequence accession
        fmt
            Explicit format (``"tsv"``, ``"csv"``, ``"jsonl"``) or ``"auto"``

    Returns
    -------
        Dictionary mapping accession string to raw row dictionary
    """
    p = Path(metadata_path)
    if fmt == "auto":
        name_lower = p.name.lower()
        if (
            name_lower.endswith(".jsonl")
            or name_lower.endswith(".jsonl.gz")
            or name_lower.endswith(".ndjson")
        ):
            fmt = "jsonl"
        elif name_lower.endswith(".csv") or name_lower.endswith(".csv.gz"):
            fmt = "csv"
        else:
            fmt = "tsv"

    records: dict[str, dict[str, Any]] = {}

    with open_text_read(p) as fh:
        if fmt == "jsonl":
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                row = json.loads(line)
                key = str(row.get(id_column, "")).strip()
                if not key:
                    raise ValueError(
                        f"Missing id_column '{id_column}' in JSONL row: {line}",
                    )
                records[key] = row
        else:
            delim = "," if fmt == "csv" else "\t"
            reader = csv.DictReader(fh, delimiter=delim)
            for row in reader:
                key = str(row.get(id_column, "") or "").strip()
                if not key:
                    raise ValueError(
                        f"Missing id_column '{id_column}' in {fmt.upper()} row: {row}",
                    )
                records[key] = dict(row)

    return records


def _parse_bool_flag(val: Any) -> int:
    """Normalize boolean-like metadata values into SQL flag 0 or 1."""
    if val is None or val == "":
        return 0
    if isinstance(val, bool):
        return 1 if val else 0

    s = str(val).strip().lower()
    if s in {"1", "true", "yes", "y", "reviewed", "fragment"}:
        return 1

    return 0


def _parse_int(val: Any, default: int = 0) -> int:
    """Parse integer taxonomy ID with fallback default on missing/invalid input."""
    if val is None or val == "":
        return default

    try:
        return int(val)
    except (TypeError, ValueError):
        return default


def _format_custom_metadata(
    raw_row: dict[str, Any],
    schema: dict[str, Any],
) -> dict[str, Any]:
    """
    Convert a raw custom metadata row to a canonical JSON dict using ``schema``.

    Parameters
    ----------
        raw_row
            Input metadata dictionary for one accession
        schema
            Parsed ``metadata_schema.json`` dictionary

    Returns
    -------
        Formatted metadata dictionary keyed by ``json_key``
    """
    out: dict[str, Any] = {}

    for fdef in schema.get("fields", []):
        src = fdef["source_col"]
        jkey = fdef["json_key"]
        ftype = fdef.get("type", "str")
        is_list = bool(fdef.get("is_list", False))
        list_delim = fdef.get("list_delim", ",")
        escape = bool(fdef.get("xgmml_escape", True))

        val = raw_row.get(src)
        if val is None or val == "" or val == []:
            continue

        if is_list or ftype == "array":
            if isinstance(val, list):
                items = [str(x).strip() for x in val if str(x).strip()]
            else:
                items = [x.strip() for x in str(val).split(list_delim) if x.strip()]
            if not items:
                continue
            if escape:
                items = [xgmml_sanitize(x, strip_brackets=True) for x in items]
            out[jkey] = ",".join(items)
        elif ftype == "int":
            out[jkey] = int(val)
        elif ftype == "float":
            out[jkey] = float(val)
        elif ftype == "bool":
            out[jkey] = 1 if _parse_bool_flag(val) else 0
        else:
            sval = str(val).strip()
            if not sval:
                continue
            if escape:
                sval = xgmml_sanitize(sval, strip_brackets=True)
            out[jkey] = sval

    return out


def ingest_custom_annotations(
    fasta_paths: list[str | Path],
    output_path: str | Path,
    metadata_path: str | Path | None = None,
    metadata_format: str = "auto",
    schema_path: str | Path | None = None,
    base_annotations_path: str | Path | None = None,
    collision_policy: str = "error",
    accession_max_len: int = 64,
    id_parser: str = "first_token",
    id_regex: str | None = None,
    fragment_ids_path: str | Path | None = None,
    out_metadata_schema_path: str | Path | None = None,
    out_dataset_info_path: str | Path | None = None,
    dataset_mode: str = "custom",
    dataset_name: str = "custom",
) -> int:
    """
    Ingest custom FASTA and metadata (with optional base annotations in hybrid mode).

    Parameters
    ----------
        fasta_paths
            Custom FASTA[.gz] input paths
        output_path
            Destination ``annotations.tab`` path
        metadata_path
            Optional TSV, CSV, or JSONL metadata file
        metadata_format
            Metadata format (``"auto"``, ``"tsv"``, ``"csv"``, ``"jsonl"``)
        schema_path
            Optional ``metadata_schema.json`` describing columns and types
        base_annotations_path
            Optional UniProt ``annotations.tab`` merged in hybrid mode
        collision_policy
            Collision policy when base and custom share an accession
            (``"error"``, ``"prefer_custom"``, ``"prefer_uniprot"``)
        accession_max_len
            Maximum permitted accession length across all rows
        id_parser
            Header ID extraction strategy
        id_regex
            Regex pattern when ``id_parser == "regex"``
        fragment_ids_path
            Optional destination ``fragment_ids.list`` path
        out_metadata_schema_path
            Optional destination ``metadata_schema.tab`` path
        out_dataset_info_path
            Optional destination ``dataset_info.tab`` path
        dataset_mode
            Mode label written to ``dataset_info.tab``
        dataset_name
            Dataset name fallback when schema omits ``dataset_name``

    Returns
    -------
        Total number of annotation rows written
    """
    schema: dict[str, Any] = {}
    if schema_path:
        with open_text_read(schema_path) as sfh:
            schema = json.load(sfh)

    id_col = schema.get("id_column", "accession")
    core_cols = schema.get("core_columns", {})
    status_col = core_cols.get("status_col", "swissprot_status")
    frag_col = core_cols.get("is_fragment_col", "is_fragment")
    tax_col = core_cols.get("taxonomy_id_col", "taxonomy_id")

    meta_rows: dict[str, dict[str, Any]] = {}
    if metadata_path:
        meta_rows = _load_metadata_records(
            metadata_path,
            id_column=id_col,
            fmt=metadata_format,
        )

    seqs = _iter_fasta_lengths(fasta_paths, id_parser=id_parser, id_regex=id_regex)

    custom_rows: dict[str, tuple[str, int]] = {}
    ordered_custom_ids: list[str] = []

    for acc, seq_len in seqs:
        if len(acc) > accession_max_len:
            raise ValueError(
                f"Accession '{acc}' length ({len(acc)}) exceeds "
                f"--accession-max-len={accession_max_len}",
            )
        if acc in custom_rows:
            raise ValueError(f"Duplicate accession '{acc}' in custom FASTA input")

        raw = meta_rows.get(acc, {})
        status = _parse_bool_flag(raw.get(status_col))
        is_frag = _parse_bool_flag(raw.get(frag_col))
        tax_id = _parse_int(raw.get(tax_col), default=0)

        if schema.get("fields"):
            meta_json = json_dumps_canonical(_format_custom_metadata(raw, schema))
        elif raw:
            cleaned = {
                k: xgmml_sanitize(str(v), strip_brackets=True)
                if isinstance(v, str)
                else v
                for k, v in raw.items()
                if k not in {id_col, status_col, frag_col, tax_col}
                and v not in {None, ""}
            }
            meta_json = json_dumps_canonical(cleaned)
        else:
            meta_json = "{}"

        line = "\t".join(
            [acc, str(status), str(is_frag), str(seq_len), str(tax_id), meta_json],
        )
        custom_rows[acc] = (line, is_frag)
        ordered_custom_ids.append(acc)

    written = 0

    with contextlib.ExitStack() as stack:
        frag_stream = (
            stack.enter_context(open_text_write(fragment_ids_path))
            if fragment_ids_path
            else None
        )
        out_fh = stack.enter_context(open_text_write(output_path))
        seen_base: set[str] = set()

        # Stream base UniProt annotations first in hybrid mode and resolve any accession collisions
        if base_annotations_path:
            with open_text_read(base_annotations_path) as bfh:
                for raw_line in bfh:
                    line = raw_line.rstrip("\r\n")
                    if not line:
                        continue

                    parts = line.split("\t")
                    acc = parts[0]
                    if len(acc) > accession_max_len:
                        raise ValueError(
                            f"Base accession '{acc}' length ({len(acc)}) exceeds "
                            f"--accession-max-len={accession_max_len}",
                        )

                    if acc in custom_rows:
                        if collision_policy == "error":
                            raise ValueError(
                                f"Accession collision on '{acc}' between base and custom inputs",
                            )
                        if collision_policy == "prefer_custom":
                            cline, cfrag = custom_rows[acc]
                            out_fh.write(cline + "\n")
                            if frag_stream is not None and cfrag:
                                frag_stream.write(acc + "\n")
                            seen_base.add(acc)
                            written += 1
                            continue
                        # prefer_uniprot keeps the base row and skips the custom entry below
                        seen_base.add(acc)

                    out_fh.write(line + "\n")
                    if frag_stream is not None and len(parts) >= 3 and parts[2] == "1":
                        frag_stream.write(acc + "\n")
                    written += 1

        for acc in ordered_custom_ids:
            if acc in seen_base:
                continue

            cline, cfrag = custom_rows[acc]
            out_fh.write(cline + "\n")
            if frag_stream is not None and cfrag:
                frag_stream.write(acc + "\n")
            written += 1

    if out_metadata_schema_path and schema.get("fields"):
        with open_text_write(out_metadata_schema_path) as mfh:
            for fdef in schema["fields"]:
                jkey = fdef["json_key"]
                dname = fdef.get("display_name", jkey)
                ftype = fdef.get("type", "str")
                is_list = (
                    "1"
                    if fdef.get("is_list", False) or ftype == "array"
                    else "0"
                )
                mfh.write(f"{jkey}\t{dname}\t{ftype}\t{is_list}\n")

    if out_dataset_info_path:
        with open_text_write(out_dataset_info_path) as dfh:
            info = [
                ("dataset_mode", dataset_mode),
                ("dataset_name", schema.get("dataset_name", dataset_name)),
                ("accession_max_len", str(accession_max_len)),
                ("build_date", dt.date.today().isoformat()),
            ]
            for k, v in info:
                dfh.write(f"{k}\t{v}\n")

    return written


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and ingest custom/hybrid annotations.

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

    ingest_custom_annotations(
        fasta_paths=args.fasta,
        output_path=args.output,
        metadata_path=args.metadata,
        metadata_format=args.metadata_format,
        schema_path=args.metadata_schema,
        base_annotations_path=args.base_annotations,
        collision_policy=args.collision_policy,
        accession_max_len=args.accession_max_len,
        id_parser=args.id_parser,
        id_regex=args.id_regex,
        fragment_ids_path=args.fragment_ids,
        out_metadata_schema_path=args.out_metadata_schema,
        out_dataset_info_path=args.out_dataset_info,
        dataset_mode=args.dataset_mode,
        dataset_name=args.dataset_name,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
