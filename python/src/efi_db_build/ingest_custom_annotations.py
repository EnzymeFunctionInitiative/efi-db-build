"""Ingest custom or hybrid FASTA + metadata (TSV/CSV/JSONL) into annotations.tab."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
from pathlib import Path
from typing import Any, Iterable

from .io_utils import (
    extract_fasta_id,
    json_dumps_canonical,
    open_text_read,
    open_text_write,
    xgmml_sanitize,
)


def _iter_fasta_lengths(
    fasta_paths: Iterable[str | Path],
    id_parser: str,
    id_regex: str | None,
) -> list[tuple[str, int]]:
    """Stream FASTA file(s) and return ordered (accession, seq_len) pairs."""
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
                        raise ValueError(f"Failed to extract sequence ID from header: {line}")
                    if "\t" in cur_id or "\n" in cur_id:
                        raise ValueError(f"Invalid whitespace in sequence ID: {cur_id!r}")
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
    """Load TSV, CSV, or JSONL metadata keyed by id_column."""
    p = Path(metadata_path)
    if fmt == "auto":
        name_lower = p.name.lower()
        if name_lower.endswith(".jsonl") or name_lower.endswith(".jsonl.gz") or name_lower.endswith(".ndjson"):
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
                    raise ValueError(f"Missing id_column '{id_column}' in JSONL row: {line}")
                records[key] = row
        else:
            delim = "," if fmt == "csv" else "\t"
            reader = csv.DictReader(fh, delimiter=delim)
            for row in reader:
                key = str(row.get(id_column, "") or "").strip()
                if not key:
                    raise ValueError(f"Missing id_column '{id_column}' in {fmt.upper()} row: {row}")
                records[key] = dict(row)
    return records


def _parse_bool_flag(val: Any) -> int:
    if val is None or val == "":
        return 0
    if isinstance(val, bool):
        return 1 if val else 0
    s = str(val).strip().lower()
    if s in {"1", "true", "yes", "y", "reviewed", "fragment"}:
        return 1
    return 0


def _parse_int(val: Any, default: int = 0) -> int:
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
    """Convert raw metadata row to canonical JSON dict according to schema."""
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
    """Ingest custom FASTA + metadata (and optional base annotations in hybrid mode)."""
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
        meta_rows = _load_metadata_records(metadata_path, id_column=id_col, fmt=metadata_format)

    seqs = _iter_fasta_lengths(fasta_paths, id_parser=id_parser, id_regex=id_regex)

    custom_rows: dict[str, tuple[str, int]] = {}
    ordered_custom_ids: list[str] = []
    for acc, seq_len in seqs:
        if len(acc) > accession_max_len:
            raise ValueError(
                f"Accession '{acc}' length ({len(acc)}) exceeds --accession-max-len={accession_max_len}"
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
                k: xgmml_sanitize(str(v), strip_brackets=True) if isinstance(v, str) else v
                for k, v in raw.items()
                if k not in {id_col, status_col, frag_col, tax_col} and v not in {None, ""}
            }
            meta_json = json_dumps_canonical(cleaned)
        else:
            meta_json = "{}"

        line = "\t".join([acc, str(status), str(is_frag), str(seq_len), str(tax_id), meta_json])
        custom_rows[acc] = (line, is_frag)
        ordered_custom_ids.append(acc)

    written = 0
    frag_fh = open_text_write(fragment_ids_path) if fragment_ids_path else None
    frag_stream = frag_fh.__enter__() if frag_fh is not None else None
    try:
        with open_text_write(output_path) as out_fh:
            seen_base: set[str] = set()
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
                                f"Base accession '{acc}' length ({len(acc)}) exceeds --accession-max-len={accession_max_len}"
                            )
                        if acc in custom_rows:
                            if collision_policy == "error":
                                raise ValueError(
                                    f"Accession collision on '{acc}' between base and custom inputs"
                                )
                            if collision_policy == "prefer_custom":
                                cline, cfrag = custom_rows[acc]
                                out_fh.write(cline + "\n")
                                if frag_stream is not None and cfrag:
                                    frag_stream.write(acc + "\n")
                                seen_base.add(acc)
                                written += 1
                                continue
                            # prefer_uniprot: keep base line, skip custom below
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
    finally:
        if frag_fh is not None:
            frag_fh.__exit__(None, None, None)

    if out_metadata_schema_path and schema.get("fields"):
        with open_text_write(out_metadata_schema_path) as mfh:
            for fdef in schema["fields"]:
                jkey = fdef["json_key"]
                dname = fdef.get("display_name", jkey)
                ftype = fdef.get("type", "str")
                is_list = "1" if fdef.get("is_list", False) or ftype == "array" else "0"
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


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Ingest custom/hybrid FASTA + metadata into annotations.tab")
    parser.add_argument("--fasta", nargs="+", required=True, help="One or more FASTA[.gz] files")
    parser.add_argument("--output", required=True, help="Output annotations.tab path")
    parser.add_argument("--metadata", help="Optional TSV/CSV/JSONL metadata file")
    parser.add_argument("--metadata-format", choices=["auto", "tsv", "csv", "jsonl"], default="auto")
    parser.add_argument("--metadata-schema", help="Optional metadata_schema.json path")
    parser.add_argument("--base-annotations", help="Optional existing annotations.tab for hybrid mode")
    parser.add_argument(
        "--collision-policy",
        choices=["error", "prefer_custom", "prefer_uniprot"],
        default="error",
    )
    parser.add_argument("--accession-max-len", type=int, default=64)
    parser.add_argument("--id-parser", choices=["uniprot", "first_token", "regex"], default="first_token")
    parser.add_argument("--id-regex", help="Regex with capture group when --id-parser=regex")
    parser.add_argument("--fragment-ids", help="Optional output fragment_ids.list")
    parser.add_argument("--out-metadata-schema", help="Optional output metadata_schema.tab")
    parser.add_argument("--out-dataset-info", help="Optional output dataset_info.tab")
    parser.add_argument("--dataset-mode", default="custom")
    parser.add_argument("--dataset-name", default="custom")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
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
