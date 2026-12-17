"""Remove sequences or rows matching an exclusion ID list from FASTA or TSV files."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

from .io_utils import extract_fasta_id, open_text_read, open_text_write


def load_id_set(path: str | Path) -> set[str]:
    ids: set[str] = set()
    with open_text_read(path) as fh:
        for raw in fh:
            val = raw.strip()
            if val:
                ids.add(val)
    return ids


def filter_fasta_by_ids(
    in_paths: Iterable[str | Path],
    out_path: str | Path,
    exclude_ids: set[str],
    id_parser: str = "uniprot",
    id_regex: str | None = None,
) -> tuple[int, int]:
    """Stream one or more FASTA[.gz] files and drop sequences in exclude_ids.

    Returns (kept_count, removed_count).
    """
    kept = 0
    removed = 0
    with open_text_write(out_path) as out_fh:
        for in_path in in_paths:
            write_seq = True
            with open_text_read(in_path) as in_fh:
                for line in in_fh:
                    if line.startswith(">"):
                        seq_id = extract_fasta_id(line, parser=id_parser, regex=id_regex)
                        if seq_id in exclude_ids:
                            write_seq = False
                            removed += 1
                        else:
                            write_seq = True
                            kept += 1
                    if write_seq:
                        out_fh.write(line)
    return kept, removed


def filter_tab_by_ids(
    in_paths: Iterable[str | Path],
    out_path: str | Path,
    exclude_ids: set[str],
    col_idx: int = 0,
) -> tuple[int, int]:
    kept = 0
    removed = 0
    with open_text_write(out_path) as out_fh:
        for in_path in in_paths:
            with open_text_read(in_path) as in_fh:
                for line in in_fh:
                    parts = line.rstrip("\r\n").split("\t")
                    if col_idx < len(parts) and parts[col_idx] in exclude_ids:
                        removed += 1
                    else:
                        out_fh.write(line)
                        kept += 1
    return kept, removed


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Filter FASTA[.gz] or TSV by exclusion ID list")
    parser.add_argument("--id-list", required=True, help="File of IDs to exclude (one per line)")
    parser.add_argument("--in", dest="in_files", nargs="+", required=True, help="Input FASTA or TSV file(s)")
    parser.add_argument("--out", required=True, help="Output file path")
    parser.add_argument("--mode", choices=["auto", "fasta", "tab"], default="auto")
    parser.add_argument("--search-col", type=int, default=0, help="0-based column index for TSV mode")
    parser.add_argument("--id-parser", choices=["uniprot", "first_token", "regex"], default="uniprot")
    parser.add_argument("--id-regex", help="Regex with capture group when --id-parser=regex")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    exclude_ids = load_id_set(args.id_list)
    mode = args.mode
    if mode == "auto":
        first_name = Path(args.in_files[0]).name.lower()
        mode = "fasta" if any(ext in first_name for ext in (".fasta", ".fa", ".faa")) else "tab"

    if mode == "fasta":
        filter_fasta_by_ids(
            in_paths=args.in_files,
            out_path=args.out,
            exclude_ids=exclude_ids,
            id_parser=args.id_parser,
            id_regex=args.id_regex,
        )
    else:
        filter_tab_by_ids(
            in_paths=args.in_files,
            out_path=args.out,
            exclude_ids=exclude_ids,
            col_idx=args.search_col,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
