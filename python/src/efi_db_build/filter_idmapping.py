"""Streaming filter for UniProt idmapping.dat -> idmapping.tab."""

from __future__ import annotations

import argparse
from pathlib import Path

from .io_utils import open_text_read, open_text_write

DEFAULT_ENABLED_TYPES = ("gi", "embl-cds", "embl", "uniparc", "refseq", "pdb")


def filter_idmapping(
    input_path: str | Path,
    output_path: str | Path,
    enabled_types: set[str] | None = None,
) -> int:
    """Filter idmapping.dat[.gz] rows by lowercased foreign_id_type."""
    if enabled_types is None:
        enabled = set(DEFAULT_ENABLED_TYPES)
    else:
        enabled = {t.strip().lower() for t in enabled_types if t.strip()}

    written = 0
    with open_text_read(input_path) as in_fh, open_text_write(output_path) as out_fh:
        for line in in_fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            uniprot_id, other_type, other_id = parts[0], parts[1].lower(), parts[2]
            if other_type in enabled:
                out_fh.write(f"{uniprot_id}\t{other_type}\t{other_id}\n")
                written += 1

    return written


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Filter UniProt idmapping.dat to idmapping.tab")
    parser.add_argument("--input", required=True, help="Input idmapping.dat or idmapping.dat.gz")
    parser.add_argument("--output", required=True, help="Output idmapping.tab path")
    parser.add_argument(
        "--enabled-types",
        default=",".join(DEFAULT_ENABLED_TYPES),
        help="Comma-separated list of enabled foreign_id_type values (case-insensitive)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    types = {t.strip().lower() for t in args.enabled_types.split(",") if t.strip()}
    filter_idmapping(args.input, args.output, enabled_types=types)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
