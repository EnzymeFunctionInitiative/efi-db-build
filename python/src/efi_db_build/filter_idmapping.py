"""Streaming filter for UniProt idmapping.dat -> idmapping.tab."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from .io_utils import open_text_read, open_text_write

DEFAULT_ENABLED_TYPES = ("gi", "embl-cds", "embl", "uniparc", "refseq", "pdb")


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for idmapping filtering on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--input",
        required=True,
        help="Input idmapping.dat or idmapping.dat.gz",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output idmapping.tab path",
    )
    parser.add_argument(
        "--enabled-types",
        default=",".join(DEFAULT_ENABLED_TYPES),
        help="Comma-separated list of enabled foreign_id_type values (case-insensitive)",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Filter UniProt idmapping.dat to idmapping.tab",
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

    if not args.input or not os.path.isfile(args.input):
        print(f"Error: input idmapping file not found: {args.input}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.input = os.path.abspath(args.input)
    args.output = os.path.abspath(args.output)

    return args


def filter_idmapping(
    input_path: str | Path,
    output_path: str | Path,
    enabled_types: set[str] | None = None,
) -> int:
    """
    Filter ``idmapping.dat[.gz]`` rows by lowercased ``foreign_id_type``.

    Parameters
    ----------
        input_path
            Input ``idmapping.dat`` or ``idmapping.dat.gz`` path
        output_path
            Destination ``idmapping.tab`` path
        enabled_types
            Optional set of allowed foreign ID type names (defaults to ``DEFAULT_ENABLED_TYPES``)

    Returns
    -------
        Number of filtered mapping rows written
    """
    if enabled_types is None:
        enabled = set(DEFAULT_ENABLED_TYPES)
    else:
        enabled = {t.strip().lower() for t in enabled_types if t.strip()}

    written = 0

    with open_text_read(input_path) as in_fh, open_text_write(output_path) as out_fh:
        for raw in in_fh:
            line = raw.rstrip("\r\n")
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


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and stream-filter ``idmapping.dat``.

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

    types = {t.strip().lower() for t in args.enabled_types.split(",") if t.strip()}
    filter_idmapping(args.input, args.output, enabled_types=types)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
