"""Remove sequences or rows matching an exclusion ID list from FASTA or TSV files."""

from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Iterable
from pathlib import Path

from .io_utils import extract_fasta_id, open_text_read, open_text_write


FASTA_EXTENSIONS = (".fasta", ".fa", ".faa")


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for FASTA/TSV exclusion filtering on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with filter options
    """
    parser.add_argument(
        "--id-list",
        required=True,
        help="File of IDs to exclude (one per line)",
    )
    parser.add_argument(
        "--in",
        dest="in_files",
        nargs="+",
        required=True,
        help="Input FASTA or TSV file(s)",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output file path",
    )
    parser.add_argument(
        "--mode",
        choices=["auto", "fasta", "tab"],
        default="auto",
        help="Input format mode (auto detects FASTA extensions vs TSV)",
    )
    parser.add_argument(
        "--search-col",
        type=int,
        default=0,
        help="0-based column index for TSV mode",
    )
    parser.add_argument(
        "--id-parser",
        choices=["uniprot", "first_token", "regex"],
        default="uniprot",
        help="Strategy used to extract sequence IDs from FASTA headers",
    )
    parser.add_argument(
        "--id-regex",
        help="Regex with capture group when --id-parser=regex",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Filter FASTA[.gz] or TSV by exclusion ID list",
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

    # Validate all inputs before exiting so every configuration issue is reported at once
    if not args.id_list or not os.path.isfile(args.id_list):
        print(f"Error: exclusion ID list file not found: {args.id_list}", file=sys.stderr)
        fail = True

    for in_file in args.in_files:
        if not os.path.isfile(in_file):
            print(f"Error: input file not found: {in_file}", file=sys.stderr)
            fail = True

    if args.search_col < 0:
        print(
            f"Error: --search-col must be non-negative, got {args.search_col}",
            file=sys.stderr,
        )
        fail = True

    if args.id_parser == "regex" and not args.id_regex:
        print("Error: --id-regex is required when --id-parser=regex", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    # Normalize paths so downstream streaming and logs operate on canonical locations
    args.id_list = os.path.abspath(args.id_list)
    args.in_files = [os.path.abspath(path) for path in args.in_files]
    args.out = os.path.abspath(args.out)

    return args


def load_id_set(path: str | Path) -> set[str]:
    """
    Load non-empty exclusion IDs (one per line) into a lookup set.

    Parameters
    ----------
        path
            Path to the text or gzipped file containing IDs to exclude

    Returns
    -------
        Set of stripped non-empty ID strings
    """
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
    """
    Stream one or more FASTA[.gz] files and drop sequences in exclude_ids.

    Parameters
    ----------
        in_paths
            Input FASTA file paths (plain text or gzipped)
        out_path
            Destination path for filtered FASTA output
        exclude_ids
            Set of sequence IDs whose records should be omitted
        id_parser
            Header ID extraction strategy ("uniprot", "first_token", or "regex")
        id_regex
            Regular expression with a capture group when id_parser is "regex"

    Returns
    -------
        Number of retained FASTA records
        Number of excluded FASTA records
    """
    kept = 0
    removed = 0

    with open_text_write(out_path) as out_fh:
        for in_path in in_paths:
            # Default to writing until an excluded header switches off the active record
            write_seq = True

            with open_text_read(in_path) as in_fh:
                for line in in_fh:
                    if line.startswith(">"):
                        seq_id = extract_fasta_id(
                            line,
                            parser=id_parser,
                            regex=id_regex,
                        )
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
    """
    Stream one or more TSV[.gz] files and drop rows matching exclude_ids.

    Parameters
    ----------
        in_paths
            Input TSV file paths (plain text or gzipped)
        out_path
            Destination path for filtered TSV output
        exclude_ids
            Set of column values whose rows should be omitted
        col_idx
            0-based column index to match against exclude_ids

    Returns
    -------
        Number of retained TSV rows
        Number of excluded TSV rows
    """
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


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and stream-filter FASTA or TSV inputs.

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

    exclude_ids = load_id_set(args.id_list)

    # Detect input format from the first filename when --mode auto is selected
    mode = args.mode
    if mode == "auto":
        first_name = Path(args.in_files[0]).name.lower()
        mode = "fasta" if any(ext in first_name for ext in FASTA_EXTENSIONS) else "tab"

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
