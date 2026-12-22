"""Round-robin FASTA splitter for optional PDB BLAST preparation."""

from __future__ import annotations

import argparse
import contextlib
import os
import sys
from collections.abc import Iterable
from pathlib import Path

from .io_utils import open_text_read, open_text_write


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for round-robin FASTA splitting on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--source",
        nargs="+",
        required=True,
        help="Input FASTA[.gz] file(s)",
    )
    parser.add_argument(
        "--parts",
        type=int,
        required=True,
        help="Number of output fractions",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory for fracfile-*.fa",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Split FASTA[.gz] into N round-robin fractions",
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

    for src_path in args.source:
        if not os.path.isfile(src_path):
            print(f"Error: input FASTA file not found: {src_path}", file=sys.stderr)
            fail = True

    if args.parts < 1:
        print(f"Error: --parts must be >= 1, got {args.parts}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.source = [os.path.abspath(path) for path in args.source]
    args.outdir = os.path.abspath(args.outdir)

    return args


def split_fasta_round_robin(
    sources: Iterable[str | Path],
    parts: int,
    out_dir: str | Path,
) -> int:
    """
    Split FASTA[.gz] stream(s) round-robin into N ``fracfile-*.fa`` files.

    # LEGACY_FIX: split-fasta-flush-final-record — Legacy splitfasta.pl never
    # flushed the final buffered sequence after EOF, silently dropping the last
    # protein in combined.fasta.

    Parameters
    ----------
        sources
            One or more input FASTA[.gz] file paths
        parts
            Number of round-robin output fraction files (must be >= 1)
        out_dir
            Output directory for ``fracfile-1.fa`` .. ``fracfile-<parts>.fa``

    Returns
    -------
        Total number of FASTA sequences written across all fraction files
    """
    if parts < 1:
        raise ValueError(f"--parts must be >= 1, got {parts}")

    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)
    written_seqs = 0

    with contextlib.ExitStack() as stack:
        handles = [
            stack.enter_context(open_text_write(dest / f"fracfile-{i + 1}.fa"))
            for i in range(parts)
        ]

        idx = 0
        buf: list[str] = []

        def flush_seq() -> None:
            nonlocal idx, written_seqs
            if not buf:
                return
            handles[idx].write("".join(buf))
            buf.clear()
            idx = (idx + 1) % parts
            written_seqs += 1

        for src in sources:
            with open_text_read(src) as in_fh:
                for line in in_fh:
                    if line.startswith(">") and buf:
                        flush_seq()
                    buf.append(line)

        # Flush the trailing sequence so the final record is never silently dropped
        flush_seq()

    return written_seqs


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and split input FASTA files round-robin.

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

    split_fasta_round_robin(
        sources=args.source,
        parts=args.parts,
        out_dir=args.outdir,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
