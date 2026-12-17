"""Round-robin FASTA splitter for optional PDB BLAST preparation."""

from __future__ import annotations

import argparse
import contextlib
from pathlib import Path
from typing import Iterable

from .io_utils import open_text_read, open_text_write


def split_fasta_round_robin(
    sources: Iterable[str | Path],
    parts: int,
    out_dir: str | Path,
) -> int:
    """Split FASTA[.gz] stream(s) round-robin into N fracfile-*.fa files.

    # LEGACY_FIX: split-fasta-flush-final-record — Legacy splitfasta.pl never
    # flushed the final buffered sequence after EOF, silently dropping the last
    # protein in combined.fasta.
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

        flush_seq()

    return written_seqs


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Split FASTA[.gz] into N round-robin fractions")
    parser.add_argument("--source", nargs="+", required=True, help="Input FASTA[.gz] file(s)")
    parser.add_argument("--parts", type=int, required=True, help="Number of output fractions")
    parser.add_argument("--outdir", required=True, help="Output directory for fracfile-*.fa")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    split_fasta_round_robin(sources=args.source, parts=args.parts, out_dir=args.outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
