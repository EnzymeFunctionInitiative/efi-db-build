"""External sort + streaming outer merge-join for uniref50.tab + uniref90.tab -> uniref.tab."""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

from .io_utils import open_text_read, open_text_write


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for UniRef table merging on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--ur50",
        required=True,
        help="Input uniref50.tab",
    )
    parser.add_argument(
        "--ur90",
        required=True,
        help="Input uniref90.tab",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output uniref.tab",
    )
    parser.add_argument(
        "--tmpdir",
        help="Scratch directory for external sort",
    )
    parser.add_argument(
        "--sort-mem",
        default="2G",
        help="Buffer size passed to sort -S",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Merge uniref50.tab and uniref90.tab into uniref.tab",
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

    if not args.ur50 or not os.path.isfile(args.ur50):
        print(f"Error: UniRef50 map file not found: {args.ur50}", file=sys.stderr)
        fail = True

    if not args.ur90 or not os.path.isfile(args.ur90):
        print(f"Error: UniRef90 map file not found: {args.ur90}", file=sys.stderr)
        fail = True

    if args.tmpdir is not None and not os.path.isdir(args.tmpdir):
        print(f"Error: scratch directory not found: {args.tmpdir}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.ur50 = os.path.abspath(args.ur50)
    args.ur90 = os.path.abspath(args.ur90)
    args.output = os.path.abspath(args.output)
    if args.tmpdir is not None:
        args.tmpdir = os.path.abspath(args.tmpdir)

    return args


def _sort_map_by_member(
    in_path: str | Path,
    sorted_path: str | Path,
    tmpdir: str | Path,
    sort_mem: str = "2G",
) -> None:
    """
    Sort a 2-column ``(rep, member)`` map stably by member accession (column 2).

    Parameters
    ----------
        in_path
            Input ``uniref{50,90}.tab`` file path (plain or ``.gz``)
        sorted_path
            Destination sorted TSV path
        tmpdir
            Scratch directory passed to ``sort -T``
        sort_mem
            Buffer size passed to ``sort -S``
    """
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    env["TMPDIR"] = str(tmpdir)

    # Preserve input order (-s) so _iter_dedup_sorted_pairs keeps the last-seen rep per member
    cmd = [
        "sort",
        "-t",
        "\t",
        "-k2,2",
        "-s",
        "-S",
        sort_mem,
        "-T",
        str(tmpdir),
        "-o",
        str(sorted_path),
    ]

    if str(in_path).lower().endswith(".gz"):
        with open_text_read(in_path) as in_fh:
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, env=env, text=True)
            assert proc.stdin is not None
            for line in in_fh:
                proc.stdin.write(line)
            proc.stdin.close()
            ret = proc.wait()
            if ret != 0:
                raise RuntimeError(f"sort failed with exit code {ret}")
    else:
        subprocess.run([*cmd, str(in_path)], env=env, check=True)


def _iter_dedup_sorted_pairs(path: str | Path) -> Iterator[tuple[str, str]]:
    """
    Yield ``(member, rep)`` pairs from a sorted map, keeping last rep on duplicates.

    Parameters
    ----------
        path
            Sorted 2-column ``(rep, member)`` TSV path

    Returns
    -------
        Iterator of deduplicated ``(member, rep)`` pairs ordered by ``member``
    """
    cur_member: str | None = None
    cur_rep = ""

    with open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 2:
                continue

            rep, member = parts[0], parts[1]
            if not member:
                continue

            if cur_member is not None and member != cur_member:
                yield (cur_member, cur_rep)
            cur_member = member
            cur_rep = rep

    if cur_member is not None:
        yield (cur_member, cur_rep)


def merge_uniref_tables(
    ur50_path: str | Path,
    ur90_path: str | Path,
    output_path: str | Path,
    tmpdir: str | Path | None = None,
    sort_mem: str = "2G",
) -> int:
    """
    Perform bounded-memory outer join of UniRef50 and UniRef90 maps sorted by accession.

    # LEGACY_FIX: external-sort-merge-uniref — Replaces merge_uniref_tables.pl
    # loading >6 GB of maps into a single Perl hash (150 GB RAM) with external
    # LC_ALL=C sort + streaming 2-way merge join.

    Parameters
    ----------
        ur50_path
            Input ``uniref50.tab`` path
        ur90_path
            Input ``uniref90.tab`` path
        output_path
            Output merged 3-column ``uniref.tab`` path
        tmpdir
            Optional scratch directory for external sort intermediates
        sort_mem
            Memory buffer size passed to ``sort -S``

    Returns
    -------
        Number of merged accession rows written
    """
    written = 0

    with tempfile.TemporaryDirectory(dir=tmpdir) as td:
        td_path = Path(td)
        s50 = td_path / "ur50.sorted.tsv"
        s90 = td_path / "ur90.sorted.tsv"

        # Sort both member maps externally by accession so the merge-join uses O(1) RAM
        _sort_map_by_member(ur50_path, s50, td_path, sort_mem=sort_mem)
        _sort_map_by_member(ur90_path, s90, td_path, sort_mem=sort_mem)

        it50 = _iter_dedup_sorted_pairs(s50)
        it90 = _iter_dedup_sorted_pairs(s90)
        item50 = next(it50, None)
        item90 = next(it90, None)

        with open_text_write(output_path) as out_fh:
            while item50 is not None or item90 is not None:
                if item90 is None or (item50 is not None and item50[0] < item90[0]):
                    acc, r50 = item50  # type: ignore[misc]
                    out_fh.write(f"{acc}\t{r50}\t\n")
                    item50 = next(it50, None)
                elif item50 is None or item90[0] < item50[0]:
                    acc, r90 = item90
                    out_fh.write(f"{acc}\t\t{r90}\n")
                    item90 = next(it90, None)
                else:
                    acc, r50 = item50
                    _, r90 = item90
                    out_fh.write(f"{acc}\t{r50}\t{r90}\n")
                    item50 = next(it50, None)
                    item90 = next(it90, None)
                written += 1

    return written


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and merge UniRef50/UniRef90 member maps.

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

    merge_uniref_tables(
        ur50_path=args.ur50,
        ur90_path=args.ur90,
        output_path=args.output,
        tmpdir=args.tmpdir,
        sort_mem=args.sort_mem,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
