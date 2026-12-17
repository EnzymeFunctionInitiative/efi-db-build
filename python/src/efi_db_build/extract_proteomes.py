"""Extract UniProt proteome membership -> proteomes.tab.

Output is a 2-column TSV ``proteome_id<TAB>uniprot_id`` (no header), one row
per (proteome, primary accession) pair, matching the ``proteome`` SQL table
(``schemas/efi_tables.json``) and the legacy one-off ``proteomes.tab``.

Source: the ``DR   Proteomes; UPxxxxxxxxx; <component>.`` cross-reference
lines in UniProtKB ``.dat[.gz]`` flat files (Swiss-Prot and TrEMBL). An entry
may belong to several proteomes; each one becomes a row. Duplicate proteome
IDs within one entry (e.g. one per chromosome/segment component) are
collapsed while preserving first-seen order.

Inside the full pipeline this extraction happens in the same single pass as
annotations.tab (``parse_annotations --proteome``). This module provides the
same logic as a lightweight standalone tool (it only inspects ``AC``/``DR``
lines), e.g. to (re)generate ``proteomes.tab`` for a legacy builddb.pl build.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable, TextIO

from .io_utils import open_text_read, open_text_write

_DR_PROTEOMES_PREFIX = "DR   Proteomes;"


def parse_proteome_dr(line: str) -> str:
    """Return the proteome ID from a ``DR   Proteomes; UP...; ...`` line ('' if malformed)."""
    rest = line[len(_DR_PROTEOMES_PREFIX):]
    pid = rest.split(";", 1)[0].strip().rstrip(".")
    return pid


def write_proteome_rows(out: TextIO, accession: str, proteome_ids: Iterable[str]) -> int:
    """Write deduplicated ``proteome_id<TAB>accession`` rows; return rows written."""
    seen: set[str] = set()
    n = 0
    for pid in proteome_ids:
        if not pid or pid in seen:
            continue
        seen.add(pid)
        out.write(f"{pid}\t{accession}\n")
        n += 1
    return n


def extract_proteomes(dat_paths: Iterable[str | Path], output_path: str | Path) -> int:
    """Stream UniProt .dat[.gz] files and write proteomes.tab. Returns rows written."""
    rows = 0
    with open_text_write(output_path) as out:
        for dat_path in dat_paths:
            with open_text_read(dat_path) as fh:
                accession = ""
                proteomes: list[str] = []
                for line in fh:
                    c0 = line[:2]
                    if c0 == "AC":
                        # Primary accession = first token of the first AC line.
                        if not accession:
                            first = line[5:].split(";", 1)[0].strip()
                            accession = first
                    elif c0 == "DR":
                        if line.startswith(_DR_PROTEOMES_PREFIX):
                            proteomes.append(parse_proteome_dr(line))
                    elif c0 == "//":
                        if accession and proteomes:
                            rows += write_proteome_rows(out, accession, proteomes)
                        accession = ""
                        proteomes = []
                # Tolerate a truncated final record without a terminating '//'.
                if accession and proteomes:
                    rows += write_proteome_rows(out, accession, proteomes)
    return rows


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Extract proteome membership (DR Proteomes lines) from UniProt .dat[.gz] into proteomes.tab"
    )
    parser.add_argument(
        "--dat",
        nargs="+",
        required=True,
        help="One or more UniProt .dat or .dat.gz files (e.g. uniprot_sprot.dat uniprot_trembl.dat)",
    )
    parser.add_argument("--output", required=True, help="Output proteomes.tab path (.gz suffix compresses)")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    extract_proteomes(args.dat, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
