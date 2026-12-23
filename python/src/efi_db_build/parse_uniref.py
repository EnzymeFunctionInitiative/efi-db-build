"""Streaming parser for UniRef50/UniRef90 XML[.gz] -> map, list, and FASTA."""

from __future__ import annotations

import argparse
import contextlib
import os
import re
import sys
from pathlib import Path
from typing import Any

from .io_utils import (
    clear_xml_element,
    iterparse_xml,
    open_binary_read,
    open_text_write,
    strip_xml_ns,
)

_ISOFORM_RE = re.compile(r"-\d+$")


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for UniRef XML parsing on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--input",
        required=True,
        help="Input uniref50.xml[.gz] or uniref90.xml[.gz]",
    )
    parser.add_argument(
        "--out-list",
        required=True,
        help="Output representative accession list",
    )
    parser.add_argument(
        "--out-map",
        required=True,
        help="Output 2-col (rep, member) TSV",
    )
    parser.add_argument(
        "--out-seq",
        help="Optional output FASTA[.gz] of representative sequences",
    )
    parser.add_argument(
        "--keep-rep-isoform",
        action="store_true",
        help="Do not strip '-N' isoform suffix from representative accession",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Stream UniRef XML[.gz] into map, list, and FASTA",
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
        print(f"Error: input UniRef XML file not found: {args.input}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.input = os.path.abspath(args.input)
    args.out_list = os.path.abspath(args.out_list)
    args.out_map = os.path.abspath(args.out_map)
    if args.out_seq is not None:
        args.out_seq = os.path.abspath(args.out_seq)

    return args


def _extract_rep_accession(rep_elem: Any) -> str:
    """Extract UniProtKB accession from a UniRef ``representativeMember`` element."""
    for dbref in rep_elem:
        if strip_xml_ns(dbref.tag) != "dbReference":
            continue
        for prop in dbref:
            if (
                strip_xml_ns(prop.tag) == "property"
                and prop.get("type") == "UniProtKB accession"
            ):
                val = prop.get("value", "")
                if val:
                    return val

    return ""


def _extract_rep_sequence(rep_elem: Any) -> str:
    """Extract whitespace-stripped representative amino acid sequence."""
    for child in rep_elem:
        if strip_xml_ns(child.tag) == "sequence":
            text = child.text or ""
            return "".join(text.split())

    return ""


def _extract_member_accessions(entry_elem: Any) -> list[str]:
    """Extract non-empty UniProtKB accession strings from ``<member>`` children."""
    members: list[str] = []

    for child in entry_elem:
        if strip_xml_ns(child.tag) != "member":
            continue

        for dbref in child:
            if strip_xml_ns(dbref.tag) != "dbReference":
                continue
            if dbref.get("type") != "UniProtKB ID":
                continue

            for prop in dbref:
                if (
                    strip_xml_ns(prop.tag) == "property"
                    and prop.get("type") == "UniProtKB accession"
                ):
                    acc = prop.get("value", "").strip()
                    # # LEGACY_FIX: guard-empty-member-accession — Skip members
                    # lacking UniProtKB accession rather than writing malformed '\t' row.
                    if acc:
                        members.append(acc)
                    break
            break

    return members


def parse_uniref_xml(
    xml_path: str | Path,
    out_list_path: str | Path,
    out_map_path: str | Path,
    out_seq_path: str | Path | None = None,
    strip_rep_isoform: bool = True,
) -> int:
    """
    Stream ``uniref{50,90}.xml[.gz]`` without chunking via XML iterparse.

    # LEGACY_FIX: streaming-uniref-no-chop — Replaces chop_uniref_xml.pl +
    # XML::LibXML DOM parsing (150 GB RAM, ~836 temp XML chunks) with bounded
    # streaming iterparse.

    Parameters
    ----------
        xml_path
            Input ``uniref50.xml[.gz]`` or ``uniref90.xml[.gz]`` path
        out_list_path
            Destination file listing representative accessions
        out_map_path
            Destination 2-column ``(rep, member)`` TSV path
        out_seq_path
            Optional destination FASTA path for representative sequences
        strip_rep_isoform
            When True, strip trailing ``-N`` isoform suffixes from representative accessions

    Returns
    -------
        Total number of UniRef cluster entries written
    """
    entries_written = 0

    with contextlib.ExitStack() as stack:
        seq_stream = (
            stack.enter_context(open_text_write(out_seq_path))
            if out_seq_path
            else None
        )
        list_fh = stack.enter_context(open_text_write(out_list_path))
        map_fh = stack.enter_context(open_text_write(out_map_path))
        bin_fh = stack.enter_context(open_binary_read(xml_path))

        root = None

        for event, elem in iterparse_xml(bin_fh, events=("start", "end")):
            if event == "start":
                if root is None:
                    root = elem
                continue

            if strip_xml_ns(elem.tag) != "entry":
                continue

            rep_elem = None
            for child in elem:
                if strip_xml_ns(child.tag) == "representativeMember":
                    rep_elem = child
                    break

            if rep_elem is None:
                clear_xml_element(elem, root=root)
                continue

            rep_acc = _extract_rep_accession(rep_elem)
            if not rep_acc:
                clear_xml_element(elem, root=root)
                continue

            if strip_rep_isoform:
                rep_acc = _ISOFORM_RE.sub("", rep_acc)

            seq_text = ""
            if seq_stream is not None:
                seq_text = _extract_rep_sequence(rep_elem)
                if not seq_text:
                    clear_xml_element(elem, root=root)
                    continue

            for m_acc in _extract_member_accessions(elem):
                map_fh.write(f"{rep_acc}\t{m_acc}\n")
            map_fh.write(f"{rep_acc}\t{rep_acc}\n")

            if seq_stream is not None:
                seq_stream.write(f">{rep_acc}\n{seq_text}\n")

            list_fh.write(f"{rep_acc}\n")
            entries_written += 1
            clear_xml_element(elem, root=root)

    return entries_written


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and stream UniRef XML into map, list, and FASTA outputs.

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

    parse_uniref_xml(
        xml_path=args.input,
        out_list_path=args.out_list,
        out_map_path=args.out_map,
        out_seq_path=args.out_seq,
        strip_rep_isoform=not args.keep_rep_isoform,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
