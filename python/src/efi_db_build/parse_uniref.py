"""Streaming parser for UniRef50/UniRef90 XML[.gz] -> map, list, and FASTA."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from .io_utils import (
    clear_xml_element,
    iterparse_xml,
    open_binary_read,
    open_text_write,
    strip_xml_ns,
)

_ISOFORM_RE = re.compile(r"-\d+$")


def _extract_rep_accession(rep_elem: object) -> str:
    for dbref in rep_elem:  # type: ignore[attr-defined]
        if strip_xml_ns(dbref.tag) != "dbReference":
            continue
        for prop in dbref:
            if strip_xml_ns(prop.tag) == "property" and prop.get("type") == "UniProtKB accession":
                val = prop.get("value", "")
                if val:
                    return val
    return ""


def _extract_rep_sequence(rep_elem: object) -> str:
    for child in rep_elem:  # type: ignore[attr-defined]
        if strip_xml_ns(child.tag) == "sequence":
            text = child.text or ""
            return "".join(text.split())
    return ""


def _extract_member_accessions(entry_elem: object) -> list[str]:
    members: list[str] = []
    for child in entry_elem:  # type: ignore[attr-defined]
        if strip_xml_ns(child.tag) != "member":
            continue
        for dbref in child:
            if strip_xml_ns(dbref.tag) != "dbReference":
                continue
            if dbref.get("type") != "UniProtKB ID":
                continue
            for prop in dbref:
                if strip_xml_ns(prop.tag) == "property" and prop.get("type") == "UniProtKB accession":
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
    """Stream uniref{50,90}.xml[.gz] without chunking via XML iterparse.

    # LEGACY_FIX: streaming-uniref-no-chop — Replaces chop_uniref_xml.pl +
    # XML::LibXML DOM parsing (150 GB RAM, ~836 temp XML chunks) with bounded
    # streaming iterparse.
    """
    entries_written = 0
    seq_fh = open_text_write(out_seq_path) if out_seq_path else None
    seq_stream = seq_fh.__enter__() if seq_fh is not None else None

    try:
        with (
            open_text_write(out_list_path) as list_fh,
            open_text_write(out_map_path) as map_fh,
            open_binary_read(xml_path) as bin_fh,
        ):
            for _event, elem in iterparse_xml(bin_fh, events=("end",)):
                if strip_xml_ns(elem.tag) != "entry":
                    continue

                rep_elem = None
                for child in elem:
                    if strip_xml_ns(child.tag) == "representativeMember":
                        rep_elem = child
                        break

                if rep_elem is None:
                    clear_xml_element(elem)
                    continue

                rep_acc = _extract_rep_accession(rep_elem)
                if not rep_acc:
                    clear_xml_element(elem)
                    continue

                if strip_rep_isoform:
                    rep_acc = _ISOFORM_RE.sub("", rep_acc)

                seq_text = ""
                if seq_stream is not None:
                    seq_text = _extract_rep_sequence(rep_elem)
                    if not seq_text:
                        clear_xml_element(elem)
                        continue

                for m_acc in _extract_member_accessions(elem):
                    map_fh.write(f"{rep_acc}\t{m_acc}\n")
                map_fh.write(f"{rep_acc}\t{rep_acc}\n")

                if seq_stream is not None:
                    seq_stream.write(f">{rep_acc}\n{seq_text}\n")

                list_fh.write(f"{rep_acc}\n")
                entries_written += 1
                clear_xml_element(elem)
    finally:
        if seq_fh is not None:
            seq_fh.__exit__(None, None, None)

    return entries_written


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Stream UniRef XML[.gz] into map, list, and FASTA")
    parser.add_argument("--input", required=True, help="Input uniref50.xml[.gz] or uniref90.xml[.gz]")
    parser.add_argument("--out-list", required=True, help="Output representative accession list")
    parser.add_argument("--out-map", required=True, help="Output 2-col (rep, member) TSV")
    parser.add_argument("--out-seq", help="Optional output FASTA[.gz] of representative sequences")
    parser.add_argument(
        "--keep-rep-isoform",
        action="store_true",
        help="Do not strip '-N' isoform suffix from representative accession",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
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
