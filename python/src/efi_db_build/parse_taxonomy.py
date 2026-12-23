"""Streaming parser for ENA/NCBI taxonomy.xml -> taxonomy.tab."""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path

from .io_utils import (
    clear_xml_element,
    iterparse_xml,
    open_binary_read,
    open_text_write,
    strip_xml_ns,
)

_LINEAGE_RANKS = frozenset(
    {
        "domain",
        "superkingdom",
        "acellular root",
        "kingdom",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
    },
)


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for taxonomy XML parsing on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--input",
        required=True,
        help="Input taxonomy.xml or taxonomy.xml.gz",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output taxonomy.tab path",
    )
    parser.add_argument(
        "--include-root",
        action="store_true",
        help="Include nodes with empty <lineage> (legacy excluded when -verbose was set)",
    )
    parser.add_argument(
        "--no-sort",
        action="store_true",
        help="Do not sort output by taxId",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Parse taxonomy.xml into taxonomy.tab",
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
        print(f"Error: input taxonomy XML file not found: {args.input}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.input = os.path.abspath(args.input)
    args.output = os.path.abspath(args.output)

    return args


@dataclass(slots=True)
class TaxonNode:
    """Parsed metadata and rank lineage for a single NCBI/ENA taxon node."""

    rank: str = ""
    name: str = ""
    division: str = ""
    lineage: dict[str, str] = field(default_factory=dict)


def get_descendent_rank(rank: str) -> str:
    """
    Infer child rank from parent rank when a child lacks an explicit rank attribute.

    # LEGACY_FIX: undefined-rank-guard — Legacy Perl passed undef $rank into
    # string comparisons emitting millions of warnings to stderr.

    Parameters
    ----------
        rank
            Parent taxon rank name

    Returns
    -------
        Inferred child rank string, or empty string when parent rank is empty
    """
    if not rank:
        return ""

    mapping = {
        "genus": "species",
        "family": "genus",
        "order": "family",
        "class": "order",
        "phylum": "class",
        "kingdom": "phylum",
        "domain": "kingdom",
        "superkingdom": "kingdom",
    }

    return mapping.get(rank, rank)


def format_taxonomy_row(tax_id: str, node: TaxonNode) -> list[str]:
    """
    Format one 9-column ``taxonomy.tab`` row for a taxon node.

    Parameters
    ----------
        tax_id
            NCBI/ENA numeric taxonomy identifier string
        node
            Populated ``TaxonNode`` containing lineage ranks and scientific name

    Returns
    -------
        List of 9 column strings ordered for the ``taxonomy`` table
    """
    superkingdom = (
        node.lineage.get("domain")
        or node.lineage.get("superkingdom")
        or node.lineage.get("acellular root")
        or "NA"
    )
    kingdom = node.lineage.get("kingdom") or "NA"
    if kingdom == "NA" and superkingdom != "NA":
        kingdom = f"NA-{superkingdom}"

    return [
        tax_id,
        superkingdom,
        kingdom,
        node.lineage.get("phylum") or "NA",
        node.lineage.get("class") or "NA",
        node.lineage.get("order") or "NA",
        node.lineage.get("family") or "NA",
        node.lineage.get("genus") or "NA",
        node.name or "NA",
    ]


def parse_taxonomy_xml(
    input_path: str | Path,
    output_path: str | Path,
    include_root: bool = False,
    sort_output: bool = True,
) -> int:
    """
    Stream ``taxonomy.xml[.gz]`` and write 9-column ``taxonomy.tab``.

    # LEGACY_FIX: root-node-skip-independent-of-verbose — Legacy Perl skipped
    # taxa with empty <lineage> (such as root taxId=1) only when -verbose was
    # enabled. Here inclusion is controlled explicitly by --include-root.

    Parameters
    ----------
        input_path
            Input ``taxonomy.xml`` or ``taxonomy.xml.gz`` file path
        output_path
            Destination ``taxonomy.tab`` path
        include_root
            When True, include nodes lacking ``<lineage>`` entries (e.g. taxId=1)
        sort_output
            When True, sort emitted rows numerically by ``taxId``

    Returns
    -------
        Total number of rows written to ``output_path``
    """
    nodes: dict[str, TaxonNode] = {}
    root = None
    depth = 0

    with open_binary_read(input_path) as bin_fh:
        for event, elem in iterparse_xml(bin_fh, events=("start", "end")):
            if event == "start":
                if root is None:
                    root = elem
                depth += 1
                continue

            cur_depth = depth
            depth -= 1

            # Only process direct children of <taxonSet> (/taxonSet/taxon at depth 2)
            # so nested <taxon> stubs inside <children> and <lineage> are never cleared early
            if cur_depth != 2 or strip_xml_ns(elem.tag) != "taxon":
                continue

            tax_id = elem.get("taxId", "")
            if not tax_id:
                clear_xml_element(elem, root=root)
                continue

            raw_rank = elem.get("rank", "")
            raw_div = elem.get("taxonomicDivision", "")
            rank = sys.intern(raw_rank) if raw_rank else ""
            tax_div = sys.intern(raw_div) if raw_div else ""
            tax_name = elem.get("scientificName", "")

            lineage_elems = []
            for child in elem:
                ctag = strip_xml_ns(child.tag)
                if ctag == "children":
                    for cnode in child:
                        if strip_xml_ns(cnode.tag) != "taxon":
                            continue
                        cid = cnode.get("taxId", "")
                        if not cid:
                            continue
                        c_entry = nodes.setdefault(cid, TaxonNode())
                        raw_crank = cnode.get("rank", "")
                        c_entry.rank = (
                            sys.intern(raw_crank)
                            if raw_crank
                            else get_descendent_rank(rank)
                        )
                        cname = cnode.get("scientificName", "")
                        if cname:
                            c_entry.name = cname
                        if tax_div:
                            c_entry.division = tax_div
                elif ctag == "lineage":
                    lineage_elems = [
                        ln for ln in child if strip_xml_ns(ln.tag) == "taxon"
                    ]

            if not lineage_elems and not include_root:
                clear_xml_element(elem, root=root)
                continue

            node = nodes.setdefault(tax_id, TaxonNode())
            if rank:
                node.rank = rank
            if tax_div:
                node.division = tax_div
            if tax_name:
                node.name = tax_name

            for lnode in lineage_elems:
                lid = lnode.get("taxId", "")
                ltype = lnode.get("rank", "")
                if not ltype and lid in nodes:
                    ltype = nodes[lid].rank
                if ltype and ltype in _LINEAGE_RANKS:
                    lname = lnode.get("scientificName", "")
                    node.lineage[sys.intern(ltype)] = sys.intern(lname)

            clear_xml_element(elem, root=root)

    if sort_output:
        ordered_ids = sorted(
            nodes.keys(),
            key=lambda x: (0, int(x)) if x.isdigit() else (1, x),
        )
    else:
        ordered_ids = list(nodes.keys())

    written = 0

    with open_text_write(output_path) as out_fh:
        for tax_id in ordered_ids:
            row = format_taxonomy_row(tax_id, nodes[tax_id])
            out_fh.write("\t".join(row) + "\n")
            written += 1

    return written


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and generate ``taxonomy.tab`` from ``taxonomy.xml``.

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

    parse_taxonomy_xml(
        input_path=args.input,
        output_path=args.output,
        include_root=args.include_root,
        sort_output=not args.no_sort,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
