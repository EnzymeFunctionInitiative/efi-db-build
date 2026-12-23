"""Single-pass streaming parser for InterPro match_complete.xml[.gz]."""

from __future__ import annotations

import argparse
import contextlib
import os
import re
import sys
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import TextIO

from .io_utils import (
    clear_xml_element,
    iterparse_xml,
    open_binary_read,
    open_text_read,
    open_text_write,
    strip_xml_ns,
)

DEFAULT_DATABASES = ("PFAM", "INTERPRO", "NCBIFAM", "CATHGENE3D", "SSF")
_TREE_LINE_RE = re.compile(r"^(-*)(IPR\d+)::")


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for ``match_complete.xml`` parsing on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--input-file",
        required=True,
        help="Input match_complete.xml or .xml.gz",
    )
    parser.add_argument(
        "--output-dir",
        help="Directory for legacy per-DB .tab files",
    )
    parser.add_argument(
        "--types",
        help="InterPro entry.list path",
    )
    parser.add_argument(
        "--tree",
        help="InterPro ParentChildTreeFile.txt path",
    )
    parser.add_argument(
        "--databases",
        default=",".join(DEFAULT_DATABASES),
        help="Comma-separated DB names to extract (default: PFAM,INTERPRO,NCBIFAM,CATHGENE3D,SSF)",
    )
    parser.add_argument(
        "--family-accession",
        help="Output 5-column family_accession.tab (family_id, accession, start, end, db_type)",
    )
    parser.add_argument(
        "--interpro-meta",
        help="Output interpro_meta.tab path",
    )
    parser.add_argument(
        "--match-names",
        help="Output generalized match_names.tsv (db_type, family_id, match_name)",
    )
    parser.add_argument(
        "--lcn-mode",
        choices=["all", "last"],
        default="all",
        help="Keep all <lcn> domain intervals or only the final interval per <match>",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Single-pass parser for match_complete.xml[.gz] emitting legacy + unified tables",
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

    if not args.input_file or not os.path.isfile(args.input_file):
        print(f"Error: input XML file not found: {args.input_file}", file=sys.stderr)
        fail = True

    if args.types is not None and not os.path.isfile(args.types):
        print(f"Error: --types file not found: {args.types}", file=sys.stderr)
        fail = True

    if args.tree is not None and not os.path.isfile(args.tree):
        print(f"Error: --tree file not found: {args.tree}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    for attr in (
        "input_file",
        "types",
        "tree",
        "output_dir",
        "family_accession",
        "interpro_meta",
        "match_names",
    ):
        val = getattr(args, attr)
        if val is not None:
            setattr(args, attr, os.path.abspath(val))

    return args


@dataclass
class TreeNode:
    """Hierarchy linkage for a single InterPro entry."""

    parent: str = ""
    children: list[str] = field(default_factory=list)


def load_entry_types(path: str | Path) -> dict[str, str]:
    """
    Load InterPro ``entry.list`` mapping ``IPR ID -> family_type``.

    Parameters
    ----------
        path
            Path to ``entry.list``

    Returns
    -------
        Dictionary mapping InterPro accession to entry type string
    """
    types: dict[str, str] = {}

    with open_text_read(path) as fh:
        header = next(fh, None)
        if header is None:
            return types

        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                types[parts[0]] = parts[1]

    return types


def load_parent_child_tree(path: str | Path) -> dict[str, TreeNode]:
    """
    Load InterPro ``ParentChildTreeFile.txt`` into parent/children hierarchy.

    Parameters
    ----------
        path
            Path to ``ParentChildTreeFile.txt``

    Returns
    -------
        Dictionary mapping InterPro accession to populated ``TreeNode``
    """
    tree: dict[str, TreeNode] = {}
    hierarchy: list[str] = []
    cur_depth = 0
    last_fam = ""

    with open_text_read(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue

            m = _TREE_LINE_RE.match(line)
            if not m:
                continue

            dashes, fam = m.group(1), m.group(2)
            depth = len(dashes)
            if depth > cur_depth:
                hierarchy.append(last_fam)
            elif depth < cur_depth:
                steps = (cur_depth - depth) // 2
                for _ in range(steps):
                    if hierarchy:
                        hierarchy.pop()

            parent = hierarchy[-1] if hierarchy else ""
            node = tree.setdefault(fam, TreeNode())
            node.parent = parent
            if parent:
                tree.setdefault(parent, TreeNode()).children.append(fam)

            cur_depth = depth
            last_fam = fam

    return tree


def write_interpro_meta(
    output_path: str | Path,
    ip_types: dict[str, str],
    tree: dict[str, TreeNode],
) -> int:
    """
    Write 4-column ``interpro_meta.tab`` sorted by ``family_id``.

    # LEGACY_FIX: interpro-meta-root-is-leaf — Legacy one_table.pl checked
    # ($parent and @children) ? 0 : 1, falsely marking root InterPro families
    # with children as is_leaf=1. Here is_leaf=0 whenever children exist.

    Parameters
    ----------
        output_path
            Destination ``interpro_meta.tab`` path
        ip_types
            Mapping of InterPro ID to entry type from ``entry.list``
        tree
            Parent/child hierarchy from ``ParentChildTreeFile.txt``

    Returns
    -------
        Number of InterPro metadata rows written
    """
    written = 0

    with open_text_write(output_path) as out_fh:
        for fam in sorted(ip_types.keys()):
            ftype = ip_types[fam]
            node = tree.get(fam)
            parent = node.parent if node else ""
            is_leaf = 0 if (node and node.children) else 1
            out_fh.write(f"{fam}\t{ftype}\t{parent}\t{is_leaf}\n")
            written += 1

    return written


def parse_match_complete(
    xml_path: str | Path,
    entry_list_path: str | Path | None = None,
    tree_path: str | Path | None = None,
    output_dir: str | Path | None = None,
    databases: Iterable[str] = DEFAULT_DATABASES,
    family_accession_path: str | Path | None = None,
    interpro_meta_path: str | Path | None = None,
    match_names_path: str | Path | None = None,
    lcn_mode: str = "all",
) -> int:
    """
    Parse ``match_complete.xml[.gz]`` in a single streaming pass.

    Emits both:
      1. Legacy per-DB files in ``output_dir`` (``{DB}.tab``)
      2. Unified 5-column ``family_accession.tab`` plus ``interpro_meta.tab`` and ``match_names.tsv``

    # LEGACY_FIX: multi-lcn-all-intervals — Legacy make_family_tables_fast_regex_legacy.pl
    # overwrote $start/$end on each <lcn> tag inside a <match> and kept only the last
    # domain interval. Default --lcn-mode=all emits every <lcn> interval across both
    # legacy per-DB tables and family_accession.tab (use --lcn-mode=last for diff checks).

    Parameters
    ----------
        xml_path
            Input ``match_complete.xml`` or ``.xml.gz`` path
        entry_list_path
            Optional InterPro ``entry.list`` path
        tree_path
            Optional InterPro ``ParentChildTreeFile.txt`` path
        output_dir
            Optional output directory for legacy ``{DB}.tab`` files
        databases
            Database names to extract
        family_accession_path
            Optional 5-column ``family_accession.tab`` output path
        interpro_meta_path
            Optional ``interpro_meta.tab`` output path
        match_names_path
            Optional ``match_names.tsv`` output path
        lcn_mode
            Interval mode (``"all"`` or ``"last"``)

    Returns
    -------
        Total number of protein elements processed
    """
    if lcn_mode not in {"all", "last"}:
        raise ValueError(f"Unsupported --lcn-mode '{lcn_mode}'")

    db_set = {d.strip().upper() for d in databases if d.strip()}
    ip_types = load_entry_types(entry_list_path) if entry_list_path else {}
    tree = load_parent_child_tree(tree_path) if tree_path else {}

    if interpro_meta_path and ip_types:
        write_interpro_meta(interpro_meta_path, ip_types, tree)

    seen_names: dict[tuple[str, str], str] = {}
    proteins_processed = 0

    with contextlib.ExitStack() as stack:
        db_fhs: dict[str, TextIO] = {}
        if output_dir:
            out_root = Path(output_dir)
            out_root.mkdir(parents=True, exist_ok=True)
            for db in sorted(db_set):
                db_fhs[db] = stack.enter_context(open_text_write(out_root / f"{db}.tab"))

        unified_fh = (
            stack.enter_context(open_text_write(family_accession_path))
            if family_accession_path
            else None
        )

        with open_binary_read(xml_path) as bin_fh:
            root = None

            for event, elem in iterparse_xml(bin_fh, events=("start", "end")):
                if event == "start":
                    if root is None:
                        root = elem
                    continue

                if strip_xml_ns(elem.tag) != "protein":
                    continue

                accession = elem.get("id", "")
                if accession:
                    proteins_processed += 1

                    for child in elem:
                        if strip_xml_ns(child.tag) != "match":
                            continue

                        dbname = child.get("dbname", "").upper()
                        family_id = child.get("id", "")
                        match_name = child.get("name", "")

                        if (
                            dbname
                            and family_id
                            and match_name
                            and (dbname, family_id) not in seen_names
                        ):
                            seen_names[(dbname, family_id)] = match_name

                        ipr_ids: list[str] = []
                        locations: list[tuple[str, str]] = []
                        for sub in child:
                            stag = strip_xml_ns(sub.tag)
                            if stag == "ipr":
                                iid = sub.get("id", "")
                                if iid:
                                    ipr_ids.append(iid)
                            elif stag == "lcn":
                                s = sub.get("start", "0")
                                e = sub.get("end", "0")
                                locations.append((s, e))

                        if not locations:
                            locations = [("0", "0")]
                        elif lcn_mode == "last":
                            locations = [locations[-1]]

                        # Emit INTERPRO rows whenever <ipr> appears (preserving
                        # coverage across all member DBs like PANTHER/PROSITE/CDD)
                        if "INTERPRO" in db_set or unified_fh is not None:
                            for ipr_id in ipr_ids:
                                node = tree.get(ipr_id)
                                ftype = ip_types.get(ipr_id, "")
                                parent = node.parent if node else ""
                                is_leaf = 0 if (node and node.children) else 1

                                for start, end in locations:
                                    if "INTERPRO" in db_fhs:
                                        db_fhs["INTERPRO"].write(
                                            f"{ipr_id}\t{accession}\t{start}\t{end}\t"
                                            f"{ftype}\t{parent}\t{is_leaf}\n",
                                        )
                                    if unified_fh is not None and "INTERPRO" in db_set:
                                        unified_fh.write(
                                            f"{ipr_id}\t{accession}\t{start}\t{end}\tINTERPRO\n",
                                        )

                        if dbname in db_set and family_id:
                            for start, end in locations:
                                if dbname in db_fhs:
                                    db_fhs[dbname].write(
                                        f"{family_id}\t{accession}\t{start}\t{end}\n",
                                    )
                                if unified_fh is not None:
                                    unified_fh.write(
                                        f"{family_id}\t{accession}\t{start}\t{end}\t{dbname}\n",
                                    )

                clear_xml_element(elem, root=root)

    if match_names_path:
        with open_text_write(match_names_path) as nfh:
            for (dbname, family_id), mname in sorted(seen_names.items()):
                nfh.write(f"{dbname}\t{family_id}\t{mname}\n")

    return proteins_processed


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and stream ``match_complete.xml`` into family tables.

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

    dbs = [d.strip().upper() for d in args.databases.split(",") if d.strip()]
    parse_match_complete(
        xml_path=args.input_file,
        entry_list_path=args.types,
        tree_path=args.tree,
        output_dir=args.output_dir,
        databases=dbs,
        family_accession_path=args.family_accession,
        interpro_meta_path=args.interpro_meta,
        match_names_path=args.match_names,
        lcn_mode=args.lcn_mode,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
