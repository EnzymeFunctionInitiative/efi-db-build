"""Single-pass streaming parser for InterPro match_complete.xml[.gz]."""

from __future__ import annotations

import argparse
import contextlib
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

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


@dataclass
class TreeNode:
    parent: str = ""
    children: list[str] = field(default_factory=list)


def load_entry_types(path: str | Path) -> dict[str, str]:
    """Load InterPro entry.list mapping IPR ID -> family_type."""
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
    """Load InterPro ParentChildTreeFile.txt into parent/children hierarchy."""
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
    """Write 4-column interpro_meta.tab sorted by family_id.

    # LEGACY_FIX: interpro-meta-root-is-leaf — Legacy one_table.pl checked
    # ($parent and @children) ? 0 : 1, falsely marking root InterPro families
    # with children as is_leaf=1. Here is_leaf=0 whenever children exist.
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
    """Parse match_complete.xml[.gz] in a single streaming pass.

    Emits both:
      1) Legacy per-DB files in output_dir ({DB}.tab, e.g. PFAM.tab, INTERPRO.tab,
         NCBIFAM.tab, CATHGENE3D.tab, SSF.tab), and
      2) Unified 5-column family_accession.tab (family_id, accession, start, end, db_type)
         plus interpro_meta.tab and generalized match_names.tsv.

    # LEGACY_FIX: multi-lcn-all-intervals — Legacy make_family_tables_fast_regex_legacy.pl
    # overwrote $start/$end on each <lcn> tag inside a <match> and kept only the last
    # domain interval. Default --lcn-mode=all emits every <lcn> interval across both
    # legacy per-DB tables and family_accession.tab (use --lcn-mode=last for diff checks).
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
        db_fhs: dict[str, object] = {}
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
            for _event, elem in iterparse_xml(bin_fh, events=("end",)):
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

                        if dbname and family_id and match_name and (dbname, family_id) not in seen_names:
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
                        # coverage across all member DBs like PANTHER/PROSITE/CDD).
                        if "INTERPRO" in db_set or unified_fh is not None:
                            for ipr_id in ipr_ids:
                                node = tree.get(ipr_id)
                                ftype = ip_types.get(ipr_id, "")
                                parent = node.parent if node else ""
                                is_leaf = 0 if (node and node.children) else 1
                                for start, end in locations:
                                    if "INTERPRO" in db_fhs:
                                        db_fhs["INTERPRO"].write(  # type: ignore[attr-defined]
                                            f"{ipr_id}\t{accession}\t{start}\t{end}\t{ftype}\t{parent}\t{is_leaf}\n"
                                        )
                                    if unified_fh is not None and "INTERPRO" in db_set:
                                        unified_fh.write(
                                            f"{ipr_id}\t{accession}\t{start}\t{end}\tINTERPRO\n"
                                        )

                        if dbname in db_set and family_id:
                            for start, end in locations:
                                if dbname in db_fhs:
                                    db_fhs[dbname].write(  # type: ignore[attr-defined]
                                        f"{family_id}\t{accession}\t{start}\t{end}\n"
                                    )
                                if unified_fh is not None:
                                    unified_fh.write(
                                        f"{family_id}\t{accession}\t{start}\t{end}\t{dbname}\n"
                                    )

                clear_xml_element(elem)

    if match_names_path:
        with open_text_write(match_names_path) as nfh:
            for (dbname, family_id), mname in sorted(seen_names.items()):
                nfh.write(f"{dbname}\t{family_id}\t{mname}\n")

    return proteins_processed


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Single-pass parser for match_complete.xml[.gz] emitting legacy + unified tables"
    )
    parser.add_argument("--input-file", required=True, help="Input match_complete.xml or .xml.gz")
    parser.add_argument("--output-dir", help="Directory for legacy per-DB .tab files")
    parser.add_argument("--types", help="InterPro entry.list path")
    parser.add_argument("--tree", help="InterPro ParentChildTreeFile.txt path")
    parser.add_argument(
        "--databases",
        default=",".join(DEFAULT_DATABASES),
        help="Comma-separated DB names to extract (default: PFAM,INTERPRO,NCBIFAM,CATHGENE3D,SSF)",
    )
    parser.add_argument(
        "--family-accession",
        help="Output 5-column family_accession.tab (family_id, accession, start, end, db_type)",
    )
    parser.add_argument("--interpro-meta", help="Output interpro_meta.tab path")
    parser.add_argument(
        "--match-names",
        help="Output generalized match_names.tsv (db_type, family_id, match_name)",
    )
    parser.add_argument("--lcn-mode", choices=["all", "last"], default="all")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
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
