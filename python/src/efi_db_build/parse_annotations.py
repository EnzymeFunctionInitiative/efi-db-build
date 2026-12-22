"""Streaming UniProtKB .dat[.gz] parser (via Bio.SwissProt + LMDB) -> annotations.tab."""

from __future__ import annotations

import argparse
import contextlib
import os
import re
import sys
from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path
from typing import Any

from Bio import SwissProt

from .annotations import (
    AnnotationField,
    DEFAULT_ANNOTATION_SCHEMA,
    MetadataSchema,
    get_schema,
)
from .extract_proteomes import write_proteome_rows
from .io_utils import (
    json_dumps_canonical,
    open_text_read,
    open_text_write,
    xgmml_sanitize,
)
from .kv_store import LmdbKVStore

_ANNOTATION_TAGS = frozenset({"ID", "AC", "DE", "GN", "OS", "OX", "CC", "DR", "//"})

_DE_EC_TOKEN_RE = re.compile(r"(?:^|\s)EC\s*=\s*([^;]+);")
_EC_ECO_RE = re.compile(r"\s*\{[^}]*\}")
_WS_RE = re.compile(r"\s+")
_FRAG_RE = re.compile(r"Flags:.*Fragment")
_DE_FULL_RE = re.compile(r"^\s*(?:RecName:\s+|SubName:\s*)Full\s*=\s*(.*)$")
_BRACE_GREEDY_RE = re.compile(r"\{.*\}")
_BRACE_RELUCTANT_RE = re.compile(r"\{.*?\}")
_DE_SHORT_TAIL_RE = re.compile(r"Short[:=].*$")
_DE_FLAGS_TAIL_RE = re.compile(r"Flags[:=].*$")
_DE_ALTNAME_TAIL_RE = re.compile(r"AltName[:=].*$")
_DE_RECNAME_TAIL_RE = re.compile(r"RecName[:=].*$")
_DE_EQ_STAR_RE = re.compile(r"\s*=\*")
_TRAILING_SPACE_SEMI_RE = re.compile(r"\s+;$")

_OS_PAREN_RE = re.compile(r"(.*?)\s*\(")
_OS_STRAIN_RE = re.compile(r"(\(strain.*?\))")

_GN_TOKEN_RE = re.compile(r"([^\s;,{]+)")

_CC_SPLIT_RE = re.compile(r";\s+")
_CC_XREF_RE = re.compile(r"Xref=(.*?)\s*$")
_CC_XREF_ITEM_RE = re.compile(r",\s+")
_CC_RHEA_CLEAN_RE = re.compile(r"[\s;]+")
_NON_DIGIT_RE = re.compile(r"\D")

_PASSTHROUGH_DRS: dict[str, AnnotationField] = {
    "pdb": AnnotationField.PDB,
    "cazy": AnnotationField.CAZY,
    "kegg": AnnotationField.KEGG,
    "string": AnnotationField.STRING,
    "patric": AnnotationField.PATRIC,
    "proteomes": AnnotationField.PROTEOMES,
}

# Ordered list matching legacy EFI::Annotations::get_annotation_fields()
# # LEGACY_FIX: duplicate-taxonomy-id-removed — EFI::Annotations.pm listed
# taxonomy_id twice; here it is a single canonical primary column.
ANNOTATION_JSON_FIELDS: list[tuple[str, str, str]] = [
    (f.name, f.short_name, f.value_type.value)
    for f in DEFAULT_ANNOTATION_SCHEMA.fields
]


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for UniProtKB ``.dat`` annotation parsing.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--dat",
        nargs="+",
        required=True,
        help="One or more UniProt .dat or .dat.gz files (streamed sequentially)",
    )
    parser.add_argument(
        "--annotations",
        required=True,
        help="Output annotations.tab path",
    )
    parser.add_argument(
        "--fragment-ids",
        help="Output fragment_ids.list path",
    )
    parser.add_argument(
        "--proteome",
        help="Optional output proteomes.tab path",
    )
    parser.add_argument(
        "--alphafold",
        help="Optional AlphaFold accession_ids.csv",
    )
    parser.add_argument(
        "--hmp",
        help="Optional HMP metadata TSV",
    )
    parser.add_argument(
        "--gdna",
        help="Optional gDNA taxId list",
    )
    parser.add_argument(
        "--schema-overlay",
        help="Optional YAML/JSON annotation schema overlay file",
    )
    parser.add_argument(
        "--tmpdir",
        help="Optional scratch directory for temporary AlphaFold sort/LMDB files",
    )
    parser.add_argument(
        "--metadata-format",
        choices=["json", "tab"],
        default="json",
        help="Metadata serialization format appended after the 5 primary columns",
    )
    parser.add_argument(
        "--pack-json",
        action="store_true",
        help="Omit empty keys and use short JSON keys",
    )
    parser.add_argument(
        "--keep-zero-gdna",
        action="store_true",
        help="Include gd='0' under --pack-json instead of omitting it like legacy Perl",
    )
    parser.add_argument(
        "--keep-ec-evidence",
        action="store_true",
        help="Retain {ECO:...} tags inside EC values",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Parse UniProt .dat[.gz] files into annotations.tab",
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

    for dat_path in args.dat:
        if not os.path.isfile(dat_path):
            print(f"Error: input .dat file not found: {dat_path}", file=sys.stderr)
            fail = True

    optional_input_flags = (
        ("alphafold", "--alphafold"),
        ("hmp", "--hmp"),
        ("gdna", "--gdna"),
        ("schema_overlay", "--schema-overlay"),
    )
    for attr, flag in optional_input_flags:
        val = getattr(args, attr)
        if val is not None and not os.path.isfile(val):
            print(f"Error: {flag} file not found: {val}", file=sys.stderr)
            fail = True

    if args.tmpdir is not None and not os.path.isdir(args.tmpdir):
        print(f"Error: scratch directory not found: {args.tmpdir}", file=sys.stderr)
        fail = True

    if fail:
        sys.exit(1)

    args.dat = [os.path.abspath(path) for path in args.dat]
    args.annotations = os.path.abspath(args.annotations)

    for attr in (
        "fragment_ids",
        "proteome",
        "alphafold",
        "hmp",
        "gdna",
        "schema_overlay",
        "tmpdir",
    ):
        val = getattr(args, attr)
        if val is not None:
            setattr(args, attr, os.path.abspath(val))

    return args


class _TagFilteredStream:
    """Line-filtering adapter so Bio.SwissProt skips unused record sections (FT, R*, SQ, etc.)."""

    __slots__ = ("_it",)

    def __init__(self, fh: Iterable[str], keep_tags: frozenset[str]) -> None:
        self._it = (line for line in fh if line[:2] in keep_tags)

    def read(self, _size: int = -1) -> str:
        # Bio.SwissProt._open checks handle.read(0) == "" to detect text streams
        return ""

    def __iter__(self) -> _TagFilteredStream:
        return self

    def __next__(self) -> str:
        return next(self._it)


def iter_swissprot_records(
    dat_paths: Iterable[str | Path],
    *,
    keep_tags: frozenset[str] = _ANNOTATION_TAGS,
) -> Iterator[SwissProt.Record]:
    """
    Stream ``Bio.SwissProt.Record`` objects across one or more ``.dat[.gz]`` files.

    Parameters
    ----------
        dat_paths
            Input UniProtKB ``.dat`` or ``.dat.gz`` file paths
        keep_tags
            2-character UniProt record line tags forwarded to ``Bio.SwissProt.parse``

    Returns
    -------
        Iterator yielding parsed ``Bio.SwissProt.Record`` objects
    """
    for dat_path in dat_paths:
        with open_text_read(dat_path) as dat_fh:
            filtered = _TagFilteredStream(dat_fh, keep_tags)
            yield from SwissProt.parse(filtered)


def open_alphafold_store(
    path: str | Path,
    *,
    temp_dir: str | Path | None = None,
) -> LmdbKVStore:
    """
    Index AlphaFold ``accession_ids.csv`` (col 0 -> col 3) into a temporary LMDB store.

    Parameters
    ----------
        path
            Path to AlphaFold ``accession_ids.csv``
        temp_dir
            Optional scratch directory for sort and LMDB temporary files

    Returns
    -------
        Context-managed ``LmdbKVStore`` mapping UniProt accession to AlphaFold ID
    """
    return LmdbKVStore.from_delimited_file(
        path,
        key_col=0,
        val_col=3,
        delimiter=",",
        min_cols=4,
        temp_dir=temp_dir,
    )


def load_gdna(path: str | Path) -> set[str]:
    """
    Load gDNA taxon IDs into memory.

    Parameters
    ----------
        path
            Path to ``gdna.tab`` listing NCBI taxon IDs

    Returns
    -------
        Set of normalized taxon ID strings
    """
    data: set[str] = set()

    with open_text_read(path) as fh:
        for line in fh:
            cleaned = line.replace(" ", "").replace("\t", "").strip()
            if cleaned:
                data.add(cleaned)

    return data


def load_hmp(path: str | Path) -> dict[str, tuple[str, str]]:
    """
    Load HMP body-site and oxygen metadata keyed by NCBI taxon ID (col 5).

    Parameters
    ----------
        path
            Path to ``hmp.tab``

    Returns
    -------
        Dictionary mapping ``tax_id -> (comma_joined_sites, comma_joined_oxygens)``
    """
    raw: dict[str, tuple[list[str], list[str]]] = {}

    with open_text_read(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue

            cols = line.split("\t")
            if len(cols) <= 47:
                cols.extend([""] * (48 - len(cols)))

            tax_key = cols[5]
            if not tax_key:
                raise ValueError(f"Empty tax_id key in HMP file {path}")

            site = re.sub(r",\s+", ",", cols[16] if cols[16] else "Not Specified")
            oxygen = re.sub(r",\s+", ",", cols[47] if cols[47] else "Not Specified")
            if tax_key not in raw:
                raw[tax_key] = ([], [])
            raw[tax_key][0].append(site)
            raw[tax_key][1].append(oxygen)

    out: dict[str, tuple[str, str]] = {}
    for key, (sites, oxygens) in raw.items():
        uniq_sites = list(dict.fromkeys(",".join(sites).split(",")))
        uniq_oxy = list(dict.fromkeys(",".join(oxygens).split(",")))
        out[key] = (",".join(uniq_sites), ",".join(uniq_oxy))

    return out


def _clean_description(desc: str) -> tuple[str, int]:
    """Clean DE description text and extract the UniProt fragment flag."""
    # Retain XGMML-safe ampersand and angle-bracket sanitization
    d = xgmml_sanitize(desc, strip_brackets=True)
    d = _WS_RE.sub(" ", d).lstrip()

    is_frag = 1 if _FRAG_RE.search(d) else 0

    m = _DE_FULL_RE.match(d)
    if m:
        d = m.group(1)
        d = _BRACE_GREEDY_RE.sub("", d)
        d = _DE_SHORT_TAIL_RE.sub("", d)
        d = _DE_FLAGS_TAIL_RE.sub("", d)
        d = _DE_ALTNAME_TAIL_RE.sub("", d)
        d = _DE_RECNAME_TAIL_RE.sub("", d)
        d = _DE_EQ_STAR_RE.sub("", d)

    d = _BRACE_RELUCTANT_RE.sub("", d)
    # Normalize escaped apostrophes from source UniProt DE lines for Cytoscape display
    d = d.replace("\\'", "'")
    d = d.strip()
    d = _TRAILING_SPACE_SEMI_RE.sub("", d)

    return d, is_frag


def _extract_ec_and_description(
    raw_desc: str,
    *,
    strip_ec_evidence: bool,
) -> tuple[str, int, list[str]]:
    """Extract deduplicated EC numbers from ``Bio.SwissProt`` description and clean DE text."""
    ec_list: list[str] = []
    ec_seen: set[str] = set()

    if "EC=" in raw_desc:
        for m in _DE_EC_TOKEN_RE.finditer(raw_desc):
            ec_val = m.group(1)
            if strip_ec_evidence:
                ec_val = _EC_ECO_RE.sub("", ec_val).strip()
            ec_val = xgmml_sanitize(ec_val)
            if ec_val and ec_val not in ec_seen:
                ec_seen.add(ec_val)
                ec_list.append(ec_val)
        desc_without_ec = _DE_EC_TOKEN_RE.sub("", raw_desc)
    else:
        desc_without_ec = raw_desc

    desc, is_frag = _clean_description(desc_without_ec)

    return desc, is_frag, ec_list


def _clean_organism(org: str) -> str:
    """Clean organism string while keeping strain parentheticals for XGMML display."""
    o = xgmml_sanitize(org, strip_brackets=False)
    m = _OS_PAREN_RE.search(o)
    if m:
        base = m.group(1)
        sm = _OS_STRAIN_RE.search(o)
        if sm:
            return f"{base} {sm.group(1)}"
        return base

    return o


def _extract_gene_name(gene_names: list[dict[str, Any]]) -> str:
    """Extract primary gene ``Name=``, falling back to the first secondary GN token."""
    # # LEGACY_FIX: gn-continuation-preserve — Prefer Name= across GN blocks
    # and only fall back to locus/ORF/synonym identifiers if no Name= exists.
    fallback = ""

    for block in gene_names:
        name_val = block.get("Name")
        if name_val:
            m = _GN_TOKEN_RE.search(str(name_val))
            if m:
                return xgmml_sanitize(m.group(1))

        if not fallback:
            for key in ("Synonyms", "OrderedLocusNames", "ORFNames"):
                vals = block.get(key)
                if not vals:
                    continue
                first_item = vals[0] if isinstance(vals, list) else vals
                m = _GN_TOKEN_RE.search(str(first_item))
                if m:
                    fallback = xgmml_sanitize(m.group(1))
                    break

    return fallback


def _extract_rhea_from_comments(comments: list[str]) -> list[str]:
    """Extract Rhea reaction Xrefs from ``CATALYTIC ACTIVITY`` comment blocks.

    # LEGACY_FIX: cc-comment-state-reset — Rely on Bio.SwissProt comment
    # splitting so non-'CATALYTIC ACTIVITY' topics never bleed into Rhea Xrefs,
    # and accumulate Xrefs across all CATALYTIC ACTIVITY blocks.
    """
    rhea_ids: list[str] = []

    for comment in comments:
        if not comment.startswith("CATALYTIC ACTIVITY:"):
            continue

        body = comment[len("CATALYTIC ACTIVITY:") :]
        for part in _CC_SPLIT_RE.split(body):
            xm = _CC_XREF_RE.search(part)
            if not xm:
                continue

            for xref in _CC_XREF_ITEM_RE.split(xm.group(1)):
                if ":" not in xref:
                    continue
                xtype, xref_val = xref.split(":", 1)
                if xtype.lower() == "rhea":
                    cleaned_ref = _CC_RHEA_CLEAN_RE.sub("", xref_val)
                    if cleaned_ref:
                        rhea_ids.append(cleaned_ref)

    return rhea_ids


def _extract_cross_references(
    cross_references: list[tuple[str, ...]],
) -> dict[AnnotationField, list[str]]:
    """Collect EFI-relevant DB cross-references from ``Bio.SwissProt`` DR tuples."""
    dr_lists: dict[AnnotationField, list[str]] = {
        AnnotationField.PDB: [],
        AnnotationField.CAZY: [],
        AnnotationField.KEGG: [],
        AnnotationField.STRING: [],
        AnnotationField.BRENDA: [],
        AnnotationField.PATRIC: [],
        AnnotationField.PROTEOMES: [],
        AnnotationField.GO: [],
    }

    for xref in cross_references:
        if len(xref) < 2:
            continue

        dr_type = xref[0].lower()
        keyval = xref[1].rstrip(".; ")
        passthrough_field = _PASSTHROUGH_DRS.get(dr_type)

        if passthrough_field is not None:
            dr_lists[passthrough_field].append(xgmml_sanitize(keyval))
        elif dr_type == "brenda":
            extra = "; ".join(part.rstrip(".; ") for part in xref[2:] if part)
            entry = f"{keyval} {extra}" if extra else keyval
            dr_lists[AnnotationField.BRENDA].append(xgmml_sanitize(entry))
        elif dr_type == "go" and len(xref) >= 3:
            term_raw = xref[2]
            if term_raw.startswith("F:"):
                digits = _NON_DIGIT_RE.sub("", keyval)
                term = term_raw[2:].replace(",", " ")
                dr_lists[AnnotationField.GO].append(xgmml_sanitize(f"{digits} {term}"))

    return dr_lists


def format_annotation_record(
    rec: SwissProt.Record,
    *,
    af_store: LmdbKVStore | Mapping[str, str] | None,
    hmp_map: Mapping[str, tuple[str, str]],
    gdna_set: set[str],
    pack_json: bool,
    omit_zero_gdna: bool,
    metadata_format: str,
    strip_ec_evidence: bool,
    schema: MetadataSchema | None = None,
) -> tuple[str, int, str, list[str]]:
    """
    Format one ``SwissProt.Record`` into an ``annotations.tab`` row and auxiliary outputs.

    Parameters
    ----------
        rec
            Parsed ``Bio.SwissProt.Record``
        af_store
            Optional LMDB store or mapping of ``acc -> AlphaFold ID``
        hmp_map
            HMP ``tax_id -> (sites, oxygens)`` lookup
        gdna_set
            Set of gDNA taxon IDs
        pack_json
            When True, serialize metadata with compact short JSON keys
        omit_zero_gdna
            When True, omit ``gd="0"`` under ``pack_json``
        metadata_format
            Either ``"json"`` or ``"tab"``
        strip_ec_evidence
            When True, strip ``{ECO:...}`` tags from EC numbers
        schema
            Optional ``MetadataSchema`` override (defaults to ``DEFAULT_ANNOTATION_SCHEMA``)

    Returns
    -------
        Formatted TSV output line
        Fragment flag (0 or 1)
        Primary UniProt accession string
        Deduplicated-order list of DR Proteomes IDs for the record
    """
    acc_id = rec.accessions[0] if rec.accessions else ""
    swissprot_status = 1 if rec.data_class == "Reviewed" else 0
    seq_len = rec.sequence_length or 0

    tax_str = rec.taxonomy_id[0].strip() if rec.taxonomy_id else ""
    tax_id = int(tax_str) if tax_str else 0
    gdna = "1" if tax_str and tax_str in gdna_set else "0"
    hmp_site, hmp_oxygen = hmp_map.get(tax_str, ("", "")) if tax_str else ("", "")
    alphafold = af_store.get(acc_id, "") if af_store is not None and acc_id else ""

    desc, is_frag, ec_list = _extract_ec_and_description(
        rec.description or "",
        strip_ec_evidence=strip_ec_evidence,
    )
    organism = _clean_organism(rec.organism or "")
    gn_gene = _extract_gene_name(rec.gene_name)
    rhea = _extract_rhea_from_comments(rec.comments)
    dr_lists = _extract_cross_references(rec.cross_references)

    # # LEGACY_FIX: multi-ec-join — Join all deduplicated EC= values with '; '
    # instead of overwriting with only the last EC line.
    ec_joined = "; ".join(ec_list)

    meta_values: dict[str, object] = {
        AnnotationField.ORGANISM: organism,
        AnnotationField.DESCRIPTION: desc,
        AnnotationField.REVIEWED_DESCRIPTION: "",
        AnnotationField.GN_GENE: gn_gene,
        AnnotationField.PDB: dr_lists[AnnotationField.PDB],
        AnnotationField.EC_CODE: ec_joined,
        AnnotationField.BRENDA: dr_lists[AnnotationField.BRENDA],
        AnnotationField.CAZY: dr_lists[AnnotationField.CAZY],
        AnnotationField.GO: dr_lists[AnnotationField.GO],
        AnnotationField.KEGG: dr_lists[AnnotationField.KEGG],
        AnnotationField.PATRIC: dr_lists[AnnotationField.PATRIC],
        AnnotationField.PROTEOMES: dr_lists[AnnotationField.PROTEOMES],
        AnnotationField.STRING: dr_lists[AnnotationField.STRING],
        AnnotationField.HMP_SITE: hmp_site,
        AnnotationField.HMP_OXYGEN: hmp_oxygen,
        AnnotationField.GDNA: gdna,
        AnnotationField.RHEA: rhea,
        AnnotationField.ALPHAFOLD: alphafold,
    }

    active_schema = schema if schema is not None else DEFAULT_ANNOTATION_SCHEMA
    # # LEGACY_FIX: explicit-pack-json-omit-zero-gdna — Perl treated "0"
    # as falsy and omitted gdna="0" under --pack-json. Control that explicitly
    # via allow_omit_zero rather than relying on accidental falsiness.
    json_row, tab_row = active_schema.encode_row(
        meta_values,
        pack_json=pack_json,
        include_tab=(metadata_format != "json"),
        allow_omit_zero=omit_zero_gdna,
    )

    base = [
        acc_id,
        str(swissprot_status),
        str(is_frag),
        str(seq_len),
        str(tax_id),
    ]
    if metadata_format == "json":
        base.append(json_dumps_canonical(json_row))
    else:
        base.extend(tab_row)

    return "\t".join(base), is_frag, acc_id, dr_lists[AnnotationField.PROTEOMES]


def parse_uniprot_dat(
    dat_paths: Iterable[str | Path],
    output_path: str | Path,
    fragment_ids_path: str | Path | None = None,
    proteome_path: str | Path | None = None,
    alphafold_path: str | Path | None = None,
    hmp_path: str | Path | None = None,
    gdna_path: str | Path | None = None,
    metadata_format: str = "json",
    pack_json: bool = True,
    omit_zero_gdna: bool = True,
    strip_ec_evidence: bool = True,
    schema: MetadataSchema | None = None,
    schema_overlay: str | Path | None = None,
    temp_dir: str | Path | None = None,
) -> int:
    """
    Stream one or more UniProt ``.dat[.gz]`` files into ``annotations.tab``.

    Parameters
    ----------
        dat_paths
            Input UniProtKB ``.dat`` or ``.dat.gz`` file paths
        output_path
            Destination ``annotations.tab`` path
        fragment_ids_path
            Optional destination ``fragment_ids.list`` path
        proteome_path
            Optional destination ``proteomes.tab`` path
        alphafold_path
            Optional AlphaFold ``accession_ids.csv`` path
        hmp_path
            Optional HMP metadata TSV path
        gdna_path
            Optional gDNA taxon ID list path
        metadata_format
            Metadata column format (``"json"`` or ``"tab"``)
        pack_json
            When True, emit short keys and omit empty/configured zero values
        omit_zero_gdna
            When True, omit ``gd="0"`` under ``pack_json``
        strip_ec_evidence
            When True, strip ``{ECO:...}`` tags from EC values
        schema
            Optional explicit ``MetadataSchema`` instance
        schema_overlay
            Optional YAML/JSON schema overlay path
        temp_dir
            Optional scratch directory for sort and LMDB temp files

    Returns
    -------
        Total number of annotation records written
    """
    if schema is not None:
        active_schema = schema
    elif schema_overlay is not None:
        active_schema = get_schema(overlay_path=schema_overlay)
    else:
        active_schema = DEFAULT_ANNOTATION_SCHEMA

    hmp_map = load_hmp(hmp_path) if hmp_path else {}
    gdna_set = load_gdna(gdna_path) if gdna_path else set()

    written = 0

    with contextlib.ExitStack() as stack:
        af_store = (
            stack.enter_context(open_alphafold_store(alphafold_path, temp_dir=temp_dir))
            if alphafold_path
            else None
        )
        out_fh = stack.enter_context(open_text_write(output_path))
        frag_fh = (
            stack.enter_context(open_text_write(fragment_ids_path))
            if fragment_ids_path
            else None
        )
        prot_fh = (
            stack.enter_context(open_text_write(proteome_path))
            if proteome_path
            else None
        )

        for rec in iter_swissprot_records(dat_paths):
            if not rec.entry_name:
                continue

            line_out, is_frag, acc, proteomes = format_annotation_record(
                rec,
                af_store=af_store,
                hmp_map=hmp_map,
                gdna_set=gdna_set,
                pack_json=pack_json,
                omit_zero_gdna=omit_zero_gdna,
                metadata_format=metadata_format,
                strip_ec_evidence=strip_ec_evidence,
                schema=active_schema,
            )
            out_fh.write(line_out + "\n")

            if frag_fh is not None and is_frag and acc:
                frag_fh.write(acc + "\n")
            if prot_fh is not None and acc:
                # Share deduplication and row format with standalone extract_proteomes
                write_proteome_rows(prot_fh, acc, proteomes)

            written += 1

    return written


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and stream UniProtKB ``.dat`` files into ``annotations.tab``.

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

    parse_uniprot_dat(
        dat_paths=args.dat,
        output_path=args.annotations,
        fragment_ids_path=args.fragment_ids,
        proteome_path=args.proteome,
        alphafold_path=args.alphafold,
        hmp_path=args.hmp,
        gdna_path=args.gdna,
        metadata_format=args.metadata_format,
        pack_json=args.pack_json,
        omit_zero_gdna=not args.keep_zero_gdna,
        strip_ec_evidence=not args.keep_ec_evidence,
        schema_overlay=args.schema_overlay,
        temp_dir=args.tmpdir,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
