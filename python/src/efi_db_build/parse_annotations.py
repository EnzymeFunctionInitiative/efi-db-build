"""Streaming parser for UniProtKB .dat[.gz] files -> annotations.tab."""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

from .extract_proteomes import write_proteome_rows
from .io_utils import json_dumps_canonical, open_text_read, open_text_write, xgmml_sanitize

_ID_RE = re.compile(r"^ID\s+(\w+)\s+(\w+);\s+(\d+)")
_AC_RE = re.compile(r"^AC\s+(\w+);?")
_OX_RE = re.compile(r"^OX\s+NCBI_TaxID\s*=\s*(\d+)")
_CC_RE = re.compile(r"^CC\s+(.*)$")
_REC_RE = re.compile(r"^(\S\S)\s+(.*)$")
_DE_EC_RE = re.compile(r"^(.*?)\s*=\s*(.*);")
_EC_ECO_RE = re.compile(r"\s*\{[^}]*\}")
_GN_NAME_RE = re.compile(r"(?:^|[;\s])Name=([^\s;,{]+)")
_GN_FALLBACK_RE = re.compile(r"\w+=(\w+)")
_OS_PAREN_RE = re.compile(r"(.*?)\s*\(")
_OS_STRAIN_RE = re.compile(r"(\(strain.*?\))")
_CC_TOPIC_RE = re.compile(r"^\s*-!-\s*(.*?):?\s*$")
_CC_REACTION_RE = re.compile(r"^\s*Reaction=(.*)$")
_CC_PHYS_RE = re.compile(r"^\s*PhysiologicalDirection=(.*)$")
_XREF_RE = re.compile(r"Xref=(.*?)\s*$")
_DR_RE = re.compile(r"^(\w+);\s+(\S+)\s*(.*?)$")
_KW_RP_RE = re.compile(r"Reference proteome(.*)$")
_KW_ECO_RE = re.compile(r"^\s+\{([^\}]+)\}")
_GO_F_RE = re.compile(r"F:(.*);")

# Ordered list matching legacy EFI::Annotations::get_annotation_fields()
# # LEGACY_FIX: duplicate-taxonomy-id-removed — EFI::Annotations.pm listed
# taxonomy_id twice; here it is a single canonical primary column.
ANNOTATION_JSON_FIELDS: list[tuple[str, str, str]] = [
    ("organism", "o", "str"),
    ("description", "d", "str"),
    ("reviewed_description", "spd", "str"),
    ("gn_gene", "gn", "str"),
    ("pdb", "pdb", "array"),
    ("ec_code", "ec", "str"),
    ("brenda", "br", "array"),
    ("cazy", "ca", "array"),
    ("go", "go", "array"),
    ("kegg", "ke", "array"),
    ("patric", "pa", "array"),
    ("proteomes", "pr", "array"),
    ("string", "st", "array"),
    ("hmp_site", "hs", "str"),
    ("hmp_oxygen", "ho", "str"),
    ("gdna", "gd", "str"),
    ("rhea", "rh", "array"),
    ("alphafold", "af", "str"),
]


@dataclass
class _RecordState:
    uniprot_id: str = ""
    acc_id: str = ""
    swissprot_status: int = 0
    is_fragment: int = 0
    seq_len: int = 0
    tax_id: int = 0
    description_raw: str = ""
    ec_list: list[str] = field(default_factory=list)
    ec_seen: set[str] = field(default_factory=set)
    organism_raw: str = ""
    gn_gene: str = ""
    gn_has_primary: bool = False
    kw_rp: str = ""
    dr_lists: dict[str, list[str]] = field(
        default_factory=lambda: {
            "pdb": [],
            "cazy": [],
            "kegg": [],
            "string": [],
            "brenda": [],
            "patric": [],
            "proteomes": [],
            "go": [],
            "rhea": [],
        }
    )
    cc_topic: str = ""
    cc_section: str = ""
    cc_texts: list[str] = field(default_factory=list)
    cc_current_buf: str = ""
    hmp_site: str = ""
    hmp_oxygen: str = ""
    gdna: str = "0"
    alphafold: str = ""


def load_alphafold(path: str | Path) -> dict[str, str]:
    """Load AlphaFold accession_ids.csv mapping uniprot_id -> af_id."""
    data: dict[str, str] = {}
    with open_text_read(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split(",")
            if len(parts) >= 4:
                data[parts[0]] = parts[3]
    return data


def load_gdna(path: str | Path) -> set[str]:
    """Load gDNA taxon IDs (stripping spaces/tabs cleanly in-memory)."""
    data: set[str] = set()
    with open_text_read(path) as fh:
        for line in fh:
            cleaned = line.replace(" ", "").replace("\t", "").strip()
            if cleaned:
                data.add(cleaned)
    return data


def load_hmp(path: str | Path) -> dict[str, tuple[str, str]]:
    """Load HMP metadata keyed by NCBI taxon ID (column index 5)."""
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
    """Clean DE description text and extract fragment flag."""
    # Retain XGMML-safe ampersand and angle-bracket sanitization.
    d = xgmml_sanitize(desc, strip_brackets=True)
    d = re.sub(r"\s+", " ", d).lstrip()

    is_frag = 1 if re.search(r"Flags:.*Fragment", d) else 0

    m = re.match(r"^\s*(?:RecName:\s+|SubName:\s*)Full\s*=\s*(.*)$", d)
    if m:
        d = m.group(1)
        d = re.sub(r"\{.*\}", "", d)
        d = re.sub(r"Short[:=].*$", "", d)
        d = re.sub(r"Flags[:=].*$", "", d)
        d = re.sub(r"AltName[:=].*$", "", d)
        d = re.sub(r"RecName[:=].*$", "", d)
        d = re.sub(r"\s*=\*", "", d)

    d = re.sub(r"\{.*?\}", "", d)
    d = d.strip()
    d = re.sub(r"\s+;$", "", d)
    return d, is_frag


def _clean_organism(org: str) -> str:
    o = xgmml_sanitize(org, strip_brackets=False)
    m = _OS_PAREN_RE.search(o)
    if m:
        base = m.group(1)
        sm = _OS_STRAIN_RE.search(o)
        if sm:
            return f"{base} {sm.group(1)}"
        return base
    return o


def _flush_cc_buffer(rec: _RecordState) -> None:
    if rec.cc_current_buf:
        rec.cc_texts.append(rec.cc_current_buf)
        rec.cc_current_buf = ""


def _process_cc_line(text: str, rec: _RecordState) -> None:
    """Process a CC comment line.

    # LEGACY_FIX: cc-comment-state-reset — Legacy Perl returned early on
    # non-'CATALYTIC ACTIVITY' topics without clearing cc_topic/cc_section,
    # causing subsequent comment blocks to bleed into reaction/phys_dir, and
    # overwrote earlier CATALYTIC ACTIVITY blocks. Here we reset state on every
    # '-!- <TOPIC>' boundary and accumulate all CATALYTIC ACTIVITY Xrefs.
    """
    m_topic = _CC_TOPIC_RE.match(text)
    if m_topic:
        _flush_cc_buffer(rec)
        topic = m_topic.group(1)
        rec.cc_topic = topic if topic == "CATALYTIC ACTIVITY" else ""
        rec.cc_section = ""
        return

    if rec.cc_topic != "CATALYTIC ACTIVITY":
        return

    m_react = _CC_REACTION_RE.match(text)
    if m_react:
        _flush_cc_buffer(rec)
        rec.cc_section = "reaction"
        rec.cc_current_buf = m_react.group(1)
        return

    m_phys = _CC_PHYS_RE.match(text)
    if m_phys:
        _flush_cc_buffer(rec)
        rec.cc_section = "phys_dir"
        rec.cc_current_buf = m_phys.group(1)
        return

    if rec.cc_section:
        rec.cc_current_buf += " " + text


def _extract_cc_rhea(rec: _RecordState) -> None:
    _flush_cc_buffer(rec)
    for block in rec.cc_texts:
        for ppart in re.split(r";\s+", block):
            xm = _XREF_RE.search(ppart)
            if not xm:
                continue
            for xref in re.split(r",\s+", xm.group(1)):
                if ":" not in xref:
                    continue
                xtype, xref_val = xref.split(":", 1)
                if xtype.lower() == "rhea":
                    cleaned_ref = re.sub(r"[\s;]+", "", xref_val)
                    if cleaned_ref:
                        rec.dr_lists["rhea"].append(cleaned_ref)


def _finalize_record(
    rec: _RecordState,
    pack_json: bool,
    omit_zero_gdna: bool,
    metadata_format: str,
) -> tuple[str, int, str]:
    """Return (tsv_line, is_fragment, acc_id) and proteome pairs."""
    desc, is_frag = _clean_description(rec.description_raw)
    rec.is_fragment = is_frag
    organism = _clean_organism(rec.organism_raw)
    _extract_cc_rhea(rec)

    # # LEGACY_FIX: multi-ec-join — Join all deduplicated EC= values with '; '
    # instead of overwriting with only the last EC line.
    ec_joined = "; ".join(rec.ec_list)

    meta_values: dict[str, object] = {
        "organism": organism,
        "description": desc,
        "reviewed_description": "",
        "gn_gene": rec.gn_gene,
        "pdb": rec.dr_lists["pdb"],
        "ec_code": ec_joined,
        "brenda": rec.dr_lists["brenda"],
        "cazy": rec.dr_lists["cazy"],
        "go": rec.dr_lists["go"],
        "kegg": rec.dr_lists["kegg"],
        "patric": rec.dr_lists["patric"],
        "proteomes": rec.dr_lists["proteomes"],
        "string": rec.dr_lists["string"],
        "hmp_site": rec.hmp_site,
        "hmp_oxygen": rec.hmp_oxygen,
        "gdna": rec.gdna,
        "rhea": rec.dr_lists["rhea"],
        "alphafold": rec.alphafold,
    }

    json_row: dict[str, str] = {}
    tab_row: list[str] = []
    for name, short_name, ftype in ANNOTATION_JSON_FIELDS:
        raw_val = meta_values[name]
        if ftype == "array":
            val = ",".join(raw_val)  # type: ignore[arg-type]
        else:
            val = str(raw_val)
        key = short_name if pack_json else name

        # # LEGACY_FIX: explicit-pack-json-omit-zero-gdna — Perl treated "0"
        # as falsy and omitted gdna="0" under --pack-json. Make that explicit
        # via omit_zero_gdna rather than relying on accidental falsiness.
        if pack_json:
            if val and not (omit_zero_gdna and name == "gdna" and val == "0"):
                json_row[key] = val
        else:
            json_row[key] = val
        tab_row.append(val)

    base = [
        rec.acc_id,
        str(rec.swissprot_status),
        str(rec.is_fragment),
        str(rec.seq_len),
        str(rec.tax_id),
    ]
    if metadata_format == "json":
        base.append(json_dumps_canonical(json_row))
    else:
        base.extend(tab_row)

    return "\t".join(base), rec.is_fragment, rec.acc_id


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
) -> int:
    """Stream one or more UniProt .dat[.gz] files into annotations.tab."""
    af_map = load_alphafold(alphafold_path) if alphafold_path else {}
    hmp_map = load_hmp(hmp_path) if hmp_path else {}
    gdna_set = load_gdna(gdna_path) if gdna_path else set()

    written = 0
    frag_fh = open_text_write(fragment_ids_path) if fragment_ids_path else None
    prot_fh = open_text_write(proteome_path) if proteome_path else None

    frag_stream = frag_fh.__enter__() if frag_fh is not None else None
    prot_stream = prot_fh.__enter__() if prot_fh is not None else None

    try:
        with open_text_write(output_path) as out_fh:
            rec: _RecordState | None = None
            last_was_ac = False

            def flush_current() -> None:
                nonlocal written
                if rec is None or not rec.uniprot_id:
                    return
                line_out, is_frag, acc = _finalize_record(
                    rec,
                    pack_json=pack_json,
                    omit_zero_gdna=omit_zero_gdna,
                    metadata_format=metadata_format,
                )
                out_fh.write(line_out + "\n")
                if frag_stream is not None and is_frag:
                    frag_stream.write(acc + "\n")
                if prot_stream is not None:
                    # Same row format/dedup as the standalone extract_proteomes tool.
                    write_proteome_rows(prot_stream, acc, rec.dr_lists["proteomes"])
                written += 1

            for dat_path in dat_paths:
                with open_text_read(dat_path) as dat_fh:
                    for raw_line in dat_fh:
                        # # LEGACY_FIX: proper-json-no-global-backslash-strip
                        # Do not blindly strip '\\' across raw .dat lines; use
                        # proper JSON escaping and keep '&' -> 'and' for XGMML.
                        line = raw_line.rstrip("\r\n")

                        m_id = _ID_RE.match(line)
                        if m_id:
                            flush_current()
                            rec = _RecordState(
                                uniprot_id=m_id.group(1),
                                swissprot_status=1 if m_id.group(2) == "Reviewed" else 0,
                                seq_len=int(m_id.group(3)),
                            )
                            last_was_ac = False
                            continue

                        if rec is None:
                            continue

                        m_ac = _AC_RE.match(line)
                        if m_ac:
                            if not last_was_ac:
                                acc = m_ac.group(1)
                                rec.acc_id = acc
                                rec.alphafold = af_map.get(acc, "")
                            last_was_ac = True
                            continue

                        last_was_ac = False

                        m_ox = _OX_RE.match(line)
                        if m_ox:
                            tax_str = m_ox.group(1)
                            rec.tax_id = int(tax_str)
                            rec.gdna = "1" if tax_str in gdna_set else "0"
                            if tax_str in hmp_map:
                                rec.hmp_site, rec.hmp_oxygen = hmp_map[tax_str]
                            continue

                        m_cc = _CC_RE.match(line)
                        if m_cc:
                            _process_cc_line(m_cc.group(1), rec)
                            continue

                        m_rec = _REC_RE.match(line)
                        if not m_rec:
                            continue

                        rtype = m_rec.group(1).lower()
                        val = m_rec.group(2)

                        if rtype == "de":
                            m_ec = _DE_EC_RE.match(val)
                            if m_ec and m_ec.group(1) == "EC":
                                ec_val = m_ec.group(2)
                                if strip_ec_evidence:
                                    ec_val = _EC_ECO_RE.sub("", ec_val).strip()
                                ec_val = xgmml_sanitize(ec_val)
                                if ec_val and ec_val not in rec.ec_seen:
                                    rec.ec_seen.add(ec_val)
                                    rec.ec_list.append(ec_val)
                            else:
                                rec.description_raw += val
                        elif rtype == "os":
                            rec.organism_raw += val
                        elif rtype == "gn":
                            # # LEGACY_FIX: gn-continuation-preserve — Do not
                            # blank gn_gene on continuation lines lacking Name=.
                            m_name = _GN_NAME_RE.search(val)
                            if m_name and not rec.gn_has_primary:
                                rec.gn_gene = xgmml_sanitize(m_name.group(1))
                                rec.gn_has_primary = True
                            elif not rec.gn_has_primary:
                                m_fb = _GN_FALLBACK_RE.search(val)
                                if m_fb and not rec.gn_gene:
                                    rec.gn_gene = xgmml_sanitize(m_fb.group(1))
                        elif rtype == "kw":
                            m_rp = _KW_RP_RE.search(val)
                            if m_rp:
                                m_eco = _KW_ECO_RE.match(m_rp.group(1))
                                rec.kw_rp = m_eco.group(1) if m_eco else "1"
                        elif rtype == "dr":
                            m_dr = _DR_RE.match(val)
                            if not m_dr:
                                continue
                            dr_type = m_dr.group(1).lower()
                            keyval = re.sub(r"[\.;]*\s*$", "", m_dr.group(2))
                            extra = re.sub(r"[\.;]*\s*$", "", m_dr.group(3))
                            if dr_type in {"pdb", "cazy", "kegg", "string", "patric", "proteomes"}:
                                rec.dr_lists[dr_type].append(xgmml_sanitize(keyval))
                            elif dr_type == "brenda":
                                entry = f"{keyval} {extra}" if extra else keyval
                                rec.dr_lists["brenda"].append(xgmml_sanitize(entry))
                            elif dr_type == "go":
                                digits = re.sub(r"\D", "", keyval)
                                gm = _GO_F_RE.search(extra)
                                if gm:
                                    term = gm.group(1).replace(",", " ")
                                    rec.dr_lists["go"].append(xgmml_sanitize(f"{digits} {term}"))

            flush_current()
    finally:
        if frag_fh is not None:
            frag_fh.__exit__(None, None, None)
        if prot_fh is not None:
            prot_fh.__exit__(None, None, None)

    return written


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Parse UniProt .dat[.gz] files into annotations.tab")
    parser.add_argument(
        "--dat",
        nargs="+",
        required=True,
        help="One or more UniProt .dat or .dat.gz files (streamed sequentially)",
    )
    parser.add_argument("--annotations", required=True, help="Output annotations.tab path")
    parser.add_argument("--fragment-ids", help="Output fragment_ids.list path")
    parser.add_argument("--proteome", help="Optional output proteomes.tab path")
    parser.add_argument("--alphafold", help="Optional AlphaFold accession_ids.csv")
    parser.add_argument("--hmp", help="Optional HMP metadata TSV")
    parser.add_argument("--gdna", help="Optional gDNA taxId list")
    parser.add_argument("--metadata-format", choices=["json", "tab"], default="json")
    parser.add_argument("--pack-json", action="store_true", help="Omit empty keys and use short JSON keys")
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
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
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
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
