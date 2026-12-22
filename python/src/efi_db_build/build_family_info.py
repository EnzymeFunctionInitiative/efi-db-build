"""Build family_info.tab and PFAM_clans.tab via parameterized DB adapters."""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path
from typing import TextIO

from .io_utils import open_text_read, open_text_write

DEFAULT_FAMILY_INFO_DBS = ("PFAM", "INTERPRO", "NCBIFAM")
_INTERPRO_NAME_RE = re.compile(r"^(\w+)\s+(.*)$")


def add_args(parser: argparse.ArgumentParser) -> None:
    """
    Register CLI arguments for building ``family_info.tab`` on a parser.

    Parameters
    ----------
        parser
            Argument parser instance to populate with options
    """
    parser.add_argument(
        "--family-info-dbs",
        default=",".join(DEFAULT_FAMILY_INFO_DBS),
        help="Ordered comma-separated DBs to include (e.g. PFAM,INTERPRO,NCBIFAM,SSF,CATHGENE3D)",
    )
    parser.add_argument(
        "--counts",
        action="append",
        default=[],
        help="DB=PATH mapping to family_counts.<DB>.tab (repeatable)",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output family_info.tab path",
    )
    parser.add_argument(
        "--pfam-clans",
        help="Pfam-A.clans.tsv path",
    )
    parser.add_argument(
        "--out-pfam-clans",
        help="Optional output PFAM_clans.tab path",
    )
    parser.add_argument(
        "--interpro-short",
        help="InterPro short_names.dat path",
    )
    parser.add_argument(
        "--interpro-long",
        help="InterPro names.dat path",
    )
    parser.add_argument(
        "--ncbifam-meta",
        help="Optional NCBIFAM/TIGRFAM metadata TSV path",
    )
    parser.add_argument(
        "--extra-meta",
        action="append",
        default=[],
        help="Optional DB=PATH metadata TSV (id, short_name[, long_name])",
    )
    parser.add_argument(
        "--match-names",
        help="Optional match_names.tsv harvested from match_complete.xml",
    )


def create_parser() -> argparse.ArgumentParser:
    """Create and configure the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Build 6-column family_info.tab and PFAM_clans.tab",
    )
    add_args(parser)
    return parser


def _validate_and_normalize_kv(
    items: list[str],
    flag_name: str,
) -> tuple[list[str], bool]:
    """Validate repeatable DB=PATH CLI items and normalize valid file paths."""
    normalized: list[str] = []
    had_error = False

    for item in items:
        if "=" not in item:
            print(f"Error: {flag_name} expected DB=PATH, got '{item}'", file=sys.stderr)
            had_error = True
            continue

        raw_db, raw_path = item.split("=", 1)
        db = raw_db.strip().upper()
        path = raw_path.strip()

        if not db or not path:
            print(
                f"Error: {flag_name} expected non-empty DB=PATH, got '{item}'",
                file=sys.stderr,
            )
            had_error = True
            continue

        if not os.path.isfile(path):
            print(f"Error: {flag_name} file not found for {db}: {path}", file=sys.stderr)
            had_error = True
            continue

        normalized.append(f"{db}={os.path.abspath(path)}")

    return normalized, had_error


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

    norm_counts, counts_err = _validate_and_normalize_kv(args.counts, "--counts")
    if counts_err:
        fail = True

    norm_extra, extra_err = _validate_and_normalize_kv(args.extra_meta, "--extra-meta")
    if extra_err:
        fail = True

    optional_input_flags = (
        ("pfam_clans", "--pfam-clans"),
        ("interpro_short", "--interpro-short"),
        ("interpro_long", "--interpro-long"),
        ("ncbifam_meta", "--ncbifam-meta"),
        ("match_names", "--match-names"),
    )
    for attr, flag in optional_input_flags:
        val = getattr(args, attr)
        if val is not None and not os.path.isfile(val):
            print(f"Error: {flag} file not found: {val}", file=sys.stderr)
            fail = True

    if fail:
        sys.exit(1)

    args.counts = norm_counts
    args.extra_meta = norm_extra
    args.out = os.path.abspath(args.out)

    if args.out_pfam_clans is not None:
        args.out_pfam_clans = os.path.abspath(args.out_pfam_clans)

    for attr, _flag in optional_input_flags:
        val = getattr(args, attr)
        if val is not None:
            setattr(args, attr, os.path.abspath(val))

    return args


def load_family_counts(path: str | Path) -> dict[str, tuple[int, int, int]]:
    """
    Load a 5-column ``family_counts.<DB>.tab`` file.

    Parameters
    ----------
        path
            Path to the ``family_counts.<DB>.tab`` file

    Returns
    -------
        Mapping of ``family_id -> (total_count, uniref50_count, uniref90_count)``
    """
    counts: dict[str, tuple[int, int, int]] = {}

    with open_text_read(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 2:
                continue

            fam = parts[1]
            tot = int(parts[2]) if len(parts) > 2 and parts[2] else 0
            u50 = int(parts[3]) if len(parts) > 3 and parts[3] else 0
            u90 = int(parts[4]) if len(parts) > 4 and parts[4] else 0
            counts[fam] = (tot, u50, u90)

    return counts


def load_match_names(path: str | Path) -> dict[str, dict[str, str]]:
    """
    Load generalized ``match_names.tsv`` fallback descriptions.

    Parameters
    ----------
        path
            Path to ``match_names.tsv`` (``db_type``, ``family_id``, ``match_name``)

    Returns
    -------
        Nested dictionary ``db_type -> {family_id -> match_name}``
    """
    names: dict[str, dict[str, str]] = {}

    with open_text_read(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue

            parts = line.split("\t", 2)
            if len(parts) < 3:
                continue

            db_type, fam, mname = parts[0].upper(), parts[1], parts[2]
            if db_type and fam and mname:
                names.setdefault(db_type, {})[fam] = mname

    return names


def load_pfam_clans_meta(
    path: str | Path,
) -> tuple[dict[str, tuple[str, str]], dict[str, str], list[tuple[str, str]]]:
    """
    Parse ``Pfam-A.clans.tsv`` into family names, clan short names, and Pfam-clan pairs.

    Parameters
    ----------
        path
            Path to ``Pfam-A.clans.tsv[.gz]``

    Returns
    -------
        Dictionary mapping ``pfam_id -> (short_name, long_name)``
        Dictionary mapping ``clan_id -> clan_short_name``
        Ordered list of ``(pfam_id, clan_id)`` tuples
    """
    pfams: dict[str, tuple[str, str]] = {}
    clans: dict[str, str] = {}
    pairs: list[tuple[str, str]] = []

    with open_text_read(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue

            parts = line.split("\t")
            pfam = parts[0] if len(parts) > 0 else ""
            clan = parts[1] if len(parts) > 1 else ""
            clan_short = parts[2] if len(parts) > 2 else ""
            short_name = parts[3] if len(parts) > 3 else ""
            long_name = parts[4] if len(parts) > 4 else ""

            if pfam:
                pfams[pfam] = (short_name, long_name)
                pairs.append((pfam, clan))
            if clan:
                clans[clan] = clan_short

    return pfams, clans, pairs


def load_interpro_names(
    short_path: str | Path,
    long_path: str | Path,
) -> dict[str, tuple[str, str]]:
    """
    Parse InterPro ``short_names.dat`` and ``names.dat``.

    # LEGACY_FIX: no-backslash-quote-escape — Legacy create_family_info.pl
    # replaced ' with \\' (leftover from old SQL INSERTs), polluting raw TSV
    # loaded via LOAD DATA LOCAL INFILE with literal backslashes.

    Parameters
    ----------
        short_path
            Path to InterPro ``short_names.dat``
        long_path
            Path to InterPro ``names.dat``

    Returns
    -------
        Dictionary mapping ``interpro_id -> (short_name, long_name)``
    """
    shorts: dict[str, str] = {}
    longs: dict[str, str] = {}

    with open_text_read(short_path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            m = _INTERPRO_NAME_RE.match(line)
            if m:
                shorts[m.group(1)] = m.group(2)

    with open_text_read(long_path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            m = _INTERPRO_NAME_RE.match(line)
            if m:
                longs[m.group(1)] = m.group(2)

    out: dict[str, tuple[str, str]] = {}
    for fam in sorted(set(shorts.keys()) | set(longs.keys())):
        out[fam] = (shorts.get(fam, fam), longs.get(fam, fam))

    return out


def _add_pgap_row(
    cols: list[str],
    col_idx: dict[str, int],
    meta: dict[str, tuple[str, str]],
) -> None:
    """Insert one NCBI ``hmm_PGAP.tsv`` header-mapped row into ``meta``."""
    acc = ""
    for key in ("accession", "hmm_accession", "target_accession"):
        if key in col_idx and col_idx[key] < len(cols):
            acc = cols[col_idx[key]].strip()
            if acc:
                break
    if not acc:
        return

    short_n = ""
    for key in ("label", "short_name", "gene_symbol", "name"):
        if key in col_idx and col_idx[key] < len(cols):
            short_n = cols[col_idx[key]].strip()
            if short_n:
                break

    long_n = ""
    for key in ("product_name", "description", "long_name", "name"):
        if key in col_idx and col_idx[key] < len(cols):
            long_n = cols[col_idx[key]].strip()
            if long_n:
                break

    if not short_n:
        short_n = long_n or acc
    if not long_n:
        long_n = short_n or acc

    meta[acc] = (short_n, long_n)


def load_ncbifam_meta(path: str | Path) -> dict[str, tuple[str, str]]:
    """
    Load NCBIFAM/TIGRFAM metadata TSV (``hmm_PGAP.tsv``, ``tigrfams.txt``, or simple TSV).

    Supports:
      - 2/3-col simple TSV: ``(family_id, short_name[, long_name])``
      - Legacy ``tigrfams.txt``: ``family_id`` in col 0, description in col 6
      - NCBI ``hmm_PGAP.tsv``: header with ``accession``, ``label``/``name``, ``product_name``

    Parameters
    ----------
        path
            Path to NCBIFAM or legacy TIGRFAM metadata TSV

    Returns
    -------
        Dictionary mapping ``family_id -> (short_name, long_name)``
    """
    meta: dict[str, tuple[str, str]] = {}

    with open_text_read(path) as fh:
        first = next(fh, None)
        if first is None:
            return meta

        first_stripped = first.rstrip("\r\n")
        header_cols = [c.lstrip("#").strip().lower() for c in first_stripped.split("\t")]
        is_pgap_header = any(
            k in header_cols
            for k in ("accession", "product_name", "label", "hmm_accession")
        )

        if is_pgap_header:
            col_idx = {name: i for i, name in enumerate(header_cols)}
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line or line.startswith("#"):
                    continue
                _add_pgap_row(line.split("\t"), col_idx, meta)
        else:
            # Handle legacy tigrfams.txt (col 0 = id, col 6 = desc) or simple 2-3 col TSV
            lines_to_parse: list[str] = []
            # Skip non-accession header lines on legacy TIGRFAM dumps
            if re.match(r"^(TIGR|NF)\d+", first_stripped):
                lines_to_parse.append(first_stripped)

            for raw in fh:
                line = raw.rstrip("\r\n")
                if line and not line.startswith("#"):
                    lines_to_parse.append(line)

            for line in lines_to_parse:
                cols = line.split("\t")
                if len(cols) >= 7 and cols[0] and cols[6]:
                    meta[cols[0].strip()] = (cols[6].strip(), cols[6].strip())
                elif len(cols) >= 3 and cols[0]:
                    meta[cols[0].strip()] = (
                        cols[1].strip() or cols[0],
                        cols[2].strip() or cols[1].strip() or cols[0],
                    )
                elif len(cols) >= 2 and cols[0]:
                    meta[cols[0].strip()] = (
                        cols[1].strip() or cols[0],
                        cols[1].strip() or cols[0],
                    )

    return meta


def load_generic_meta(path: str | Path) -> dict[str, tuple[str, str]]:
    """
    Load generic 2- or 3-column metadata TSV: ``family_id, short_name[, long_name]``.

    Parameters
    ----------
        path
            Path to custom family metadata TSV

    Returns
    -------
        Dictionary mapping ``family_id -> (short_name, long_name)``
    """
    meta: dict[str, tuple[str, str]] = {}

    with open_text_read(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue

            cols = line.split("\t")
            if len(cols) >= 3 and cols[0]:
                meta[cols[0]] = (cols[1] or cols[0], cols[2] or cols[1] or cols[0])
            elif len(cols) >= 2 and cols[0]:
                meta[cols[0]] = (cols[1] or cols[0], cols[1] or cols[0])

    return meta


def _emit_db_rows(
    out_fh: TextIO,
    counts: dict[str, tuple[int, int, int]],
    names_meta: dict[str, tuple[str, str]],
    match_fallback: dict[str, str],
    extra_clans: dict[str, str] | None = None,
) -> int:
    """
    Write 6-column ``family_info`` rows for a single database using fallback resolution.

    Parameters
    ----------
        out_fh
            Writable stream for ``family_info.tab``
        counts
            Per-family member and UniRef size counts for the database
        names_meta
            Primary metadata ``(short_name, long_name)`` mapping
        match_fallback
            Fallback description map from ``match_names.tsv``
        extra_clans
            Optional Pfam clan short-name map

    Returns
    -------
        Number of 6-column rows written for this database
    """
    remaining = dict(counts)
    written = 0

    # 1. Emit families present in dedicated database metadata first (sorted)
    for fam in sorted(names_meta.keys()):
        short_n, long_n = names_meta[fam]
        tot, u50, u90 = remaining.pop(fam, (0, 0, 0))
        out_fh.write(f"{fam}\t{short_n}\t{long_n}\t{tot}\t{u50}\t{u90}\n")
        written += 1

    # 2. Emit Pfam clans when present
    if extra_clans:
        for clan in sorted(extra_clans.keys()):
            if not clan:
                continue
            tot, u50, u90 = remaining.pop(clan, (0, 0, 0))
            out_fh.write(f"{clan}\t{extra_clans[clan]}\t\t{tot}\t{u50}\t{u90}\n")
            written += 1

    # 3. Resolve any remaining counted families via match_names.tsv or ID fallback
    for fam in sorted(remaining.keys()):
        tot, u50, u90 = remaining[fam]
        mname = match_fallback.get(fam, "")
        short_n = mname if mname else fam
        long_n = mname if mname else fam
        out_fh.write(f"{fam}\t{short_n}\t{long_n}\t{tot}\t{u50}\t{u90}\n")
        written += 1

    return written


def build_family_info(
    family_info_dbs: list[str],
    counts_by_db: dict[str, str | Path],
    output_family_info: str | Path,
    pfam_clans_tsv: str | Path | None = None,
    output_pfam_clans: str | Path | None = None,
    interpro_short: str | Path | None = None,
    interpro_long: str | Path | None = None,
    ncbifam_meta: str | Path | None = None,
    extra_meta_by_db: dict[str, str | Path] | None = None,
    match_names_tsv: str | Path | None = None,
) -> int:
    """
    Build 6-column ``family_info.tab`` (and optional ``PFAM_clans.tab``).

    # LEGACY_FIX: ncbifam-6-columns-and-fallback — Legacy processTigrfams() emitted
    # 8 columns instead of 6 and produced a 0-byte file when tigrfams.txt was absent.
    # Here NCBIFAM (and any DB in --family-info-dbs such as SSF or CATHGENE3D)
    # resolves descriptions via external meta -> match_names.tsv -> ID fallback
    # and always emits exactly 6 columns.

    Parameters
    ----------
        family_info_dbs
            Ordered list of family database keys to include
        counts_by_db
            Mapping of uppercase DB key to ``family_counts.<DB>.tab`` path
        output_family_info
            Destination ``family_info.tab`` path
        pfam_clans_tsv
            Optional ``Pfam-A.clans.tsv`` path
        output_pfam_clans
            Optional destination ``PFAM_clans.tab`` path
        interpro_short
            Optional InterPro ``short_names.dat`` path
        interpro_long
            Optional InterPro ``names.dat`` path
        ncbifam_meta
            Optional NCBIFAM/TIGRFAM metadata TSV path
        extra_meta_by_db
            Optional ``db -> metadata_tsv`` map overriding or extending DB names
        match_names_tsv
            Optional ``match_names.tsv`` fallback path from ``parse_match_complete``

    Returns
    -------
        Total number of rows written to ``family_info.tab``
    """
    match_names = load_match_names(match_names_tsv) if match_names_tsv else {}
    extra_meta_by_db = extra_meta_by_db or {}

    pfam_names: dict[str, tuple[str, str]] = {}
    pfam_clans: dict[str, str] = {}
    if pfam_clans_tsv:
        pfam_names, pfam_clans, pfam_clan_pairs = load_pfam_clans_meta(pfam_clans_tsv)
        if output_pfam_clans:
            with open_text_write(output_pfam_clans) as pcfh:
                for pfam_id, clan_id in pfam_clan_pairs:
                    pcfh.write(f"{pfam_id}\t{clan_id}\n")

    interpro_names: dict[str, tuple[str, str]] = {}
    if interpro_short and interpro_long:
        interpro_names = load_interpro_names(interpro_short, interpro_long)

    ncbi_names: dict[str, tuple[str, str]] = {}
    if ncbifam_meta:
        ncbi_names = load_ncbifam_meta(ncbifam_meta)

    total_written = 0

    with open_text_write(output_family_info) as out_fh:
        for raw_db in family_info_dbs:
            db = raw_db.strip().upper()
            if not db:
                continue

            counts = load_family_counts(counts_by_db[db]) if db in counts_by_db else {}
            fallback = match_names.get(db, {})

            if db in extra_meta_by_db:
                meta = load_generic_meta(extra_meta_by_db[db])
                clans = None
            elif db == "PFAM":
                meta = pfam_names
                clans = pfam_clans
            elif db == "INTERPRO":
                meta = interpro_names
                clans = None
            elif db in {"NCBIFAM", "TIGRFAM", "TIGRFAMS"}:
                meta = ncbi_names
                clans = None
                fallback = (
                    match_names.get("NCBIFAM", {}) or match_names.get("TIGRFAM", {})
                )
            else:
                meta = {}
                clans = None

            total_written += _emit_db_rows(
                out_fh,
                counts,
                meta,
                fallback,
                extra_clans=clans,
            )

    return total_written


def _parse_kv_pairs(items: list[str]) -> dict[str, str]:
    """Parse ``DB=PATH`` CLI strings into an uppercase-keyed path mapping."""
    out: dict[str, str] = {}

    for item in items:
        if "=" not in item:
            raise ValueError(f"Expected DB=PATH argument, got '{item}'")
        k, v = item.split("=", 1)
        out[k.strip().upper()] = v.strip()

    return out


def main(argv: list[str] | None = None) -> int:
    """
    Parse CLI arguments and generate ``family_info.tab`` and ``PFAM_clans.tab``.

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

    dbs = [d.strip().upper() for d in args.family_info_dbs.split(",") if d.strip()]
    counts_map = _parse_kv_pairs(args.counts)
    extra_meta = _parse_kv_pairs(args.extra_meta)

    build_family_info(
        family_info_dbs=dbs,
        counts_by_db=counts_map,
        output_family_info=args.out,
        pfam_clans_tsv=args.pfam_clans,
        output_pfam_clans=args.out_pfam_clans,
        interpro_short=args.interpro_short,
        interpro_long=args.interpro_long,
        ncbifam_meta=args.ncbifam_meta,
        extra_meta_by_db=extra_meta,
        match_names_tsv=args.match_names,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
