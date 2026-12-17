"""Bounded-memory family & clan member counter (total, UniRef50, UniRef90)."""

from __future__ import annotations

import argparse
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Iterator

from .io_utils import open_text_read, open_text_write


def load_clan_map(clan_path: str | Path) -> dict[str, str]:
    """Load Pfam-A.clans.tsv mapping pfam_id -> clan_id."""
    fam_to_clan: dict[str, str] = {}
    with open_text_read(clan_path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                fam_to_clan[parts[0]] = parts[1]
    return fam_to_clan


def _is_sorted_by_col1(path: Path) -> bool:
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    res = subprocess.run(
        ["sort", "-c", "-t", "\t", "-k1,1", str(path)],
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return res.returncode == 0


def _ensure_sorted_uniref(
    uniref_path: str | Path,
    tmpdir: Path,
    sort_mem: str,
) -> Path:
    p = Path(uniref_path)
    if not str(p).lower().endswith(".gz") and _is_sorted_by_col1(p):
        return p

    sorted_ur = tmpdir / "uniref.sorted.tsv"
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    cmd = [
        "sort",
        "-t",
        "\t",
        "-k1,1",
        "-S",
        sort_mem,
        "-T",
        str(tmpdir),
        "-o",
        str(sorted_ur),
    ]
    if str(p).lower().endswith(".gz"):
        with open_text_read(p) as in_fh:
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, env=env, text=True)
            assert proc.stdin is not None
            for line in in_fh:
                proc.stdin.write(line)
            proc.stdin.close()
            ret = proc.wait()
            if ret != 0:
                raise RuntimeError(f"sort on {p} failed with exit {ret}")
    else:
        subprocess.run([*cmd, str(p)], env=env, check=True)
    return sorted_ur


def _iter_uniref(path: Path) -> Iterator[tuple[str, str, str]]:
    with open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            acc = parts[0]
            ur50 = parts[1] if len(parts) > 1 else ""
            ur90 = parts[2] if len(parts) > 2 else ""
            yield acc, ur50, ur90


def _count_distinct_per_key(
    pairs_path: Path,
    tmpdir: Path,
    sort_mem: str,
) -> dict[str, int]:
    """External sort -u on (key, val) and return key -> distinct count."""
    if not pairs_path.exists() or pairs_path.stat().st_size == 0:
        return {}
    sorted_path = tmpdir / f"{pairs_path.name}.uniq"
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    subprocess.run(
        [
            "sort",
            "-t",
            "\t",
            "-k1,1",
            "-k2,2",
            "-u",
            "-S",
            sort_mem,
            "-T",
            str(tmpdir),
            "-o",
            str(sorted_path),
            str(pairs_path),
        ],
        env=env,
        check=True,
    )
    counts: dict[str, int] = {}
    with open(sorted_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            key, _ = line.split("\t", 1)
            counts[key] = counts.get(key, 0) + 1
    return counts


def _stream_join_and_count(
    sorted_acc_fam: Path,
    sorted_uniref: Path | None,
    tmpdir: Path,
    tag: str,
    sort_mem: str,
) -> tuple[dict[str, int], dict[str, int], dict[str, int]]:
    """Join deduplicated (acc, group) against sorted uniref.tab in bounded memory."""
    total_counts: dict[str, int] = {}
    ur50_pairs = tmpdir / f"{tag}.ur50.pairs"
    ur90_pairs = tmpdir / f"{tag}.ur90.pairs"

    ur_iter = _iter_uniref(sorted_uniref) if sorted_uniref is not None else iter(())
    cur_ur = next(ur_iter, None)

    with (
        open(sorted_acc_fam, "rt", encoding="utf-8", errors="replace") as af_fh,
        open(ur50_pairs, "wt", encoding="utf-8", newline="\n") as u50_fh,
        open(ur90_pairs, "wt", encoding="utf-8", newline="\n") as u90_fh,
    ):
        for raw in af_fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            acc, group = line.split("\t", 1)
            # # LEGACY_FIX: off-by-one-family-count — Legacy count_families.pl
            # initialized $counts{$family} = 0 on first encounter without setting
            # %merges, undercounting every family by 1 (and reporting 0 for singletons).
            total_counts[group] = total_counts.get(group, 0) + 1

            while cur_ur is not None and cur_ur[0] < acc:
                cur_ur = next(ur_iter, None)

            if cur_ur is not None and cur_ur[0] == acc:
                _, ur50, ur90 = cur_ur
                # # LEGACY_FIX: empty-uniref-seed-inflation — Legacy Perl inserted
                # "" into $ur50Sizes{$family}/$ur90Sizes{$family} when an accession
                # lacked a UniRef50 or UniRef90 seed, inflating counts by +1.
                if ur50:
                    u50_fh.write(f"{group}\t{ur50}\n")
                if ur90:
                    u90_fh.write(f"{group}\t{ur90}\n")

    ur50_counts = _count_distinct_per_key(ur50_pairs, tmpdir, sort_mem)
    ur90_counts = _count_distinct_per_key(ur90_pairs, tmpdir, sort_mem)
    return total_counts, ur50_counts, ur90_counts


def count_families(
    input_path: str | Path,
    output_path: str | Path,
    table_type: str,
    uniref_path: str | Path | None = None,
    clan_path: str | Path | None = None,
    merge_domain: bool = True,
    append: bool = False,
    tmpdir: str | Path | None = None,
    sort_mem: str = "2G",
) -> int:
    """Compute exact distinct member, UniRef50, and UniRef90 counts per family."""
    fam_to_clan = load_clan_map(clan_path) if clan_path else {}

    with tempfile.TemporaryDirectory(dir=tmpdir) as td:
        td_path = Path(td)
        env = os.environ.copy()
        env["LC_ALL"] = "C"

        # Stream input_path into external sort Processes for family (and clan if applicable)
        fam_sorted = td_path / "fam_acc.sorted"
        clan_sorted = td_path / "clan_acc.sorted"

        fam_sort_cmd = ["sort", "-t", "\t", "-k1,1", "-k2,2"]
        if merge_domain:
            fam_sort_cmd.append("-u")
        fam_sort_cmd.extend(["-S", sort_mem, "-T", str(td_path), "-o", str(fam_sorted)])

        fam_proc = subprocess.Popen(fam_sort_cmd, stdin=subprocess.PIPE, env=env, text=True)
        assert fam_proc.stdin is not None

        clan_proc = None
        if fam_to_clan:
            clan_sort_cmd = [
                "sort",
                "-t",
                "\t",
                "-k1,1",
                "-k2,2",
                "-u",
                "-S",
                sort_mem,
                "-T",
                str(td_path),
                "-o",
                str(clan_sorted),
            ]
            clan_proc = subprocess.Popen(clan_sort_cmd, stdin=subprocess.PIPE, env=env, text=True)
            assert clan_proc.stdin is not None

        has_clan_rows = False
        with open_text_read(input_path) as in_fh:
            for raw in in_fh:
                line = raw.rstrip("\r\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    continue
                family, acc = parts[0], parts[1]
                if not family or not acc:
                    continue
                fam_proc.stdin.write(f"{acc}\t{family}\n")
                if clan_proc is not None and family in fam_to_clan:
                    assert clan_proc.stdin is not None
                    clan_proc.stdin.write(f"{acc}\t{fam_to_clan[family]}\n")
                    has_clan_rows = True

        fam_proc.stdin.close()
        if fam_proc.wait() != 0:
            raise RuntimeError("External sort for family-accession pairs failed")
        if clan_proc is not None:
            assert clan_proc.stdin is not None
            clan_proc.stdin.close()
            if clan_proc.wait() != 0:
                raise RuntimeError("External sort for clan-accession pairs failed")

        sorted_ur = _ensure_sorted_uniref(uniref_path, td_path, sort_mem) if uniref_path else None

        fam_tot, fam_u50, fam_u90 = _stream_join_and_count(
            fam_sorted, sorted_ur, td_path, "fam", sort_mem
        )

        clan_tot: dict[str, int] = {}
        clan_u50: dict[str, int] = {}
        clan_u90: dict[str, int] = {}
        if has_clan_rows:
            clan_tot, clan_u50, clan_u90 = _stream_join_and_count(
                clan_sorted, sorted_ur, td_path, "clan", sort_mem
            )

    rows_written = 0
    mode = "at" if append else "wt"
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    with open(out_p, mode, encoding="utf-8", newline="\n") as out_fh:
        for fam in sorted(fam_tot.keys()):
            out_fh.write(
                f"{table_type}\t{fam}\t{fam_tot[fam]}\t{fam_u50.get(fam, 0)}\t{fam_u90.get(fam, 0)}\n"
            )
            rows_written += 1

        if fam_to_clan:
            all_clans = sorted(set(fam_to_clan.values()))
            for clan in all_clans:
                out_fh.write(
                    f"CLAN\t{clan}\t{clan_tot.get(clan, 0)}\t{clan_u50.get(clan, 0)}\t{clan_u90.get(clan, 0)}\n"
                )
                rows_written += 1

    return rows_written


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Count distinct members & UniRef sizes per family")
    parser.add_argument("--input", required=True, help="Input family TSV (e.g., PFAM.tab)")
    parser.add_argument("--output", required=True, help="Output family_counts.<DB>.tab path")
    parser.add_argument("--type", required=True, help="Family type label (e.g., PFAM, INTERPRO)")
    parser.add_argument("--uniref", help="Optional output/uniref.tab path")
    parser.add_argument("--clans", help="Optional Pfam-A.clans.tsv path")
    parser.add_argument(
        "--no-merge-domain",
        action="store_true",
        help="Count repeated domain hits per accession separately",
    )
    parser.add_argument("--append", action="store_true")
    parser.add_argument("--tmpdir", help="Scratch directory for external sort")
    parser.add_argument("--sort-mem", default="2G", help="Buffer size passed to sort -S")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    count_families(
        input_path=args.input,
        output_path=args.output,
        table_type=args.type,
        uniref_path=args.uniref,
        clan_path=args.clans,
        merge_domain=not args.no_merge_domain,
        append=args.append,
        tmpdir=args.tmpdir,
        sort_mem=args.sort_mem,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
