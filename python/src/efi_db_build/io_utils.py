"""Streaming I/O, XML, JSON, FASTA ID, and XGMML helpers."""

from __future__ import annotations

import contextlib
import gzip
import io
import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any, Iterator, Optional

try:
    import orjson as _orjson
except ImportError:  # pragma: no cover
    _orjson = None

try:
    from lxml import etree as _lxml_etree
except ImportError:  # pragma: no cover
    _lxml_etree = None

import xml.etree.ElementTree as _stdlib_et

_PIGZ_BIN = shutil.which("pigz")


def _is_gzip_path(path: Path) -> bool:
    return path.suffix.lower() in {".gz", ".bgz"}


@contextlib.contextmanager
def open_text_read(path: str | Path, encoding: str = "utf-8") -> Iterator[io.TextIOBase]:
    """Open plain or gzipped text files for streaming line-by-line reads."""
    p = Path(path)
    if _is_gzip_path(p) and _PIGZ_BIN:
        proc = subprocess.Popen(
            [_PIGZ_BIN, "-dc", str(p)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert proc.stdout is not None
        wrapper = io.TextIOWrapper(proc.stdout, encoding=encoding, errors="replace")
        try:
            yield wrapper
        finally:
            try:
                wrapper.close()
            except Exception:
                pass
            stderr_bytes = proc.stderr.read() if proc.stderr else b""
            if proc.stderr:
                proc.stderr.close()
            ret = proc.wait()
            if ret != 0:
                err = stderr_bytes.decode("utf-8", errors="replace").strip()
                raise RuntimeError(f"pigz -dc failed on {p} (exit {ret}): {err}")
    elif _is_gzip_path(p):
        with gzip.open(p, mode="rt", encoding=encoding, errors="replace") as fh:
            yield fh
    else:
        with open(p, mode="rt", encoding=encoding, errors="replace") as fh:
            yield fh


@contextlib.contextmanager
def open_binary_read(path: str | Path) -> Iterator[Any]:
    """Open plain or gzipped files as a binary stream (ideal for XML iterparse)."""
    p = Path(path)
    if _is_gzip_path(p) and _PIGZ_BIN:
        proc = subprocess.Popen(
            [_PIGZ_BIN, "-dc", str(p)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert proc.stdout is not None
        try:
            yield proc.stdout
        finally:
            proc.stdout.close()
            stderr_bytes = proc.stderr.read() if proc.stderr else b""
            if proc.stderr:
                proc.stderr.close()
            ret = proc.wait()
            if ret != 0:
                err = stderr_bytes.decode("utf-8", errors="replace").strip()
                raise RuntimeError(f"pigz -dc failed on {p} (exit {ret}): {err}")
    elif _is_gzip_path(p):
        with gzip.open(p, mode="rb") as fh:
            yield fh
    else:
        with open(p, mode="rb") as fh:
            yield fh


@contextlib.contextmanager
def open_text_write(path: str | Path, encoding: str = "utf-8") -> Iterator[io.TextIOBase]:
    """Open plain or gzipped text files for UTF-8 LF-terminated writes."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if _is_gzip_path(p) and _PIGZ_BIN:
        with open(p, "wb") as raw_out:
            proc = subprocess.Popen(
                [_PIGZ_BIN, "-c"],
                stdin=subprocess.PIPE,
                stdout=raw_out,
                stderr=subprocess.PIPE,
            )
            assert proc.stdin is not None
            wrapper = io.TextIOWrapper(proc.stdin, encoding=encoding, newline="\n")
            try:
                yield wrapper
            finally:
                try:
                    wrapper.flush()
                    wrapper.close()
                except Exception:
                    pass
                stderr_bytes = proc.stderr.read() if proc.stderr else b""
                if proc.stderr:
                    proc.stderr.close()
                ret = proc.wait()
                if ret != 0:
                    err = stderr_bytes.decode("utf-8", errors="replace").strip()
                    raise RuntimeError(f"pigz -c failed on {p} (exit {ret}): {err}")
    elif _is_gzip_path(p):
        with gzip.open(p, mode="wt", encoding=encoding, newline="\n") as fh:
            yield fh
    else:
        with open(p, mode="wt", encoding=encoding, newline="\n") as fh:
            yield fh


def json_dumps_canonical(obj: dict[str, Any]) -> str:
    """Serialize a dict as compact canonical JSON with sorted keys."""
    if _orjson is not None:
        return _orjson.dumps(obj, option=_orjson.OPT_SORT_KEYS).decode("utf-8")
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def strip_xml_ns(tag: str) -> str:
    """Strip '{namespace}' prefix from an ElementTree/lxml tag name."""
    if tag.startswith("{"):
        idx = tag.find("}")
        if idx != -1:
            return tag[idx + 1 :]
    return tag


def iterparse_xml(binary_stream: Any, events: tuple[str, ...] = ("end",)) -> Iterator[tuple[str, Any]]:
    """Streaming XML iterparse using lxml when available, else stdlib ElementTree."""
    if _lxml_etree is not None:
        return iter(_lxml_etree.iterparse(binary_stream, events=events, huge_tree=True))
    return iter(_stdlib_et.iterparse(binary_stream, events=events))


def clear_xml_element(elem: Any) -> None:
    """Release memory for processed XML elements in streaming iterparse."""
    elem.clear()
    if _lxml_etree is not None:
        while elem.getprevious() is not None:
            parent = elem.getparent()
            if parent is None:
                break
            del parent[0]


def xgmml_sanitize(text: str, strip_brackets: bool = False) -> str:
    """Sanitize text for Cytoscape XGMML attributes (replace '&' with 'and').

    Retained intentionally from legacy make_annotations_table.pl because
    downstream Cytoscape XGMML consumers do not tolerate unescaped '&'.
    """
    if not text:
        return text
    out = text.replace("&", "and")
    if strip_brackets:
        out = out.replace("<", "").replace(">", "")
    return out


def extract_fasta_id(
    header_line: str,
    parser: str = "uniprot",
    regex: Optional[str] = None,
) -> str:
    """Extract sequence accession ID from a FASTA header line.

    # LEGACY_FIX: explicit-fasta-accession-parser — Replaces legacy Perl regex
    # m/^\\>.*?([A-Z0-9]+)/ which broke on headers like '>UniRef100_Q6GZX4'
    # (matching 'U') and custom proprietary accessions.
    """
    raw = header_line[1:] if header_line.startswith(">") else header_line
    raw = raw.strip()
    if not raw:
        return ""

    if parser == "regex":
        if not regex:
            raise ValueError("--id-regex is required when --id-parser=regex")
        m = re.search(regex, raw)
        if not m:
            return ""
        return m.group(1) if m.lastindex else m.group(0)

    first_tok = raw.split()[0]
    if parser == "first_token":
        return first_tok

    if parser == "uniprot":
        parts = first_tok.split("|")
        if len(parts) >= 2 and parts[0] in {"sp", "tr"} and parts[1]:
            return parts[1]
        if first_tok.startswith("UniRef") and "_" in first_tok:
            return first_tok.split("_", 1)[1]
        return first_tok

    raise ValueError(f"Unsupported --id-parser '{parser}'")
