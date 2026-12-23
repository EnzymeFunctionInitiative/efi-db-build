"""Streaming I/O, XML, JSON, FASTA ID, and XGMML helpers."""

from __future__ import annotations

import contextlib
import gzip
import io
import json
import re
import shutil
import subprocess
import xml.etree.ElementTree as _stdlib_et
from collections.abc import Iterator
from pathlib import Path
from typing import Any

try:
    from lxml import etree as _lxml_etree
except ImportError:  # pragma: no cover
    _lxml_etree = None

try:
    import orjson as _orjson
except ImportError:  # pragma: no cover
    _orjson = None

_PIGZ_BIN = shutil.which("pigz")


def _is_gzip_path(path: Path) -> bool:
    return path.suffix.lower() in {".gz", ".bgz"}


@contextlib.contextmanager
def open_text_read(
    path: str | Path,
    encoding: str = "utf-8",
) -> Iterator[io.TextIOBase]:
    """
    Open plain or gzipped text files for streaming line-by-line reads.

    Parameters
    ----------
        path
            Path to a plain-text or gzipped input file
        encoding
            Character encoding used when decoding the text stream

    Returns
    -------
        Context-managed readable text stream
    """
    p = Path(path)

    if _is_gzip_path(p) and _PIGZ_BIN:
        # Prefer pigz when available so multi-GB .dat.gz/.xml.gz files decompress off-thread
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
    """
    Open plain or gzipped files as a binary stream (ideal for XML iterparse).

    Parameters
    ----------
        path
            Path to a plain or gzipped binary input file

    Returns
    -------
        Context-managed readable binary stream
    """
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
def open_text_write(
    path: str | Path,
    encoding: str = "utf-8",
) -> Iterator[io.TextIOBase]:
    """
    Open plain or gzipped text files for UTF-8 LF-terminated writes.

    Parameters
    ----------
        path
            Destination file path (parent directories are created automatically)
        encoding
            Character encoding used when writing text

    Returns
    -------
        Context-managed writable text stream
    """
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
    """
    Serialize a dictionary as compact canonical JSON with sorted keys.

    Parameters
    ----------
        obj
            Mapping to serialize to a single-line JSON string

    Returns
    -------
        Compact JSON string with sorted keys and no whitespace separators
    """
    if _orjson is not None:
        return _orjson.dumps(obj, option=_orjson.OPT_SORT_KEYS).decode("utf-8")

    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def strip_xml_ns(tag: str) -> str:
    """
    Strip a '{namespace}' prefix from an ElementTree or lxml tag name.

    Parameters
    ----------
        tag
            Raw XML tag name possibly prefixed with a Clark-notation namespace

    Returns
    -------
        Local element name without namespace URI
    """
    if tag.startswith("{"):
        idx = tag.find("}")
        if idx != -1:
            return tag[idx + 1 :]

    return tag


def iterparse_xml(
    binary_stream: Any,
    events: tuple[str, ...] = ("end",),
) -> Iterator[tuple[str, Any]]:
    """
    Stream XML parser events using lxml when available, else stdlib ElementTree.

    Parameters
    ----------
        binary_stream
            Open readable binary stream positioned at XML document start
        events
            ElementTree event names to yield

    Returns
    -------
        Iterator of (event, element) pairs
    """
    if _lxml_etree is not None:
        return iter(_lxml_etree.iterparse(binary_stream, events=events, huge_tree=True))

    return iter(_stdlib_et.iterparse(binary_stream, events=events))


def clear_xml_element(elem: Any, root: Any | None = None) -> None:
    """
    Release memory for processed XML elements during streaming iterparse.

    Parameters
    ----------
        elem
            Processed XML element whose children and preceding siblings can be freed
        root
            Optional root XML element cleared under stdlib ElementTree so completed
            top-level children do not accumulate in RAM
    """
    elem.clear()

    if _lxml_etree is not None and hasattr(elem, "getprevious"):
        # Prune already-consumed sibling elements in lxml to keep RAM flat on multi-GB XML
        while elem.getprevious() is not None:
            parent = elem.getparent()
            if parent is None:
                break
            del parent[0]
    elif root is not None:
        # Stdlib ElementTree lacks parent pointers; clear root's child list so finished
        # top-level elements do not accumulate in RAM (never called on lxml, where
        # root.clear() would destroy buffered sibling nodes)
        root.clear()


def xgmml_sanitize(text: str, strip_brackets: bool = False) -> str:
    """
    Sanitize text for Cytoscape XGMML attributes (replace '&' with 'and').

    Retained intentionally from legacy make_annotations_table.pl because
    downstream Cytoscape XGMML consumers do not tolerate unescaped '&'.

    Parameters
    ----------
        text
            Raw metadata attribute string
        strip_brackets
            When True, also strip '<' and '>' characters

    Returns
    -------
        Sanitized string safe for downstream XGMML emission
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
    regex: str | None = None,
) -> str:
    """
    Extract sequence accession ID from a FASTA header line.

    # LEGACY_FIX: explicit-fasta-accession-parser — Replaces legacy Perl regex
    # m/^\\>.*?([A-Z0-9]+)/ which broke on headers like '>UniRef100_Q6GZX4'
    # (matching 'U') and custom proprietary accessions.

    Parameters
    ----------
        header_line
            FASTA header line (with or without leading '>')
        parser
            Header ID extraction strategy ("uniprot", "first_token", or "regex")
        regex
            Regular expression with optional capture group when parser="regex"

    Returns
    -------
        Extracted sequence accession string, or empty string if unmatched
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
