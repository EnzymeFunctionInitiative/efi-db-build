"""Reusable LMDB-backed on-disk key-value store for bounded-memory lookups."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Iterator
from pathlib import Path

import lmdb

from .io_utils import open_text_read

_DEFAULT_MAP_SIZE = 64 * 1024**3
_DEFAULT_BATCH_SIZE = 100_000
_DEFAULT_SORT_THRESHOLD_BYTES = 50 * 1024 * 1024
_DEFAULT_SORT_BUFFER_SIZE = "512M"


def _resolve_temp_dir(temp_dir: str | Path | None) -> str | None:
    """
    Resolve scratch base directory for temporary sort and LMDB files.

    Prefers an explicit directory argument, then Nextflow's scratch working
    directory (``NXF_TASK_WORKDIR``), then ``TMPDIR``.

    Parameters
    ----------
        temp_dir
            Explicit scratch directory override, if provided

    Returns
    -------
        Resolved directory path string or None for OS default
    """
    if temp_dir is not None:
        return str(temp_dir)

    return os.environ.get("NXF_TASK_WORKDIR") or os.environ.get("TMPDIR") or None


def _resolve_sort_parallel(sort_parallel: int | None) -> int:
    """
    Resolve bounded GNU sort thread count respecting Slurm CPU allocation.

    Parameters
    ----------
        sort_parallel
            Explicit thread count override, or None to infer from Slurm

    Returns
    -------
        Positive integer thread count for ``sort --parallel``
    """
    if sort_parallel is not None:
        if sort_parallel < 1:
            raise ValueError("sort_parallel must be >= 1")
        return sort_parallel

    raw_cpus = os.environ.get("SLURM_CPUS_PER_TASK", "")
    if raw_cpus:
        try:
            n = int(raw_cpus)
            if n >= 1:
                return min(n, 4)
        except ValueError:
            pass

    return 2


def _iter_sorted_bytes_last_wins(
    pairs: Iterable[tuple[str, str]],
) -> Iterator[tuple[bytes, bytes]]:
    """
    Yield UTF-8 encoded (key, value) pairs, keeping the last value per key.

    Parameters
    ----------
        pairs
            Pre-sorted iterable of ``(key, value)`` string pairs

    Returns
    -------
        Iterator of deduplicated UTF-8 encoded ``(key_bytes, val_bytes)`` pairs
    """
    has_pending = False
    pending_k = b""
    pending_v = b""

    for key, val in pairs:
        if not key:
            continue
        k_b = key.encode("utf-8")
        v_b = val.encode("utf-8")
        if has_pending and k_b != pending_k:
            yield pending_k, pending_v
        pending_k = k_b
        pending_v = v_b
        has_pending = True

    if has_pending:
        yield pending_k, pending_v


def _iter_encoded_pairs(
    pairs: Iterable[tuple[str, str]],
) -> Iterator[tuple[bytes, bytes]]:
    """Yield UTF-8 encoded (key, value) pairs, skipping empty keys."""
    for key, val in pairs:
        if not key:
            continue
        yield key.encode("utf-8"), val.encode("utf-8")


def _write_batch(
    env: lmdb.Environment,
    batch: list[tuple[bytes, bytes]],
    *,
    append: bool,
) -> None:
    """
    Commit one batch into LMDB inside a write transaction.

    Parameters
    ----------
        env
            Open LMDB environment
        batch
            List of encoded ``(key_bytes, val_bytes)`` pairs to write
        append
            When True, use monotonic ``cursor.put(..., append=True)``
    """
    with env.begin(write=True) as txn:
        if append:
            cursor = txn.cursor()
            for k_b, v_b in batch:
                cursor.put(k_b, v_b, append=True)
        else:
            for k_b, v_b in batch:
                txn.put(k_b, v_b)


def _iter_delimited_lines(
    lines: Iterable[str],
    *,
    key_col: int,
    val_col: int,
    delimiter: str,
    min_cols: int,
) -> Iterator[tuple[str, str]]:
    """
    Extract ``(key, value)`` pairs from delimited text lines.

    Parameters
    ----------
        lines
            Iterable of raw text lines
        key_col
            0-based index of the key column
        val_col
            0-based index of the value column
        delimiter
            Single-character field delimiter
        min_cols
            Minimum required number of columns per non-empty row

    Returns
    -------
        Iterator of non-empty ``(key, value)`` string tuples
    """
    for raw in lines:
        line = raw.rstrip("\r\n")
        if not line:
            continue

        parts = line.split(delimiter)
        if len(parts) < min_cols:
            continue

        key = parts[key_col]
        if key:
            yield key, parts[val_col]


def _iter_externally_sorted_delimited(
    path: Path,
    *,
    key_col: int,
    val_col: int,
    delimiter: str,
    min_cols: int,
    sort_tmp_dir: Path,
    sort_buffer_size: str = _DEFAULT_SORT_BUFFER_SIZE,
    sort_parallel: int | None = None,
) -> Iterator[tuple[str, str]]:
    """
    Stream lines ordered stably by key column via GNU/POSIX sort.

    Parameters
    ----------
        path
            Input delimited text file path
        key_col
            0-based index of the key column
        val_col
            0-based index of the value column
        delimiter
            Single-character field delimiter
        min_cols
            Minimum required number of columns per row
        sort_tmp_dir
            Scratch directory passed to ``sort -T`` and ``TMPDIR``
        sort_buffer_size
            Memory buffer size string passed to ``sort -S``
        sort_parallel
            Optional ``sort --parallel`` thread count on Linux

    Returns
    -------
        Iterator of stably sorted ``(key, value)`` pairs
    """
    sort_bin = shutil.which("sort")
    if not sort_bin:
        raise RuntimeError("External 'sort' binary not found on PATH")

    sort_tmp_dir.mkdir(parents=True, exist_ok=True)
    col_spec = f"{key_col + 1},{key_col + 1}"

    env = os.environ.copy()
    env["LC_ALL"] = "C"
    env["TMPDIR"] = str(sort_tmp_dir)

    cmd = [
        sort_bin,
        "-t",
        delimiter,
        "-k",
        col_spec,
        "-s",
        "-T",
        str(sort_tmp_dir),
        "-S",
        sort_buffer_size,
    ]
    if sys.platform.startswith("linux"):
        cmd.append(f"--parallel={_resolve_sort_parallel(sort_parallel)}")
    cmd.append(str(path))

    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
        env=env,
    )
    assert proc.stdout is not None
    completed = False

    try:
        yield from _iter_delimited_lines(
            proc.stdout,
            key_col=key_col,
            val_col=val_col,
            delimiter=delimiter,
            min_cols=min_cols,
        )
        completed = True
    finally:
        proc.stdout.close()
        stderr_txt = proc.stderr.read() if proc.stderr else ""
        if proc.stderr:
            proc.stderr.close()
        if not completed and proc.poll() is None:
            proc.kill()

        ret = proc.wait()
        if completed and ret != 0:
            raise RuntimeError(f"LC_ALL=C sort failed on {path} (exit {ret}): {stderr_txt.strip()}")


class LmdbKVStore:
    """
    Read-optimized on-disk LMDB key-value store backed by a temporary directory.

    Parameters
    ----------
        tmpdir
            TemporaryDirectory owning the LMDB database directory
        env
            Open read/write LMDB Environment handle
    """

    def __init__(
        self,
        tmpdir: tempfile.TemporaryDirectory[str],
        env: lmdb.Environment,
    ) -> None:
        self._tmpdir = tmpdir
        self._env: lmdb.Environment | None = env
        self._rtxn: lmdb.Transaction | None = env.begin(write=False, buffers=False)
        self._closed = False

    def __enter__(self) -> LmdbKVStore:
        return self

    def __exit__(self, exc_type: object, exc: object, tb: object) -> None:
        self.close()

    def close(self) -> None:
        """Close the read transaction, LMDB environment, and temporary directory."""
        if self._closed:
            return

        self._closed = True

        try:
            if self._rtxn is not None:
                self._rtxn.abort()
                self._rtxn = None
        finally:
            try:
                if self._env is not None:
                    self._env.close()
                    self._env = None
            finally:
                self._tmpdir.cleanup()

    def get(self, key: str, default: str = "") -> str:
        """
        Return stored string value for ``key`` or ``default`` if absent.

        Parameters
        ----------
            key
                Lookup key string
            default
                Fallback value returned when ``key`` is empty or absent

        Returns
        -------
            Stored UTF-8 string value or ``default``
        """
        if not key or self._rtxn is None:
            return default

        raw = self._rtxn.get(key.encode("utf-8"))
        if raw is None:
            return default

        return raw.decode("utf-8")

    def __contains__(self, key: object) -> bool:
        if not isinstance(key, str) or not key or self._rtxn is None:
            return False

        return self._rtxn.get(key.encode("utf-8")) is not None

    @classmethod
    def from_pairs(
        cls,
        pairs: Iterable[tuple[str, str]],
        *,
        map_size: int = _DEFAULT_MAP_SIZE,
        batch_size: int = _DEFAULT_BATCH_SIZE,
        sorted_keys: bool = False,
        temp_dir: str | Path | None = None,
    ) -> LmdbKVStore:
        """
        Build an LMDB key-value store from an iterable of ``(key, value)`` pairs.

        Parameters
        ----------
            pairs
                Iterable of ``(key, value)`` string pairs
            map_size
                Initial LMDB virtual map size in bytes (doubled dynamically on full)
            batch_size
                Number of entries committed per write transaction
            sorted_keys
                When True, stream via ``append=True`` and keep last value per key
            temp_dir
                Scratch directory override for the temporary LMDB directory

        Returns
        -------
            Open read-ready ``LmdbKVStore`` instance
        """
        if batch_size <= 0:
            raise ValueError("batch_size must be positive")

        dir_arg = _resolve_temp_dir(temp_dir)
        tmpdir = tempfile.TemporaryDirectory(prefix="efi_lmdb_", dir=dir_arg)
        env: lmdb.Environment | None = None

        try:
            db_dir = Path(tmpdir.name) / "db"
            db_dir.mkdir(parents=True, exist_ok=True)
            cur_map_size = map_size
            env = lmdb.open(
                str(db_dir),
                map_size=cur_map_size,
                subdir=True,
                sync=False,
                metasync=False,
                writemap=False,
                lock=False,
                max_dbs=0,
            )

            encoded_iter = (
                _iter_sorted_bytes_last_wins(pairs)
                if sorted_keys
                else _iter_encoded_pairs(pairs)
            )

            def flush_with_resize(batch: list[tuple[bytes, bytes]]) -> None:
                nonlocal cur_map_size
                while True:
                    try:
                        _write_batch(env, batch, append=sorted_keys)
                        return
                    except lmdb.MapFullError:
                        cur_map_size *= 2
                        env.set_mapsize(cur_map_size)

            batch: list[tuple[bytes, bytes]] = []
            for item in encoded_iter:
                batch.append(item)
                if len(batch) >= batch_size:
                    flush_with_resize(batch)
                    batch.clear()

            if batch:
                flush_with_resize(batch)
                batch.clear()

            env.sync()
            return cls(tmpdir, env)
        except Exception:
            if env is not None:
                env.close()
            tmpdir.cleanup()
            raise

    @classmethod
    def from_delimited_file(
        cls,
        path: str | Path,
        *,
        key_col: int = 0,
        val_col: int = 1,
        delimiter: str = ",",
        min_cols: int | None = None,
        sort_threshold_bytes: int = _DEFAULT_SORT_THRESHOLD_BYTES,
        sort_buffer_size: str = _DEFAULT_SORT_BUFFER_SIZE,
        sort_parallel: int | None = None,
        map_size: int = _DEFAULT_MAP_SIZE,
        batch_size: int = _DEFAULT_BATCH_SIZE,
        temp_dir: str | Path | None = None,
    ) -> LmdbKVStore:
        """
        Build an LMDB key-value store from a delimited text or gzipped file.

        Uses external ``LC_ALL=C sort`` + monotonic ``append=True`` inserts for
        large uncompressed inputs to avoid B-tree page splits in RAM.

        Parameters
        ----------
            path
                Input CSV/TSV (plain or gzipped) file path
            key_col
                0-based key column index
            val_col
                0-based value column index
            delimiter
                Single-character field delimiter
            min_cols
                Minimum column count required per non-empty line
            sort_threshold_bytes
                File size threshold above which external sort is used
            sort_buffer_size
                Memory buffer limit passed to ``sort -S``
            sort_parallel
                Optional thread limit passed to ``sort --parallel``
            map_size
                Initial LMDB map size in bytes
            batch_size
                Write transaction batch size
            temp_dir
                Scratch directory override for sort and LMDB temp files

        Returns
        -------
            Open read-ready ``LmdbKVStore`` instance
        """
        if len(delimiter) != 1:
            raise ValueError("delimiter must be a single character")
        if key_col < 0 or val_col < 0:
            raise ValueError("key_col and val_col must be non-negative")

        src = Path(path)
        req_cols = min_cols if min_cols is not None else max(key_col, val_col) + 1
        is_compressed = src.suffix.lower() in {".gz", ".bgz"}
        use_external_sort = (
            not is_compressed
            and shutil.which("sort") is not None
            and src.exists()
            and src.stat().st_size >= sort_threshold_bytes
        )

        dir_arg = _resolve_temp_dir(temp_dir)

        if use_external_sort:
            with tempfile.TemporaryDirectory(prefix="efi_lmdb_sort_", dir=dir_arg) as sort_dir:
                sorted_pairs = _iter_externally_sorted_delimited(
                    src,
                    key_col=key_col,
                    val_col=val_col,
                    delimiter=delimiter,
                    min_cols=req_cols,
                    sort_tmp_dir=Path(sort_dir),
                    sort_buffer_size=sort_buffer_size,
                    sort_parallel=sort_parallel,
                )
                return cls.from_pairs(
                    sorted_pairs,
                    map_size=map_size,
                    batch_size=batch_size,
                    sorted_keys=True,
                    temp_dir=dir_arg,
                )

        with open_text_read(src) as fh:
            pairs = _iter_delimited_lines(
                fh,
                key_col=key_col,
                val_col=val_col,
                delimiter=delimiter,
                min_cols=req_cols,
            )
            return cls.from_pairs(
                pairs,
                map_size=map_size,
                batch_size=batch_size,
                sorted_keys=False,
                temp_dir=dir_arg,
            )
