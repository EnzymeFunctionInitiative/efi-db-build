"""Unit tests for the LMDB-backed on-disk key-value store."""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from efi_db_build.kv_store import (
    LmdbKVStore,
    _resolve_sort_parallel,
    _resolve_temp_dir,
)


class TestLmdbKVStore(unittest.TestCase):
    """Tests for unsorted/sorted LMDB construction, external sort, and scratch resolution."""

    def test_from_pairs_unsorted_and_sorted_last_wins(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            # Unsorted insertion with last-wins duplicate overwrite
            pairs = [
                ("Q00002", "AF-Q00002-F1"),
                ("Q00001", "AF-Q00001-F1"),
                ("Q00002", "AF-Q00002-F2"),
            ]
            with LmdbKVStore.from_pairs(pairs, temp_dir=td) as store:
                store_dir = Path(store._tmpdir.name)
                self.assertTrue(store_dir.exists())
                self.assertIn("Q00001", store)
                self.assertEqual(store.get("Q00001"), "AF-Q00001-F1")
                self.assertEqual(store.get("Q00002"), "AF-Q00002-F2")
                self.assertNotIn("MISSING", store)
                self.assertEqual(store.get("MISSING", "NONE"), "NONE")
            self.assertFalse(store_dir.exists())

            # Sorted bulk-append path with consecutive duplicate collapsing
            sorted_pairs = [
                ("A0AA47KVD5", "AF-0000000365842984"),
                ("A0AA47KVD5", "AF-0000000999999999"),
                ("P00001", "AF-P00001-F1"),
            ]
            with LmdbKVStore.from_pairs(
                sorted_pairs,
                batch_size=2,
                sorted_keys=True,
                temp_dir=td,
            ) as s2:
                self.assertEqual(s2.get("A0AA47KVD5"), "AF-0000000999999999")
                self.assertEqual(s2.get("P00001"), "AF-P00001-F1")

    def test_from_delimited_file_direct_and_external_sort_with_crlf(self) -> None:
        content = (
            "Q90001,1,200,AF-Q90001-F1,5\r\n"
            "A0AA47KVD5,1,221,AF-0000000365842984,1\r\n"
            "Q90001,1,200,AF-Q90001-F2,5\r\n"
            "BADROW\r\n"
            "\r\n"
        )
        with tempfile.TemporaryDirectory() as td:
            csv_path = Path(td) / "accession_ids.csv"
            csv_path.write_bytes(content.encode("utf-8"))

            # Direct Python path (file smaller than default threshold)
            with LmdbKVStore.from_delimited_file(
                csv_path,
                key_col=0,
                val_col=3,
                delimiter=",",
                min_cols=4,
                temp_dir=td,
            ) as direct:
                self.assertEqual(direct.get("A0AA47KVD5"), "AF-0000000365842984")
                self.assertEqual(direct.get("Q90001"), "AF-Q90001-F2")
                self.assertNotIn("BADROW", direct)

            # External LC_ALL=C sort path forced via sort_threshold_bytes=0
            with LmdbKVStore.from_delimited_file(
                csv_path,
                key_col=0,
                val_col=3,
                delimiter=",",
                min_cols=4,
                sort_threshold_bytes=0,
                temp_dir=td,
            ) as sorted_store:
                store_dir = Path(sorted_store._tmpdir.name)
                self.assertEqual(sorted_store.get("A0AA47KVD5"), "AF-0000000365842984")
                self.assertEqual(sorted_store.get("Q90001"), "AF-Q90001-F2")
                self.assertNotIn("BADROW", sorted_store)
            self.assertFalse(store_dir.exists())

            # Bounded sort buffer size & explicit parallel count
            with LmdbKVStore.from_delimited_file(
                csv_path,
                key_col=0,
                val_col=3,
                delimiter=",",
                min_cols=4,
                sort_threshold_bytes=0,
                sort_buffer_size="16M",
                sort_parallel=1,
                temp_dir=td,
            ) as bounded:
                store_dir2 = Path(bounded._tmpdir.name)
                self.assertEqual(bounded.get("A0AA47KVD5"), "AF-0000000365842984")
                self.assertEqual(bounded.get("Q90001"), "AF-Q90001-F2")
            self.assertFalse(store_dir2.exists())

    def test_resolve_temp_dir_and_sort_parallel(self) -> None:
        with mock.patch.dict(
            os.environ,
            {"NXF_TASK_WORKDIR": "/scratch/nxf_task", "TMPDIR": "/tmp"},
            clear=True,
        ):
            self.assertEqual(_resolve_temp_dir("/custom/tmp"), "/custom/tmp")
            self.assertEqual(_resolve_temp_dir(None), "/scratch/nxf_task")

        with mock.patch.dict(os.environ, {"TMPDIR": "/var/tmp"}, clear=True):
            self.assertEqual(_resolve_temp_dir(None), "/var/tmp")

        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertIsNone(_resolve_temp_dir(None))
            self.assertEqual(_resolve_sort_parallel(None), 2)
            self.assertEqual(_resolve_sort_parallel(3), 3)

        with mock.patch.dict(os.environ, {"SLURM_CPUS_PER_TASK": "8"}, clear=True):
            self.assertEqual(_resolve_sort_parallel(None), 4)

        with self.assertRaises(ValueError):
            _resolve_sort_parallel(0)


if __name__ == "__main__":
    unittest.main()
