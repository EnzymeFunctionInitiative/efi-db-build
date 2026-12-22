"""Unit tests for idmapping filtering, FASTA fragment filtering, and FASTA splitting."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from efi_db_build.filter_fasta_fragments import filter_fasta_by_ids
from efi_db_build.filter_idmapping import filter_idmapping
from efi_db_build.split_fasta import split_fasta_round_robin


class TestIdMappingAndFastaTools(unittest.TestCase):
    """Tests for ID mapping, FASTA fragment exclusion, and round-robin splitting."""

    def test_idmapping_filter(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            inp = td_p / "idmapping.dat"
            inp.write_text(
                "Q6GZX4\tUniProtKB-ID\t001R_FRG3G\n"
                "Q6GZX4\tGI\t49237298\n"
                "Q6GZX4\tUniParc\tUPI00003B0FD4\n",
                encoding="utf-8",
            )
            out = td_p / "idmapping.tab"

            n = filter_idmapping(inp, out)
            self.assertEqual(n, 2)
            self.assertEqual(
                out.read_text(encoding="utf-8").splitlines(),
                ["Q6GZX4\tgi\t49237298", "Q6GZX4\tuniparc\tUPI00003B0FD4"],
            )

    def test_filter_fasta_uniprot_and_uniref_headers(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            fa = td_p / "in.fasta"
            fa.write_text(
                ">UniRef100_Q6GZX4 rep\nMKT\n"
                ">UniRef100_A0A001 frag\nACD\n"
                ">sp|P00001|NAME\nEFG\n",
                encoding="utf-8",
            )
            out = td_p / "out.fasta"

            kept, removed = filter_fasta_by_ids(
                [fa],
                out,
                {"A0A001"},
                id_parser="uniprot",
            )
            self.assertEqual((kept, removed), (2, 1))
            self.assertEqual(
                out.read_text(encoding="utf-8"),
                ">UniRef100_Q6GZX4 rep\nMKT\n>sp|P00001|NAME\nEFG\n",
            )

    def test_split_fasta_flushes_final_record(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            fa = td_p / "all.fasta"
            fa.write_text(">S1\nAA\n>S2\nBB\n>S3\nCC\n", encoding="utf-8")

            n = split_fasta_round_robin([fa], parts=2, out_dir=td_p / "fracs")
            self.assertEqual(n, 3)
            self.assertEqual(
                (td_p / "fracs" / "fracfile-1.fa").read_text(encoding="utf-8"),
                ">S1\nAA\n>S3\nCC\n",
            )
            self.assertEqual(
                (td_p / "fracs" / "fracfile-2.fa").read_text(encoding="utf-8"),
                ">S2\nBB\n",
            )


if __name__ == "__main__":
    unittest.main()
