"""The reader's block shortcuts must agree with the rules they stand in for."""
import os
import tempfile
import unittest

from rbceq2.core_logic.utils import BeyondLogicError
from rbceq2.IO.vcf import (
    Interval, gvcf_block_end, plain_gvcf_block_end, read_vcf,
    sorted_disjoint_bounds,
)

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


class TestPlainGvcfBlockEnd(unittest.TestCase):
    def test_agrees_with_full_validation_or_defers_to_it(self):
        """Every answer it gives is the full rule's; otherwise it gives none."""
        infos = [
            "END=100", "END=101", "END=99", "END=0100", "END=", "END",
            "END=1e3", "END=-5", "END=+5", "END= 100", "END=100 ",
            "END=٣", "END=100;DP=3", "DP=3;END=100", "DP=3", ".", "",
            "END=100;END=200", "XEND=100", "END=100\n",
        ]
        for info in infos:
            for pos in (0, 1, 100, 101):
                with self.subTest(info=info, pos=pos):
                    quick = plain_gvcf_block_end(info, pos)
                    try:
                        full = gvcf_block_end(
                            "<NON_REF>", info, pos, context="test"
                        )
                    except BeyondLogicError:
                        self.assertIsNone(quick)
                        continue
                    if quick is not None:
                        self.assertEqual(quick, full)

    def test_plain_block_is_answered_directly(self):
        self.assertEqual(plain_gvcf_block_end("END=250", 100), 250)
        self.assertEqual(plain_gvcf_block_end("END=100", 100), 100)


class TestSortedDisjointBounds(unittest.TestCase):
    def scan(self, ivals, pos, end):
        return any(pos <= iv.end and end >= iv.start for iv in ivals)

    def test_bisection_matches_the_scan(self):
        ivals = [Interval(10, 20), Interval(30, 30), Interval(50, 90)]
        starts, ends = sorted_disjoint_bounds({"1": ivals})["1"]
        from bisect import bisect_right
        for pos in range(0, 100):
            for end in range(pos, 100):
                index = bisect_right(starts, end) - 1
                quick = index >= 0 and ends[index] >= pos
                self.assertEqual(quick, self.scan(ivals, pos, end), (pos, end))

    def test_unsorted_overlapping_or_touching_lists_are_not_indexed(self):
        for ivals in (
            [Interval(30, 40), Interval(10, 20)],
            [Interval(10, 30), Interval(20, 40)],
            [Interval(10, 20), Interval(20, 30)],
            [Interval(20, 10)],
        ):
            with self.subTest(ivals=ivals):
                self.assertEqual(sorted_disjoint_bounds({"1": ivals}), {})

    def test_empty_list_is_indexed_and_matches_nothing(self):
        self.assertEqual(sorted_disjoint_bounds({"1": []}), {"1": ([], [])})


class TestReadVcfBlockSelection(unittest.TestCase):
    ROWS = [
        "chr1\t5\t.\tA\t<NON_REF>\t.\t.\tEND=9\tGT\t0/0\n",        # before
        "chr1\t95\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT\t0/0\n",     # touches
        "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=160\tGT\t0/0\n",    # covers 155
        "chr1\t170\t.\tA\t<NON_REF>\t.\t.\tEND=180\tGT\t0/0\n",    # no locus
        "chr1\t200\t.\tA\t<*>\t.\t.\tEND=200;DP=4\tGT\t./.\n",     # general path
        "chr1\t201\t.\tA\t<NON_REF>\t.\t.\tEND=400\tGT\t0/0\n",    # leaves window
        "chr1\t900\t.\tA\t<NON_REF>\t.\t.\tEND=950\tGT\t0/0\n",    # after
        "chr2\t150\t.\tA\t<NON_REF>\t.\t.\tEND=160\tGT\t0/0\n",    # no window
    ]
    LOCI = {"1:100", "1:155", "1:200", "1:300", "1:920", "2:155"}

    def read(self, intervals, rows=None):
        handle, path = tempfile.mkstemp(suffix=".vcf")
        os.close(handle)
        self.addCleanup(os.remove, path)
        with open(path, "w") as out:
            out.write(HEADER + "".join(rows or self.ROWS))
        return read_vcf(path, intervals, self.LOCI)["POS"].to_list()

    def test_indexed_and_scanned_intervals_keep_the_same_blocks(self):
        merged = {"1": [Interval(100, 300)]}
        # Same coverage, written so that it cannot be indexed.
        unmerged = {"1": [Interval(200, 300), Interval(100, 250)]}
        self.assertIn("1", sorted_disjoint_bounds(merged))
        self.assertNotIn("1", sorted_disjoint_bounds(unmerged))
        self.assertEqual(self.read(merged), ["95", "150", "200", "201"])
        self.assertEqual(self.read(unmerged), self.read(merged))

    def test_malformed_block_is_still_refused_by_name(self):
        for info in ("END=abc", "END=4", "END=7;END=9"):
            with self.subTest(info=info):
                row = f"chr1\t150\t.\tA\t<NON_REF>\t.\t.\t{info}\tGT\t0/0\n"
                with self.assertRaises(BeyondLogicError):
                    self.read({"1": [Interval(100, 300)]}, rows=[row])


if __name__ == "__main__":
    unittest.main()
