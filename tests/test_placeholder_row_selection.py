"""Placeholder rows are discarded only when no reader can use them."""
import os
import tempfile
import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import SvReader
from rbceq2.IO.vcf import (
    Interval,
    placeholder_row_carries_no_evidence,
    read_vcf,
    row_is_wanted,
)

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
LONG = "ACGTACGTACGTA"
REFS = ["A", "AC", "ACGTACGTA", "ACGTACGTAC", LONG]
ALTS = [
    "C,<NON_REF>",
    "AC,<NON_REF>",
    "ACGTACGTA,<NON_REF>",
    "ACGTACGTAC,<NON_REF>",
    f"{LONG},<NON_REF>",
    "C,G,<NON_REF>",
    f"C,{LONG},<NON_REF>",
    "C,<*>",
    "<NON_REF>,C",
]
THRESHOLDS = [1, 2, 5, 9, 10, 11, 50]


def reader_emits(ref: str, alt: str, min_size: int) -> bool:
    """Does SvReader emit an event for this single untyped row?"""
    frame = pd.DataFrame(
        {
            "CHROM": ["1"],
            "POS": [1000],
            "ID": ["."],
            "REF": [ref],
            "ALT": [alt],
            "QUAL": ["."],
            "FILTER": ["PASS"],
            "INFO": ["."],
            "FORMAT": ["GT"],
            "SAMPLE": ["0/1"],
        }
    )
    return bool(list(SvReader(frame, min_size=min_size).events()))


class TestPlaceholderRowCarriesNoEvidence(unittest.TestCase):
    def test_single_base_change_beside_placeholder_is_discardable(self):
        self.assertTrue(
            placeholder_row_carries_no_evidence("A", "C,<NON_REF>", ".", "GT:GQ", 10)
        )
        self.assertTrue(
            placeholder_row_carries_no_evidence("A", "C,<*>", ".", "GT:GQ", 10)
        )

    def test_short_indel_follows_the_threshold(self):
        self.assertTrue(
            placeholder_row_carries_no_evidence("ACGTAC", "A,<NON_REF>", ".", "GT", 10)
        )
        self.assertFalse(
            placeholder_row_carries_no_evidence("ACGTAC", "A,<NON_REF>", ".", "GT", 5)
        )

    def test_long_deletion_is_kept(self):
        self.assertFalse(
            placeholder_row_carries_no_evidence(LONG, "A,<NON_REF>", ".", "GT", 10)
        )

    def test_row_naming_a_phase_set_is_kept(self):
        self.assertFalse(
            placeholder_row_carries_no_evidence("A", "C,<NON_REF>", ".", "GT:PS", 10)
        )

    def test_row_naming_a_structural_type_is_kept(self):
        self.assertFalse(
            placeholder_row_carries_no_evidence(
                "A", "C,<NON_REF>", "SVTYPE=INS;SVLEN=40", "GT", 10
            )
        )

    def test_rows_without_a_placeholder_are_not_its_business(self):
        for alt in ("C", "<DEL>", "<DUP>", "N]1:500]", "<NON_REF>", "<*>", "."):
            with self.subTest(alt=alt):
                self.assertFalse(
                    placeholder_row_carries_no_evidence("A", alt, ".", "GT", 10)
                )

    def test_other_allele_shapes_beside_a_placeholder_are_kept(self):
        for alt in ("<DEL>,<NON_REF>", "*,<NON_REF>", "N]1:500],<NON_REF>", ",<NON_REF>"):
            with self.subTest(alt=alt):
                self.assertFalse(
                    placeholder_row_carries_no_evidence("A", alt, ".", "GT", 10)
                )

    def test_never_discards_a_row_the_structural_reader_emits(self):
        for min_size in THRESHOLDS:
            for ref in REFS:
                for alt in ALTS:
                    with self.subTest(min_size=min_size, ref=ref, alt=alt):
                        discard = placeholder_row_carries_no_evidence(
                            ref, alt, ".", "GT", min_size
                        )
                        if reader_emits(ref, alt, min_size):
                            self.assertFalse(discard)

    def test_discards_every_plain_row_the_structural_reader_ignores(self):
        for min_size in THRESHOLDS:
            for ref in REFS:
                for alt in ALTS:
                    if alt.startswith("<"):
                        continue
                    with self.subTest(min_size=min_size, ref=ref, alt=alt):
                        self.assertEqual(
                            placeholder_row_carries_no_evidence(
                                ref, alt, ".", "GT", min_size
                            ),
                            not reader_emits(ref, alt, min_size),
                        )


class TestRowIsWanted(unittest.TestCase):
    LOCI = {"1:100"}

    def wanted(self, pos, ref, alt, fmt="GT", info=".", min_size=None, chrom="1"):
        return row_is_wanted(chrom, pos, ref, alt, fmt, self.LOCI, info, min_size)

    def test_without_threshold_every_symbolic_row_is_kept(self):
        self.assertTrue(self.wanted(500, "A", "C,<NON_REF>"))

    def test_with_threshold_unusable_placeholder_row_is_dropped(self):
        self.assertFalse(self.wanted(500, "A", "C,<NON_REF>", min_size=10))
        self.assertFalse(self.wanted(500, "ACGT", "A,<NON_REF>", min_size=10))

    def test_database_locus_is_kept_whatever_the_row(self):
        self.assertTrue(self.wanted(100, "A", "C,<NON_REF>", min_size=10))

    def test_evidence_rows_are_kept_with_threshold(self):
        self.assertTrue(self.wanted(500, LONG, "A,<NON_REF>", min_size=10))
        self.assertTrue(self.wanted(500, "A", "C,<NON_REF>", fmt="GT:PS", min_size=10))
        self.assertTrue(self.wanted(500, "N", "<DEL>", info="SVTYPE=DEL", min_size=10))
        self.assertTrue(self.wanted(500, "N", "<DUP>", min_size=10))
        self.assertTrue(self.wanted(500, "A", "<NON_REF>", min_size=10))

    def test_rows_never_kept_are_unchanged(self):
        for min_size in (None, 10):
            with self.subTest(min_size=min_size):
                self.assertFalse(self.wanted(500, "A", "C", min_size=min_size))

    def test_a_breakend_row_is_kept_as_a_symbolic_row_is(self):
        for min_size in (None, 10):
            with self.subTest(min_size=min_size):
                self.assertTrue(self.wanted(500, "N", "N]1:900]", min_size=min_size))
                self.assertTrue(self.wanted(500, "N", "[1:900[N", min_size=min_size))


class TestReadVcfPlaceholderRows(unittest.TestCase):
    ROWS = [
        "chr1\t100\t.\tA\tC,<NON_REF>\t.\tPASS\t.\tGT:GQ\t0/1:30\n",      # locus
        "chr1\t110\t.\tA\tC,<NON_REF>\t.\tPASS\t.\tGT:GQ\t0/1:30\n",      # unusable
        "chr1\t120\t.\tACGT\tA,<NON_REF>\t.\tPASS\t.\tGT:GQ\t0/1:30\n",   # short indel
        f"chr1\t130\t.\t{LONG}\tA,<NON_REF>\t.\tPASS\t.\tGT:GQ\t0/1:30\n",  # long
        "chr1\t140\t.\tA\tC,<NON_REF>\t.\tPASS\t.\tGT:PS\t0|1:140\n",     # phased
        "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=160\tGT\t0/0\n",           # block at 155
        "chr1\t170\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=260\tGT\t0/1\n",  # typed
        "chr1\t180\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n",                      # never kept
    ]
    LOCI = {"1:100", "1:155"}
    INTERVALS = {"1": [Interval(1, 1000)]}

    def read(self, min_size=None):
        handle, path = tempfile.mkstemp(suffix=".vcf")
        os.close(handle)
        self.addCleanup(os.remove, path)
        with open(path, "w") as out:
            out.write(HEADER + "".join(self.ROWS))
        frame = read_vcf(path, self.INTERVALS, self.LOCI, min_size=min_size)
        return frame["POS"].to_list()

    def test_without_threshold_every_placeholder_row_is_read(self):
        self.assertEqual(
            self.read(), ["100", "110", "120", "130", "140", "150", "170"]
        )

    def test_default_threshold_drops_only_the_unusable_rows(self):
        self.assertEqual(self.read(10), ["100", "130", "140", "150", "170"])

    def test_lower_threshold_keeps_the_short_indel(self):
        self.assertEqual(self.read(3), ["100", "120", "130", "140", "150", "170"])

    def test_structural_events_are_the_same_with_and_without_dropping(self):
        handle, path = tempfile.mkstemp(suffix=".vcf")
        os.close(handle)
        self.addCleanup(os.remove, path)
        with open(path, "w") as out:
            out.write(HEADER + "".join(self.ROWS))

        def events(min_size):
            frame = read_vcf(path, self.INTERVALS, self.LOCI, min_size=min_size)
            frame = frame.to_pandas()
            return [
                (e.pos, e.end, e.svtype, e.svlen)
                for e in SvReader(frame, min_size=10).events()
            ]

        self.assertEqual(events(10), events(None))
        self.assertIn((130, 143, "DEL", -12), events(10))


if __name__ == "__main__":
    unittest.main()
