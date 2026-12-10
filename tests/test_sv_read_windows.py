"""Ordinary rows that start near a structural definition are kept at read.

The read of a file kept an ordinary row (ALT written as sequence) only at a
database position or when a sequence was longer than 50 characters. A row of 10
to 50 bp beside a structural definition of 30 bp or more was dropped before the
matcher could compare it. The rows below are input rows of named samples.
"""
import os
import tempfile
import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    CodingExons,
    ReadWindows,
    SvDef,
    SvMatcher,
    SvReader,
    load_db_defs,
    meets_matching_criteria,
    read_windows,
    start_allowance,
)
from rbceq2.db.db import prepare_db
from rbceq2.IO.vcf import (
    Interval,
    filter_VCF_to_BG_variants,
    read_vcf,
    row_is_wanted,
)

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"

# RHD*08N.01 alone: an insertion of 37 bp at chr1:25,300,925 (GRCh38).
RHD_08N_01 = SvDef(
    "1",
    25300925,
    "INS",
    37,
    "25300925_T_TCTTACTGGGTTTTATTGCAGACAGACTACCACATGAA",
    "RHD*08N.01",
)
# JK*01N.09 alone: a deletion of 24 bp at chr18:45,730,325.
JK_01N_09 = SvDef(
    "18", 45730325, "DEL", 24, "45730325_AGGACAGCCCCACTATGGTTAGAGT_A", "JK*01N.09"
)

# HG03410, public-truth file: the insertion written 31 bp after the definition.
HG03410_POS = 25300956
HG03410_ALT = "CATGAACTTACTGGGTTTTATTGCAGACAGACTAC"
HG03410_INFO = "PRECISE;SVTYPE=INS;SVLEN=35"
# HG00129, long reads on aligner A and short reads alike: a deletion of 19 bp,
# 11 bp after MAM*01N.04 (8,518 bp at chr19:48,323,318).
HG00129_ROW = ("19", 48323329, "ACTAAAAATACAAAAATTGG", "A")
# HG00315, public-truth file: an insertion of 10 bp, 255 bp after the five
# insertion definitions at chr1:25,370,466.
HG00315_ROW = ("1", 25370721, "C", "CTATTTTATTT")
# HG03484, long reads on aligner A: a deletion of 26 bp, 20 bp after JK*01N.09
# and 25 bp after JK*01N.01 (884 bp at chr18:45,730,320).
HG03484_ROW = ("18", 45730345, "AGAGTGGACAGCCCCACTATGGTTAGG", "A")


def one_row_frame(chrom, pos, ref, alt, info="."):
    return pd.DataFrame(
        {
            "CHROM": [chrom],
            "POS": [pos],
            "ID": ["."],
            "REF": [ref],
            "ALT": [alt],
            "QUAL": ["."],
            "FILTER": ["PASS"],
            "INFO": [info],
            "FORMAT": ["GT"],
            "SAMPLE": ["0/1"],
        }
    )


class TestStartAllowance(unittest.TestCase):
    def test_figures(self):
        self.assertEqual(start_allowance(24), 0)
        self.assertEqual(start_allowance(29), 0)
        self.assertEqual(start_allowance(30), 60)
        self.assertEqual(start_allowance(37), 74)
        self.assertEqual(start_allowance(150), 300)
        self.assertEqual(start_allowance(151), 300)
        self.assertEqual(start_allowance(59419), 300)

    def test_it_is_the_figure_the_criteria_use(self):
        for length in (30, 33, 37, 38, 149, 150, 151, 884, 59419, 224000):
            with self.subTest(length=length):
                allowed = start_allowance(length)
                self.assertTrue(
                    meets_matching_criteria(1000000, length, 1000000 + allowed, length)
                )
                self.assertTrue(
                    meets_matching_criteria(1000000, length, 1000000 - allowed, length)
                )
                self.assertFalse(
                    meets_matching_criteria(
                        1000000, length, 1000000 + allowed + 1, length
                    )
                )


class TestWindowOfOneDefinition(unittest.TestCase):
    def setUp(self):
        self.windows = read_windows([RHD_08N_01], 10)
        self.insertion = ("N", HG03410_ALT)

    def test_reaches_the_start_allowance_and_no_further(self):
        self.assertEqual(dict(self.windows.bounds), {"1": ((25300851,), (25300999,))})
        for pos in (25300851, 25300925, 25300956, 25300999):
            with self.subTest(pos=pos):
                self.assertTrue(self.windows.keeps("1", pos, *self.insertion))
        for pos in (25300850, 25301000):
            with self.subTest(pos=pos):
                self.assertFalse(self.windows.keeps("1", pos, *self.insertion))

    def test_a_definition_under_30_bp_has_no_window(self):
        self.assertEqual(dict(read_windows([JK_01N_09], 10).bounds), {})
        self.assertFalse(
            read_windows([JK_01N_09], 10).keeps("18", 45730325, "A" * 25, "A")
        )

    def test_only_a_row_whose_sequences_reach_min_size(self):
        self.assertFalse(self.windows.keeps("1", HG03410_POS, "A", "C"))
        self.assertFalse(self.windows.keeps("1", HG03410_POS, "ACGTACGTA", "A"))
        self.assertTrue(self.windows.keeps("1", HG03410_POS, "ACGTACGTACG", "A"))
        lower = read_windows([RHD_08N_01], 5)
        self.assertTrue(lower.keeps("1", HG03410_POS, "ACGTACGTA", "A"))

    def test_only_an_ordinary_row(self):
        self.assertFalse(self.windows.keeps("1", HG03410_POS, "N", "N]1:25329024]"))
        self.assertFalse(self.windows.keeps("1", HG03410_POS, "N", "[1:25329024[N"))
        self.assertFalse(self.windows.keeps("1", HG03410_POS, "N", "<INS>"))

    def test_another_chromosome_has_no_window(self):
        self.assertFalse(self.windows.keeps("3", HG03410_POS, *self.insertion))

    def test_windows_that_meet_are_merged(self):
        beside = SvDef("1", 25300945, "DEL", 5784, "25300945_DEL_5784", "x")
        merged = read_windows([beside, RHD_08N_01], 10)
        self.assertEqual(dict(merged.bounds), {"1": ((25300645,), (25301245,))})


class TestNamedRowsAgainstTheDatabase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.windows = read_windows(cls.defs, 10)
        cls.matcher = SvMatcher(forms={}, exons=CodingExons("GRCh38", []))

    def matched(self, chrom, pos, ref, alt, info="."):
        events = list(SvReader(one_row_frame(chrom, pos, ref, alt, info)).events())
        return {m.db.id: m.distance for m in self.matcher.match(self.defs, events)}

    def test_every_definition_of_30_bp_or_more_has_its_window(self):
        deletion = ("ACGTACGTACGTA", "A")
        for definition in self.defs:
            allowed = start_allowance(definition.length)
            with self.subTest(definition=definition.id):
                for pos in (definition.pos - allowed, definition.pos + allowed):
                    self.assertEqual(
                        self.windows.keeps(definition.chrom, pos, *deletion)
                        or definition.length < 30,
                        True,
                    )

    def test_both_builds_give_windows(self):
        older = read_windows(load_db_defs(prepare_db(), svtoken_col="GRCh37"), 10)
        # FUT1*01N.29, 33 bp at chr19:49,254,140 in the older build.
        self.assertTrue(older.keeps("19", 49254140 + 66, "ACGTACGTACGTA", "A"))

    def test_hg03410_row_is_kept_without_the_help_of_a_coincidence(self):
        # RHD*18 is a substitution defined at this very position, and that alone
        # is why the row was read: one base to either side it was dropped.
        row = ("N", HG03410_ALT, "GT")
        self.assertFalse(row_is_wanted("1", HG03410_POS, *row, set(), ".", 10))
        self.assertTrue(
            row_is_wanted("1", HG03410_POS, *row, set(), ".", 10, self.windows)
        )
        self.assertTrue(
            row_is_wanted("1", HG03410_POS + 1, *row, set(), ".", 10, self.windows)
        )
        self.assertEqual(
            self.matched("1", HG03410_POS, "N", HG03410_ALT, HG03410_INFO),
            {"RHD*08N.01": 33},
        )

    def test_rows_kept_and_given_to_no_definition(self):
        for name, row in (
            ("HG00129", HG00129_ROW),
            ("HG00315", HG00315_ROW),
            ("HG03484", HG03484_ROW),
        ):
            with self.subTest(sample=name):
                chrom, pos, ref, alt = row
                self.assertFalse(row_is_wanted(chrom, pos, ref, alt, "GT", set()))
                self.assertTrue(
                    row_is_wanted(
                        chrom, pos, ref, alt, "GT", set(), ".", 10, self.windows
                    )
                )
                self.assertEqual(self.matched(*row), {})

    def test_a_breakend_row_is_kept_by_its_own_clause_not_by_a_window(self):
        row = ("1", HG03410_POS, "N", "N]1:25329024]")
        self.assertFalse(self.windows.keeps(*row))
        self.assertTrue(row_is_wanted(*row, "GT", set(), ".", 10, self.windows))
        self.assertTrue(row_is_wanted(*row, "GT", set()))

    def test_rows_still_not_kept(self):
        wanted = lambda chrom, pos, ref, alt: row_is_wanted(  # noqa: E731
            chrom, pos, ref, alt, "GT", set(), ".", 10, self.windows
        )
        self.assertFalse(wanted("1", HG03410_POS, "A", "C"))
        self.assertFalse(wanted("1", 1000000, "ACGTACGTACGTA", "A"))
        # JK*01N.12 (15 bp) and JK*02N.22 (10 bp) have no window of their own.
        self.assertFalse(wanted("18", 45736520, "ACGTACGTACGTA", "A"))


class TestReadOfAFile(unittest.TestCase):
    ROWS = [
        "chr1\t25300925\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\n",  # a database position
        f"chr1\t25300957\t.\tN\t{HG03410_ALT}\t55\tPASS\t{HG03410_INFO}\tGT\t1/1\n",
        "chr1\t25300960\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n",  # one base, in the window
        f"chr1\t25301000\t.\tN\t{HG03410_ALT}\t.\tPASS\t.\tGT\t0/1\n",  # past it
    ]
    LOCI = {"1:25300925"}
    INTERVALS = {"1": [Interval(25000000, 26000000)]}

    def setUp(self):
        handle, self.path = tempfile.mkstemp(suffix=".vcf")
        os.close(handle)
        self.addCleanup(os.remove, self.path)
        with open(self.path, "w") as out:
            out.write(HEADER + "".join(self.ROWS))
        self.windows = read_windows([RHD_08N_01], 10)

    def frame(self, windows):
        return read_vcf(
            self.path, self.INTERVALS, self.LOCI, min_size=10, read_windows=windows
        )

    def test_the_row_near_the_definition_is_read_only_with_windows(self):
        self.assertEqual(self.frame(None)["POS"].to_list(), ["25300925"])
        self.assertEqual(
            self.frame(self.windows)["POS"].to_list(), ["25300925", "25300957"]
        )

    def test_the_second_filter_keeps_the_same_rows(self):
        read = self.frame(self.windows)
        kept = filter_VCF_to_BG_variants(read, self.LOCI, self.windows)
        self.assertEqual(kept["POS"].to_list(), ["25300925", "25300957"])
        dropped = filter_VCF_to_BG_variants(read, self.LOCI)
        self.assertEqual(dropped["POS"].to_list(), ["25300925"])

    def test_the_row_reaches_the_matcher(self):
        def matched(windows):
            kept = filter_VCF_to_BG_variants(self.frame(windows), self.LOCI, windows)
            events = list(SvReader(kept, min_size=10).events())
            found = SvMatcher(forms={}, exons=CodingExons("GRCh38", [])).match([RHD_08N_01], events)
            return [(m.db.id, m.vcf.pos, m.distance) for m in found]

        self.assertEqual(matched(None), [])
        self.assertEqual(matched(self.windows), [("RHD*08N.01", 25300957, 34)])

    def test_windows_are_a_plain_value(self):
        self.assertEqual(self.windows, read_windows([RHD_08N_01], 10))
        self.assertIsInstance(self.windows, ReadWindows)


if __name__ == "__main__":
    unittest.main()
