"""Breakend rows are kept at read wherever a symbolic row is.

The read of a file kept a structural row by looking for '<' in its ALT, so a row
written in bracket form was dropped unless it happened to sit on a database
position. The rows below are those of HG01107 around RHD and RHCE (GRCh38) from
its long-read file on aligner A, with INFO cut down and the row ids shortened:
the deletion row of the RHD deletion and the four breakend rows of the 16 kb
conversion. A junction is still matched to nothing.
"""

import os
import tempfile
import unittest

from rbceq2.core_logic.large_variants import (
    SvMatcher,
    SvReader,
    is_breakend_alt,
    load_coding_exons,
    load_db_defs,
    load_forms,
    sequence_indel_event,
    untyped_row_can_emit_event,
)
from rbceq2.db.db import prepare_db
from rbceq2.IO.vcf import (
    Interval,
    filter_VCF_to_BG_variants,
    read_vcf,
    row_is_wanted,
)

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
DELETION = (
    "chr1\t25265844\tDEL.24\tN\t<DEL>\t30\tPASS\t"
    "SVTYPE=DEL;END=25336169;SVLEN=-70325\tGT:GQ:DR:DV\t0|1:0:8:6\n"
)
BREAKENDS = [
    "chr1\t25293909\tBND.25\tN\tN]chr1:25399455]\t60\tPASS\t"
    "SVTYPE=BND;MATEID=BND.28;EVENT=EVENT_1\tGT:GQ:DR:DV\t1/1:0:0:12\n",
    "chr1\t25309851\tBND.26\tN\t[chr1:25382768[N\t40\tPASS\t"
    "SVTYPE=BND;MATEID=BND.27;EVENT=EVENT_1\tGT:GQ:DR:DV\t1/1:0:0:8\n",
    "chr1\t25382768\tBND.27\tN\t[chr1:25309851[N\t40\tPASS\t"
    "SVTYPE=BND;MATEID=BND.26;EVENT=EVENT_1\tGT:GQ:DR:DV\t1/1:0:18:8\n",
    "chr1\t25399455\tBND.28\tN\tN]chr1:25293909]\t55\tPASS\t"
    "SVTYPE=BND;MATEID=BND.25;EVENT=EVENT_1\tGT:GQ:DR:DV\t1/1:0:20:11\n",
]
# One base at a place that is no database position: never kept.
ELSEWHERE = "chr1\t25293950\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DR:DV\t0/1:30:5:5\n"
INTERVALS = {"1": [Interval(25000000, 26000000)]}


def written(rows):
    handle, path = tempfile.mkstemp(suffix=".vcf")
    os.close(handle)
    with open(path, "w") as out:
        out.write(HEADER + "".join(rows))
    return path


class TestTheRowFilter(unittest.TestCase):
    def test_a_breakend_alt_is_told_by_its_brackets(self):
        self.assertTrue(is_breakend_alt("N]chr1:25399455]"))
        self.assertTrue(is_breakend_alt("[chr1:25382768[N"))
        for alt in ("<DEL>", "<BND>", "A", "CATGAACTTACTGGG", "N.", "*", "."):
            with self.subTest(alt=alt):
                self.assertFalse(is_breakend_alt(alt))

    def test_hg01107_breakend_rows_are_wanted(self):
        for pos, alt in (
            (25293909, "N]chr1:25399455]"),
            (25309851, "[chr1:25382768[N"),
            (25382768, "[chr1:25309851[N"),
            (25399455, "N]chr1:25293909]"),
        ):
            with self.subTest(pos=pos):
                self.assertTrue(row_is_wanted("1", pos, "N", alt, "GT:GQ", set()))
                self.assertTrue(
                    row_is_wanted("1", pos, "N", alt, "GT:GQ", set(), "SVTYPE=BND", 10)
                )

    def test_rows_still_not_wanted(self):
        self.assertFalse(row_is_wanted("1", 25293950, "A", "C", "GT", set()))
        # One end only: no bracket, so not a row this clause keeps.
        self.assertFalse(row_is_wanted("1", 25293950, "N", "N.", "GT", set()))


class TestReadOfAFile(unittest.TestCase):
    def setUp(self):
        self.path = written([DELETION, *BREAKENDS[:1], ELSEWHERE, *BREAKENDS[1:]])
        self.addCleanup(os.remove, self.path)

    def read(self):
        return read_vcf(self.path, INTERVALS, set(), min_size=10)

    def test_the_breakend_rows_are_read_beside_the_typed_row(self):
        self.assertEqual(
            self.read()["POS"].to_list(),
            ["25265844", "25293909", "25309851", "25382768", "25399455"],
        )

    def test_the_second_filter_keeps_the_same_rows(self):
        kept = filter_VCF_to_BG_variants(self.read(), set())
        self.assertEqual(
            kept["POS"].to_list(),
            ["25265844", "25293909", "25309851", "25382768", "25399455"],
        )

    def test_the_rows_read_give_the_two_junctions(self):
        kept = filter_VCF_to_BG_variants(self.read(), set())
        found = SvReader(kept).junctions()
        self.assertEqual(
            [(j.first.pos, j.second.pos, len(j.rows)) for j in found],
            [(25293909, 25399455, 2), (25309851, 25382768, 2)],
        )


class TestNothingElseChanges(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"),
            exons=load_coding_exons("GRCh38"),
        )

    def matched(self, rows):
        path = written(rows)
        self.addCleanup(os.remove, path)
        kept = filter_VCF_to_BG_variants(
            read_vcf(path, INTERVALS, set(), min_size=10), set()
        )
        events = list(SvReader(kept).events())
        return sorted(
            (match.db.id, match.vcf.id)
            for match in self.matcher.match(self.defs, events)
        )

    def test_hg01107_deletion_row_is_matched_as_before(self):
        alone = self.matched([DELETION])
        self.assertEqual(alone, [("RHD*01N.01", "DEL.24")])
        self.assertEqual(self.matched([DELETION, *BREAKENDS]), alone)

    def test_the_breakend_rows_alone_are_matched_to_nothing(self):
        self.assertEqual(self.matched(BREAKENDS), [])


class TestABreakendRowWithNoTypeInInfo(unittest.TestCase):
    ROW = (
        "chr1\t25293909\tBND.25\tN\tN]chr1:25399455]\t60\tPASS\t.\t"
        "GT:GQ:DR:DV\t1/1:0:0:12\n"
    )

    def test_its_alt_is_not_read_as_inserted_sequence(self):
        self.assertIsNone(sequence_indel_event("N", "N]chr1:25399455]", 10))
        self.assertTrue(untyped_row_can_emit_event("N", "N]chr1:25399455]", 10))

    def test_it_is_typed_from_its_alt_and_read_as_a_junction(self):
        path = written([self.ROW])
        self.addCleanup(os.remove, path)
        kept = filter_VCF_to_BG_variants(
            read_vcf(path, INTERVALS, set(), min_size=10), set()
        )
        reader = SvReader(kept)
        self.assertEqual([event.svtype for event in reader.events()], ["BND"])
        self.assertEqual(
            [(j.first.pos, j.second.pos) for j in reader.junctions()],
            [(25293909, 25399455)],
        )


if __name__ == "__main__":
    unittest.main()
