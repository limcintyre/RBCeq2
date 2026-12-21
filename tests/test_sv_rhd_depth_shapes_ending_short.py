"""Two depth shapes of the whole-gene RHD deletion that end short of the gene.

A row that states a loss from depth alone is matched to a definition that has
been observed by a shape recorded for it in the forms file. The whole-gene RHD
deletion has four such shapes. Two start where the first shape starts and end
before the gene's last exons:

    line 18  25,271,073 to 25,323,028, after coding exon 9, 8,655 bp short
    line 19  25,271,073 to 25,316,538, after coding exon 7, 15,145 bp short

Each sample with one of these rows has the whole-gene deletion in its
long-read file. A row fits a line when its start and its end each lie within
300 bp of the line's, as for every recorded shape.

The rows are those of named samples in their short-read files (GRCh38), with
INFO cut down to the fields the reader uses and the row ids shortened. Rows
said to be made up are in no file measured.
"""

import unittest

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    SvMatcher,
    SvReader,
    load_coding_exons,
    load_db_defs,
    load_forms,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
LINE_18 = "form(sv_forms.tsv:18)"
LINE_19 = "form(sv_forms.tsv:19)"


def depth_row(pos, end, alt, sample, filter_value="PASS"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        "chr1", pos, f"DEPTH.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


def loss(pos, end, sample="0/1:1", filter_value="PASS"):
    return depth_row(pos, end, "<DEL>", sample, filter_value)


# HG01990, and the same row in HG03470: RHD exons 1 to 9, and no other row
# near RHD or RHCE.
HG01990 = (loss(25271073, 25323028),)
# HG00096, and the same two rows in HG02284 and NA19782: RHD exons 1 to 7, and
# a loss over RHCE exons 8 and 9. HG00357's loss at RHCE starts at 25,367,668.
HG00096 = (
    loss(25271073, 25316538),
    loss(25366423, 25375889, filter_value="cnvLength"),
)
# NA12766: RHD exon 1 alone, and a loss over RHCE exons 2 to 9.
NA12766 = (loss(25271073, 25283065), loss(25366423, 25410249))
# HG00566: starts where the second shape starts and holds no exon.
HG00566 = (loss(25273063, 25283065),)


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Matched(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"), exons=load_coding_exons("GRCh38")
        )

    def matched(self, *rows):
        return {
            (match.db.raw, match.matched_by)
            for match in self.matcher.match(self.defs, events(*rows))
        }


class TestTheRowFitsTheLineOfItsShape(Matched):
    def test_hg01990_the_row_that_ends_after_exon_9(self):
        self.assertEqual(self.matched(*HG01990), {(RHD_DELETION, LINE_18)})

    def test_hg00096_the_row_that_ends_after_exon_7(self):
        # The loss at RHCE is matched to nothing, as before.
        self.assertEqual(self.matched(*HG00096), {(RHD_DELETION, LINE_19)})

    def test_made_up_both_copies_lost_over_the_shorter_shape(self):
        both = loss(25271073, 25316538, "1/1:0")
        (match,) = self.matcher.match(self.defs, events(both))
        self.assertEqual((match.db.raw, match.matched_by), (RHD_DELETION, LINE_19))
        self.assertEqual(match.vcf.sample_value.split(":")[0], "1/1")

    def test_made_up_the_end_lies_within_300_bp_of_the_lines(self):
        for line, end in ((LINE_18, 25323028), (LINE_19, 25316538)):
            for moved, fits in ((-300, True), (-301, False), (300, True), (301, False)):
                with self.subTest(line=line, moved=moved):
                    self.assertEqual(
                        self.matched(loss(25271073, end + moved)),
                        {(RHD_DELETION, line)} if fits else set(),
                    )

    def test_made_up_the_start_lies_within_300_bp_of_the_lines(self):
        for moved, fits in ((-300, True), (-301, False), (300, True), (301, False)):
            with self.subTest(moved=moved):
                self.assertEqual(
                    self.matched(loss(25271073 + moved, 25316538)),
                    {(RHD_DELETION, LINE_19)} if fits else set(),
                )


class TestRowsThatFitNoShape(Matched):
    def test_na12766_exon_1_alone_is_matched_to_nothing(self):
        self.assertEqual(self.matched(*NA12766), set())

    def test_hg00566_a_row_from_the_second_shapes_start_is_matched_to_nothing(self):
        self.assertEqual(self.matched(*HG00566), set())

    def test_made_up_the_second_shapes_start_with_a_short_end(self):
        # The two short shapes are recorded from the first shape's start alone.
        self.assertEqual(self.matched(loss(25273063, 25323028)), set())
        self.assertEqual(self.matched(loss(25273063, 25316538)), set())

    def test_made_up_a_typed_row_over_the_shorter_stretch_fits_no_depth_line(self):
        typed = (
            "chr1", 25271073, "TYPED.1", "N", "<DEL>", "50", "PASS",
            "SVLEN=-45465;SVTYPE=DEL;END=25316538", "GT", "0/1",
        )
        self.assertEqual(self.matched(typed), set())


class TestThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the forms file as shipped.

    The table holds the structural rows alone. With no small variant written,
    the program names a copy of RHD that is not deleted ``RHD*10.00``; the
    sample's whole file gives ``RHD*01`` there.
    """

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, *rows, flags=()):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        table = pd.DataFrame([[str(cell) for cell in row] for row in rows], columns=COLUMNS)
        try:
            result = find_hits(
                self.db, (table, "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH", *flags]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, _, _, _ = result
        selected = [
            str(line).strip() for line in lines if "Selected SV evidence" in str(line)
        ]
        return genotypes, selected

    def test_hg01990_one_copy_of_rhd_lost(self):
        genotypes, selected = self.run_rows(*HG01990)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=1:25272547_DEL_59419 source=1:25271073_cnv_51kb "
                "POS=25271073 END=25323028 SVLEN=-51955 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:18) claim=D"
            ],
        )

    def test_hg00096_one_copy_of_rhd_lost_and_rhce_as_before(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, selected = self.run_rows(*HG00096, flags=flags)
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                self.assertEqual(genotypes["RHCE"], "RHCE*01.01/RHCE*01.01")
                self.assertEqual(
                    selected,
                    [
                        "Selected SV evidence: sample=named_sample "
                        "database=1:25272547_DEL_59419 source=1:25271073_cnv_45kb "
                        "POS=25271073 END=25316538 SVLEN=-45465 GT=0/1 PS=. FILTER=PASS "
                        "matched_by=form(sv_forms.tsv:19) claim=D"
                    ],
                )

    def test_na12766_is_read_through_its_loss_at_rhce_and_not_as_a_shape(self):
        # Its RHD row fits no recorded shape. The deletion is read because the
        # loss at RHCE holds the exons the row leaves out.
        genotypes, selected = self.run_rows(*NA12766)
        self.assertEqual(
            [line.split(" matched_by=")[1].split(" ")[0] for line in selected],
            ["form(sv_forms.tsv:11)+lost_beside(RHCE:2-9)"],
        )
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_made_up_na12766s_rhd_row_alone_enters_nothing(self):
        genotypes, selected = self.run_rows(NA12766[0])
        self.assertEqual(selected, [])
        self.assertEqual(genotypes["RHD"], "RHD*10.00/RHD*10.00")

    def test_made_up_the_shape_that_ends_after_exon_9_with_a_gain_facing_it(self):
        # Not ruled, and in no file measured: HG01990's row with one more copy
        # of RHCE exons 1 to 9. The one lost copy is read twice, as the
        # whole-gene deletion by its recorded shape and as the exchange of
        # exons 1 to 9.
        gain = depth_row(25366000, 25421000, "<DUP>", "./1:3")
        genotypes, selected = self.run_rows(*HG01990, gain)
        self.assertEqual(
            genotypes["RHD"],
            "RHD*01N.01/RHD*01N.02,RHD*01N.01/RHD*10.00,RHD*01N.02/RHD*10.00",
        )
        self.assertEqual(
            [line.split(" matched_by=")[1].split(" ")[0] for line in selected],
            [LINE_18, "exons_lost_and_gained(RHD:1-9<RHCE:1-9)"],
        )


if __name__ == "__main__":
    unittest.main()
