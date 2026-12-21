"""The debug record names each called row over a coding exon that is matched to nothing.

A structural row that the sample calls, that holds at least one coding exon
and that is matched to no definition would otherwise leave no trace. It gets
one line in the debug record:

    SV row matched to no definition: sample=... <kind>=<chrom>:<start>-<end>(
    <exons>,GT=...,CN=...) SVLEN=... FILTER=... claim=...

Rows that are entered, and rows the debug record already names another way (a
piece of a run, a loss and a gain looked at as a pair), get no such line. Nor
does a breakend, a row that holds no coding exon, or a row on which the sample
calls no alternate allele. The line changes no cell.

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
    rows_matched_to_nothing,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
NAMES_A_ROW = "SV row matched to no definition: sample=named_sample "


def copy_number_row(pos, end, alt, sample, claim="D", filter_value="PASS", chrom="chr1"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        chrom, pos, f"ROW.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM={claim}", "GT:CN", sample,
    )


def loss(pos, end, sample="0/1:1", **more):
    return copy_number_row(pos, end, "<DEL>", sample, **more)


def gain(pos, end, sample="./1:3", **more):
    return copy_number_row(pos, end, "<DUP>", sample, **more)


def typed_row(pos, end, kind, sample, chrom="chr1"):
    signed = pos - end if kind == "DEL" else end - pos
    return (
        chrom, pos, f"TYPED.{pos}", "N", f"<{kind}>", "50", "PASS",
        f"SVLEN={signed};SVTYPE={kind};END={end}", "GT", sample,
    )


# NA20342: a small tandem duplication beside RHD, and the loss of RHD whose
# start the file moved to that duplication's end.
NA20342 = (
    typed_row(25269950, 25271767, "DUP", "0/1"),
    loss(25271767, 25331683, claim="DJ"),
)
# NA12766: RHD exon 1, and RHCE exons 2 to 9.
NA12766 = (loss(25271073, 25283065), loss(25366423, 25410249))
# NA20867: the duplication inside RHD, written at its token, with a loss on
# each side whose inner edge the file moved to the duplication's junctions.
NA20867 = (
    loss(25271073, 25284749, claim="DJ"),
    (
        "chr1", 25284749, "TYPED.1", "N", "<DUP>", "50", "PASS",
        "SVLEN=12032;SVTYPE=DUP;END=25296781;SVCLAIM=J", "GT", "0/1",
    ),
    loss(25296781, 25331683, claim="DJ"),
)
# HG00096: the RHD deletion in its fourth recorded shape, and a loss over RHCE
# exons 8 and 9.
HG00096 = (
    loss(25271073, 25316538),
    loss(25366423, 25375889, filter_value="cnvLength"),
)
# HG02554: a short loss inside GYPB.
HG02554 = (loss(143992550, 143997684, filter_value="cnvLength", chrom="chr4"),)
# HG00099: the RHD deletion written as two loss rows.
HG00099 = (loss(25271073, 25283065), loss(25288042, 25331683))
# HG03577: the deletion in three rows, the middle one lost on both copies, and
# one more copy of RHCE exons 4 to 7.
HG03577 = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
    gain(25381890, 25401351),
)
# HG01047: one more copy of RHD exon 2 between the two losses of the deletion,
# and losses over RHCE exon 2.
HG01047 = (
    loss(25271073, 25283065),
    gain(25283196, 25288041, filter_value="cnvLength;cnvLikelihoodRatio"),
    loss(25288042, 25331683),
    loss(25405352, 25408800, "1/1:0", filter_value="cnvLength"),
    loss(25408801, 25410249, filter_value="cnvLength"),
)


class ThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the forms file as shipped."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, *rows, flags=(), level="DEBUG"):
        lines = []
        sink = logger.add(lines.append, level=level, format="{message}")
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
        written = [str(line).strip() for line in lines]
        return genotypes, [
            line.removeprefix(NAMES_A_ROW) for line in written if NAMES_A_ROW in line
        ]


class TestARowMatchedToNothingIsNamed(ThroughTheProgram):
    def test_na20342_the_loss_whose_start_was_moved_to_a_junction(self):
        # The duplication beside it holds no coding exon and is not named.
        genotypes, named = self.run_rows(*NA20342)
        self.assertEqual(
            named,
            [
                "DEL=1:25271767-25331683(RHD:1-10,GT=0/1,CN=1) SVLEN=-59916 "
                "FILTER=PASS claim=DJ"
            ],
        )
        self.assertEqual(genotypes["RHD"], "RHD*10.00/RHD*10.00")

    def test_na12766_the_loss_at_rhce_and_not_the_rhd_row_entered(self):
        # The RHD row is entered as the deletion, read through the loss at
        # RHCE. No pair of definitions replaces RHCE exons 2 to 9, so that
        # loss is matched to nothing.
        _, named = self.run_rows(*NA12766)
        self.assertEqual(
            named,
            [
                "loss=1:25366423-25410249(RHCE:2-9,GT=0/1,CN=1) SVLEN=-43826 "
                "FILTER=PASS claim=D",
            ],
        )

    def test_made_up_na12766s_two_losses_with_rhce_exon_2_kept(self):
        # The loss at RHCE stops before exon 2, so RHD exon 2 is left out and
        # lost nowhere: neither row is read.
        _, named = self.run_rows(NA12766[0], loss(25366423, 25405000))
        self.assertEqual(
            named,
            [
                "loss=1:25271073-25283065(RHD:1,GT=0/1,CN=1) SVLEN=-11992 "
                "FILTER=PASS claim=D",
                "loss=1:25366423-25405000(RHCE:3-9,GT=0/1,CN=1) SVLEN=-38577 "
                "FILTER=PASS claim=D",
            ],
        )

    def test_na20867_the_two_losses_and_not_the_duplication_entered(self):
        _, named = self.run_rows(*NA20867)
        self.assertEqual(
            named,
            [
                "DEL=1:25271073-25284749(RHD:1-2,GT=0/1,CN=1) SVLEN=-13676 "
                "FILTER=PASS claim=DJ",
                "DEL=1:25296781-25331683(RHD:4-10,GT=0/1,CN=1) SVLEN=-34902 "
                "FILTER=PASS claim=DJ",
            ],
        )

    def test_hg00096_the_loss_at_rhce_and_not_the_deletion_entered(self):
        _, named = self.run_rows(*HG00096)
        self.assertEqual(
            named,
            [
                "loss=1:25366423-25375889(RHCE:8-9,GT=0/1,CN=1) SVLEN=-9466 "
                "FILTER=cnvLength claim=D"
            ],
        )

    def test_hg02554_a_short_loss_inside_gypb(self):
        _, named = self.run_rows(*HG02554)
        self.assertEqual(
            named,
            [
                "loss=4:143992550-143997684(GYPB:4-5,GT=0/1,CN=1) SVLEN=-5134 "
                "FILTER=cnvLength claim=D"
            ],
        )

    def test_made_up_a_typed_row_has_no_copy_number_and_no_claim(self):
        _, named = self.run_rows(typed_row(25283000, 25291000, "DEL", "0/1"))
        self.assertEqual(
            named, ["DEL=1:25283000-25291000(RHD:2-3,GT=0/1) SVLEN=-8000 FILTER=PASS"]
        )

    def test_the_line_is_the_same_with_no_filter_and_changes_no_cell(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, named = self.run_rows(*NA20867, flags=flags)
                self.assertEqual(len(named), 2)
                self.assertEqual(genotypes["RHD"], "RHD*10.00/RHD*10.00")

    def test_the_line_is_written_to_the_debug_record_alone(self):
        _, named = self.run_rows(*NA12766, level="INFO")
        self.assertEqual(named, [])


class TestRowsThatGetNoSuchLine(ThroughTheProgram):
    def test_hg00099_the_rows_of_a_run_entered(self):
        _, named = self.run_rows(*HG00099)
        self.assertEqual(named, [])

    def test_hg03577_a_run_and_a_loss_and_gain_entered(self):
        _, named = self.run_rows(*HG03577)
        self.assertEqual(named, [])

    def test_hg01047_rows_already_named_as_a_loss_and_gain_matched_to_nothing(self):
        # The gain over RHD exon 2 and the losses over RHCE exon 2 are named
        # by the lines for a loss and a gain; they are not named again.
        _, named = self.run_rows(*HG01047)
        self.assertEqual(named, [])

    def test_made_up_a_row_that_holds_no_coding_exon(self):
        _, named = self.run_rows(loss(25273063, 25283065))
        self.assertEqual(named, [])

    def test_made_up_a_row_on_which_the_sample_calls_no_alternate(self):
        for genotype in ("0/0:2", "./.:."):
            with self.subTest(genotype=genotype):
                _, named = self.run_rows(loss(25366423, 25410249, genotype))
                self.assertEqual(named, [])

    def test_made_up_a_breakend_inside_an_exon(self):
        breakend = (
            "chr1", 25284600, "BND.1", "N", "N[chr1:25290700[", "50", "PASS",
            "SVTYPE=BND", "GT", "0/1",
        )
        _, named = self.run_rows(breakend)
        self.assertEqual(named, [])


class TestARowPassedOverForACloserRow(unittest.TestCase):
    def test_made_up_it_is_matched_to_a_definition_and_is_not_given(self):
        # Two typed rows of the whole-gene RHD deletion as long reads write
        # it, both inside the recorded shape; the first is entered.
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        matcher = SvMatcher(
            forms=load_forms(defs, "GRCh38"), exons=load_coding_exons("GRCh38")
        )
        rows = (
            typed_row(25265487, 25335815, "DEL", "0/1"),
            typed_row(25265700, 25335815, "DEL", "0/1"),
        )
        events = list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())
        entered = [match.vcf for match in matcher.match(defs, events)]
        self.assertEqual(len(entered), 1)
        self.assertEqual(rows_matched_to_nothing(matcher, defs, events, entered), [])
        # With neither row named, neither is given: both fit the definition.
        self.assertEqual(rows_matched_to_nothing(matcher, defs, events, []), [])


if __name__ == "__main__":
    unittest.main()
