"""A typed row and a depth-alone row matched to one definition.

The typed row is the evidence: it has the breakpoints. The depth row must
give the same genotype and is then named in the debug record as agreeing;
where it gives another the sample is refused.

No file measured has both rows for one definition, so every pair of rows here
is made up: a depth row as a named sample's short-read file writes it
(GRCh38, INFO cut down, row ids shortened), beside a typed row of the shape
the same event has in long-read files. The forms file as shipped has no line
recorded from depth rows; the lines here are given to the matcher directly.
"""

import unittest
from unittest import mock

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    GAIN_FORM_KIND,
    LOSS_FORM_KIND,
    SvForm,
    SvMatcher,
    SvReader,
    genotypes_agree,
    load_coding_exons,
    load_db_defs,
    load_forms,
)
from rbceq2.core_logic.utils import BeyondLogicError, sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
GYP_401_02 = "143999961_dup_119kb"


def depth_row(chrom, pos, end, alt, sample, filter_value="PASS"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return [
        chrom, str(pos), f"DEPTH.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    ]


def typed_row(chrom, pos, end, kind, sample, fmt="GT"):
    signed = pos - end if kind == "DEL" else end - pos
    return [
        chrom, str(pos), f"TYPED.{pos}", "N", f"<{kind}>", "50", "PASS",
        f"SVLEN={signed};SVTYPE={kind};END={end}", fmt, sample,
    ]


def depth_form(token, kind, chrom, start, end, line):
    return SvForm(
        build="GRCh38", chrom=chrom, token=token, row_kind=kind,
        start_low=start, start_high=start, end_low=end, end_high=end,
        length_low=end - start, length_high=end - start, carriers=1,
        examples="named in the test", input_kind="short reads, depth",
        ruled="2026-12-09, maintainer", note="", line=line,
    )


# The whole-gene RHD deletion from depth: HG00252's row, the second of the two
# shapes ruled on 9 December, and the line for it as ruled on 15 December.
def rhd_loss(sample="0/1:1", filter_value="PASS"):
    return depth_row("chr1", 25273063, 25331683, "<DEL>", sample, filter_value)


RHD_LOSS_LINE = depth_form(RHD_DELETION, LOSS_FORM_KIND, "1", 25273063, 25331683, 90)


# Made up: the same deletion as a typed row, inside the ranges the shipped
# forms file has for it from long reads.
def rhd_typed(sample="0/1", fmt="GT", pos=25266000):
    return typed_row("chr1", pos, pos + 70400, "DEL", sample, fmt)


# The duplication from GYPB to GYPA from depth: HG00651's row. Made up: a line
# of its shape; no gain shape is ruled yet.
def gyp_gain(sample="./1:3"):
    return depth_row("chr4", 143999879, 144119377, "<DUP>", sample)


GYP_GAIN_LINE = depth_form(GYP_401_02, GAIN_FORM_KIND, "4", 143999879, 144119377, 91)


# Made up: the same duplication as a typed row at the token's position.
def gyp_typed(sample="0/1"):
    return typed_row("chr4", 143999961, 143999961 + 119302, "DUP", sample)


# The one ordinary row every RHD allele here requires.
REQUIRED = ["chr1", "25317062", ".", "T", "C", "50", "PASS", ".", "GT", "1/1"]


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


def with_depth_lines(shipped):
    forms = dict(shipped)
    for line in (RHD_LOSS_LINE, GYP_GAIN_LINE):
        key = (line.chrom, line.token)
        forms[key] = (*forms.get(key, ()), line)
    return forms


class TestWhetherTwoGenotypesAgree(unittest.TestCase):
    def agree(self, typed, depth):
        (first,) = events(typed)
        (second,) = events(depth)
        return genotypes_agree(first, second)

    def test_the_same_alleles_agree_phased_or_not(self):
        self.assertTrue(self.agree(rhd_typed("0/1"), rhd_loss("0/1:1")))
        self.assertTrue(self.agree(rhd_typed("0|1"), rhd_loss("0/1:1")))
        self.assertTrue(self.agree(rhd_typed("1/0"), rhd_loss("0/1:1")))
        self.assertTrue(self.agree(rhd_typed("1/1"), rhd_loss("1/1:0")))

    def test_one_copy_and_two_copies_do_not_agree(self):
        self.assertFalse(self.agree(rhd_typed("0/1"), rhd_loss("1/1:0")))
        self.assertFalse(self.agree(rhd_typed("1/1"), rhd_loss("0/1:1")))

    def test_a_different_number_of_alleles_does_not_agree(self):
        self.assertFalse(self.agree(rhd_typed("1"), rhd_loss("1/1:0")))

    def test_a_gain_of_one_extra_copy_is_compared_as_it_is_entered(self):
        """``./1`` with one extra copy is read ``0/1``."""
        self.assertTrue(self.agree(gyp_typed("0/1"), gyp_gain("./1:3")))
        self.assertFalse(self.agree(gyp_typed("1/1"), gyp_gain("./1:3")))

    def test_an_uncalled_allele_agrees_with_what_the_other_row_calls(self):
        """Built, not ruled: two extra copies leave ``./1`` as written."""
        self.assertTrue(self.agree(gyp_typed("1/1"), gyp_gain("./1:4")))
        self.assertTrue(self.agree(gyp_typed("0/1"), gyp_gain("./1:4")))
        self.assertFalse(self.agree(gyp_typed("0/0"), gyp_gain("./1:4")))


class TestTheMatcherTakesTheTypedRow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        forms = with_depth_lines(load_forms(cls.defs, "GRCh38"))
        cls.matcher = SvMatcher(forms=forms, exons=load_coding_exons("GRCh38"))

    def matched(self, *rows):
        return {m.db.raw: m for m in self.matcher.match(self.defs, events(*rows))}

    def test_each_row_alone_is_matched_to_the_deletion(self):
        self.assertEqual(self.matched(rhd_typed())[RHD_DELETION].vcf.svtype, "DEL")
        alone = self.matched(rhd_loss())[RHD_DELETION]
        self.assertEqual(alone.vcf.svtype, "CNV")
        self.assertEqual(alone.matched_by, "form(sv_forms.tsv:90)")
        self.assertEqual(alone.agreeing, ())

    def test_with_both_the_typed_row_is_the_match_and_the_depth_row_agrees(self):
        for rows in ((rhd_typed(), rhd_loss()), (rhd_loss(), rhd_typed())):
            with self.subTest(first=rows[0][2]):
                found = self.matched(*rows)[RHD_DELETION]
                self.assertEqual((found.vcf.svtype, found.vcf.pos), ("DEL", 25266000))
                self.assertEqual([row.pos for row in found.agreeing], [25273063])

    def test_the_typed_row_is_taken_though_the_depth_row_lies_closer(self):
        """The depth row is on its line; the typed row is 200 bp off its range."""
        typed = rhd_typed(pos=25264001)
        self.assertGreater(self.matched(typed)[RHD_DELETION].distance, 0)
        self.assertEqual(self.matched(rhd_loss())[RHD_DELETION].distance, 0)
        found = self.matched(typed, rhd_loss())[RHD_DELETION]
        self.assertEqual(found.vcf.pos, 25264001)

    def test_different_genotypes_are_refused(self):
        with self.assertRaises(BeyondLogicError) as refused:
            self.matched(rhd_typed("0/1"), rhd_loss("1/1:0"))
        message = str(refused.exception)
        self.assertIn("RHD*01N.01", message)
        self.assertIn("DEL 1:25266000-25336400 GT=0/1", message)
        self.assertIn("loss=1:25273063-25331683(GT=1/1,CN=0)", message)

    def test_a_gain_beside_a_typed_duplication(self):
        found = self.matched(gyp_typed("0/1"), gyp_gain("./1:3"))[GYP_401_02]
        self.assertEqual(found.vcf.svtype, "DUP")
        self.assertEqual([row.pos for row in found.agreeing], [143999879])
        with self.assertRaises(BeyondLogicError):
            self.matched(gyp_typed("1/1"), gyp_gain("./1:3"))

    def test_a_typed_row_for_another_definition_changes_nothing(self):
        """The duplication's typed row is no evidence for the RHD deletion."""
        found = self.matched(gyp_typed("1/1"), rhd_loss("0/1:1"))
        self.assertEqual(found[RHD_DELETION].vcf.svtype, "CNV")
        self.assertEqual(found[RHD_DELETION].agreeing, ())
        self.assertEqual(found[GYP_401_02].agreeing, ())


class TestThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the depth lines added."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, rows, *flags):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")

        def forms_with_depth_lines(defs, build):
            return with_depth_lines(load_forms(defs, build))

        try:
            with mock.patch("rbceq2.main.load_forms", forms_with_depth_lines):
                result = find_hits(
                    self.db, (pd.DataFrame(rows, columns=COLUMNS), "made_up"),
                    args=parse_args(["--reference_genome", "GRCh38", "--RH", *flags]),
                    allele_relationships=self.relationships, excluded=[],
                    ant_mapping=self.ant_mapping,
                )
        finally:
            logger.remove(sink)
        _, genotypes, _, _, groups, _ = result
        return genotypes, groups, [str(line).strip() for line in lines]

    def test_the_typed_row_is_entered_and_the_depth_row_is_named_as_agreeing(self):
        genotypes, _, lines = self.run_rows([rhd_typed(), rhd_loss(), REQUIRED])
        typed_alone, _, _ = self.run_rows([rhd_typed(), REQUIRED])
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.01")
        self.assertEqual(genotypes, typed_alone)
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertIn("POS=25266000 END=25336400", selected)
        (agreeing,) = [line for line in lines if "SV depth row agrees" in line]
        self.assertEqual(
            agreeing,
            "SV depth row agrees with the row entered: sample=made_up "
            "database=1:25272547_DEL_59419 "
            "loss=1:25273063-25331683(GT=0/1,CN=1) FILTER=PASS",
        )

    def test_the_depth_row_alone_is_entered_from_its_line(self):
        genotypes, _, lines = self.run_rows([rhd_loss(), REQUIRED])
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.01")
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertIn("matched_by=form(sv_forms.tsv:90)", selected)
        self.assertFalse([line for line in lines if "SV depth row agrees" in line])

    def test_the_typed_rows_filter_is_the_one_entered(self):
        """A depth row that fails a sample-call filter beside a passing typed row."""
        genotypes, _, lines = self.run_rows(
            [rhd_typed(), rhd_loss(filter_value="cnvQual"), REQUIRED]
        )
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.01")
        (agreeing,) = [line for line in lines if "SV depth row agrees" in line]
        self.assertTrue(agreeing.endswith("FILTER=cnvQual"))

    def test_different_genotypes_refuse_the_sample(self):
        with self.assertRaises(BeyondLogicError) as refused:
            self.run_rows([rhd_typed("0/1"), rhd_loss("1/1:0"), REQUIRED])
        self.assertEqual(
            refused.exception.raised_by,
            "SvMatcher.match/typed_row_and_depth_row_for_one_definition",
        )


if __name__ == "__main__":
    unittest.main()
