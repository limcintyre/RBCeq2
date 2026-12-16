"""A definition takes its evidence from rows on which the sample calls an alternate allele.

A file of several samples has a row for every event any of them has, and a
sample without the event is uncalled on that row. Such a row is not evidence
of the event in that sample: it does not displace the sample's own row,
however close it lies, and two such rows are not rival evidence.

The rows are those of named samples in the joint short-read file (GRCh38),
each sample's own genotype on them, with INFO cut down to the fields the
reader uses and the row ids shortened. Rows said to be made up are in no file
measured. The two lines for the RHD deletion from depth are not in the forms
file as shipped and are given to the matcher directly.
"""

import unittest
from unittest import mock

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    LOSS_FORM_KIND,
    SvForm,
    SvMatcher,
    SvReader,
    calls_an_alternate,
    load_coding_exons,
    load_db_defs,
    load_forms,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import BeyondLogicError, sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
UNCALLED = "./.:."
RHD_DELETION = "25272547_DEL_59419"


def copy_number_row(chrom, pos, end, row_id, sample, claim):
    return [
        chrom, str(pos), row_id, "N", "<DEL>", "50", "PASS",
        f"SVLEN={pos - end};SVTYPE=CNV;END={end};SVCLAIM={claim}", "GT:CN", sample,
    ]


# The 3.6 kb deletion of GE*01.-02.01 (token at 126,690,214). The joint file has
# two rows for it, each claiming depth and a junction. HG01258 is called on the
# first and HG01257 on the second, which starts at the token.
def ge_row_of_hg01258(sample):
    return copy_number_row("chr2", 126690158, 126693819, "ROW.HG01258", sample, "DJ")


def ge_row_of_hg01257(sample):
    return copy_number_row("chr2", 126690214, 126693845, "ROW.HG01257", sample, "DJ")


# The whole-gene RHD deletion from depth: the two shapes ruled on 9 December.
# HG00129 is called on the first, HG00252 on the second, HG00096 on neither.
def rhd_shape_1(sample):
    return copy_number_row("chr1", 25271073, 25331683, "SHAPE.1", sample, "D")


def rhd_shape_2(sample):
    return copy_number_row("chr1", 25273063, 25331683, "SHAPE.2", sample, "D")


def depth_line(start, end, line):
    return SvForm(
        build="GRCh38", chrom="1", token=RHD_DELETION, row_kind=LOSS_FORM_KIND,
        start_low=start, start_high=start, end_low=end, end_high=end,
        length_low=end - start, length_high=end - start, carriers=1,
        examples="named in the test", input_kind="short reads, depth",
        ruled="2026-12-09, maintainer", note="", line=line,
    )


def with_the_two_depth_lines(shipped):
    forms = dict(shipped)
    key = ("1", RHD_DELETION)
    forms[key] = (
        *(f for f in forms.get(key, ()) if f.row_kind != LOSS_FORM_KIND),
        depth_line(25271073, 25331683, 90),
        depth_line(25273063, 25331683, 91),
    )
    return forms


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class TestWhetherTheSampleCallsAnAlternateAllele(unittest.TestCase):
    def calls(self, sample):
        (event,) = events(rhd_shape_1(sample))
        return calls_an_alternate(event)

    def test_a_called_alternate_allele(self):
        for sample in ("0/1:1", "1/1:0", "1|0:1", "./1:3", "1:0"):
            with self.subTest(sample=sample):
                self.assertTrue(self.calls(sample))

    def test_uncalled_or_called_reference(self):
        for sample in (UNCALLED, ".:.", "0/0:2", "0|0:2", "0/.:2", "0:1"):
            with self.subTest(sample=sample):
                self.assertFalse(self.calls(sample))


class TestTheMatcher(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        forms = with_the_two_depth_lines(load_forms(cls.defs, "GRCh38"))
        cls.matcher = SvMatcher(forms=forms, exons=load_coding_exons("GRCh38"))

    def given_to(self, *rows):
        selected = select_best_per_vcf(self.matcher.match(self.defs, events(*rows)))
        return [(m.db.id, m.vcf.id, m.vcf.sample_value) for m in selected]

    def test_hg01258_its_own_row_is_taken_over_the_closer_row_of_hg01257(self):
        """HG01257's row starts at the token; HG01258 is uncalled on it."""
        for rows in (
            (ge_row_of_hg01258("0/1:1"), ge_row_of_hg01257(UNCALLED)),
            (ge_row_of_hg01257(UNCALLED), ge_row_of_hg01258("0/1:1")),
        ):
            with self.subTest(first=rows[0][2]):
                self.assertEqual(
                    self.given_to(*rows), [("GE*01.-02.01", "ROW.HG01258", "0/1:1")]
                )

    def test_hg01257_keeps_the_row_at_the_token(self):
        self.assertEqual(
            self.given_to(ge_row_of_hg01258(UNCALLED), ge_row_of_hg01257("0/1:1")),
            [("GE*01.-02.01", "ROW.HG01257", "0/1:1")],
        )

    def test_called_on_both_rows_the_closer_is_taken_as_before(self):
        """Made up: one sample called on both rows."""
        self.assertEqual(
            self.given_to(ge_row_of_hg01258("0/1:1"), ge_row_of_hg01257("1/1:0")),
            [("GE*01.-02.01", "ROW.HG01257", "1/1:0")],
        )

    def test_hg00096_called_on_neither_is_entered_as_not_called(self):
        """The closer row is entered, uncalled, as before."""
        self.assertEqual(
            self.given_to(ge_row_of_hg01258(UNCALLED), ge_row_of_hg01257(UNCALLED)),
            [("GE*01.-02.01", "ROW.HG01257", UNCALLED)],
        )

    def test_hg00129_and_hg00252_are_given_the_row_they_are_called_on(self):
        self.assertEqual(
            self.given_to(rhd_shape_1("1/1:0"), rhd_shape_2(UNCALLED)),
            [("RHD*01N.01", "SHAPE.1", "1/1:0")],
        )
        self.assertEqual(
            self.given_to(rhd_shape_1(UNCALLED), rhd_shape_2("0/1:1")),
            [("RHD*01N.01", "SHAPE.2", "0/1:1")],
        )

    def test_hg00096_two_uncalled_rows_at_the_same_distance_are_not_refused(self):
        """Both lie on their line. The first by position is entered, uncalled."""
        for rows in (
            (rhd_shape_1(UNCALLED), rhd_shape_2(UNCALLED)),
            (rhd_shape_2(UNCALLED), rhd_shape_1(UNCALLED)),
        ):
            with self.subTest(first=rows[0][2]):
                self.assertEqual(
                    self.given_to(*rows), [("RHD*01N.01", "SHAPE.1", UNCALLED)]
                )

    def test_two_called_rows_at_the_same_distance_are_still_refused(self):
        """Made up: one sample called on both shapes, with different genotypes."""
        with self.assertRaises(BeyondLogicError) as refused:
            self.given_to(rhd_shape_1("1/1:0"), rhd_shape_2("0/1:1"))
        self.assertEqual(
            refused.exception.raised_by,
            "SvMatcher.match/ambiguous_equal_best_sv_evidence",
        )

    def test_an_uncalled_typed_row_does_not_take_the_place_of_a_called_depth_row(self):
        """Made up: a typed row of the deletion's long-read shape, uncalled."""
        typed = [
            "chr1", "25266000", "TYPED", "N", "<DEL>", "50", "PASS",
            "SVLEN=-70400;SVTYPE=DEL;END=25336400", "GT", "./.",
        ]
        (found,) = self.matcher.match(self.defs, events(typed, rhd_shape_2("0/1:1")))
        self.assertEqual((found.vcf.id, found.agreeing), ("SHAPE.2", ()))
        # Called on the typed row and uncalled on the depth row: the typed row,
        # and nothing is compared with it.
        typed[-1] = "0/1"
        (found,) = self.matcher.match(self.defs, events(typed, rhd_shape_2(UNCALLED)))
        self.assertEqual((found.vcf.id, found.agreeing), ("TYPED", ()))
        # Uncalled on both: the closer is entered, and nothing is compared.
        typed[-1] = "./."
        (found,) = self.matcher.match(self.defs, events(typed, rhd_shape_2(UNCALLED)))
        self.assertEqual(found.agreeing, ())


class TestThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample of a file of several."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, rows, depth_lines=False):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")

        def forms(defs, build):
            shipped = load_forms(defs, build)
            return with_the_two_depth_lines(shipped) if depth_lines else shipped

        try:
            with mock.patch("rbceq2.main.load_forms", forms):
                result = find_hits(
                    self.db, (pd.DataFrame(rows, columns=COLUMNS), "one_of_several"),
                    args=parse_args(["--reference_genome", "GRCh38", "--RH"]),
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

    def test_hg01258_has_the_ge_deletion_as_in_its_own_file(self):
        genotypes, selected = self.run_rows(
            [ge_row_of_hg01258("0/1:1"), ge_row_of_hg01257(UNCALLED)]
        )
        self.assertEqual(genotypes["GE"], "GE*01/GE*01.-02.01")
        (line,) = selected
        self.assertIn("source=2:126690158_cnv_3kb POS=126690158 END=126693819", line)
        self.assertIn("GT=0/1", line)

    def test_a_sample_called_on_neither_row_has_no_deletion(self):
        genotypes, selected = self.run_rows(
            [ge_row_of_hg01258(UNCALLED), ge_row_of_hg01257(UNCALLED)]
        )
        self.assertEqual(genotypes["GE"], "GE*01/GE*01")
        (line,) = selected
        self.assertIn("source=2:126690214_cnv_3kb", line)
        self.assertIn("GT=./.", line)

    def test_the_rhd_deletion_from_depth_in_a_file_of_several_samples(self):
        ordinary = ["chr1", "25317062", ".", "T", "C", "50", "PASS", ".", "GT", "1/1"]
        for name, rows, expected in (
            ("HG00129", [rhd_shape_1("1/1:0"), rhd_shape_2(UNCALLED)],
             "RHD*01N.01/RHD*01N.01"),
            ("HG00252", [rhd_shape_1(UNCALLED), rhd_shape_2("0/1:1")],
             "RHD*01/RHD*01N.01"),
            ("HG00096", [rhd_shape_1(UNCALLED), rhd_shape_2(UNCALLED)],
             "RHD*01/RHD*01"),
        ):
            with self.subTest(sample=name):
                genotypes, _ = self.run_rows([*rows, ordinary], depth_lines=True)
                self.assertEqual(genotypes["RHD"], expected)


if __name__ == "__main__":
    unittest.main()
