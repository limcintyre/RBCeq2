"""The best guess for a definition never observed: the same coding exons.

The database writes a large event as a position and a size, set at the
resolution of exons. A definition whose breakpoints nobody has observed is
matched by a row that is its kind, holds exactly the coding exons it holds, and
is within 0.2 x its size in length. A definition that has been observed (the
forms file has a line for it) is matched from its token and its forms alone.

Rows are those of named samples, as their files write them, through
``SvMatcher.match`` and ``select_best_per_vcf`` against every structural
definition of the database (GRCh38). Two matchers are used:

  - as the program builds it: the shipped forms and the shipped exon table;
  - with no definition observed: no forms, the shipped exon table. This is what
    the program would do had no carrier of anything been seen, and it is how the
    rule is shown to work on rows whose allele is known.

Inputs are named by kind: long reads on aligner A, long reads on aligner B
(linear). Rows marked made-up are not from any file.
"""

import unittest
from typing import NamedTuple

from rbceq2.core_logic.large_variants import (
    CodingExons,
    SvEvent,
    SvMatcher,
    describe_exons,
    load_coding_exons,
    load_db_defs,
    load_forms,
    select_best_per_vcf,
    written_as_a_size,
)
from rbceq2.db.db import prepare_db

ALIGNER_A = "long reads, aligner A"
ALIGNER_B = "long reads, aligner B (linear)"


class Row(NamedTuple):
    """One structural row of one sample, as its file writes it."""

    sample: str
    source: str
    chrom: str
    row_type: str
    start: int
    end: int
    length: int


def symbolic(row: Row) -> SvEvent:
    """The event the reader makes of a row with a symbolic ALT."""
    return SvEvent(
        chrom=row.chrom,
        pos=row.start,
        end=row.end,
        svtype=row.row_type,
        svlen=-row.length if row.row_type == "DEL" else row.length,
        alt=f"<{row.row_type}>",
        id=".",
        qual=".",
        variant=f"{row.chrom}:{row.start}_{row.row_type}_{row.length}",
        info={},
        sample_fmt="GT",
        sample_value="0/1",
        filter_value="PASS",
    )


# The RHD deletion: 7.1 kb before the token and 18% longer on aligner A; 4.5 kb
# before it on aligner B. Neither meets the criteria from the token.
HG00129_A = Row("HG00129", ALIGNER_A, "1", "DEL", 25265487, 25335808, 70321)
HG00129_B = Row("HG00129", ALIGNER_B, "1", "DEL", 25268025, 25329024, 61000)
# GYPB*05N.03: 7.3 kb before the token.
HG01880 = Row("HG01880", ALIGNER_A, "4", "DEL", 143983667, 144002273, 18606)
# GYPB*05N.01: 701 bp before the token.
HG01242 = Row("HG01242", ALIGNER_A, "4", "DEL", 143914127, 144024365, 110238)
# GYPB*05N.05, at its token.
HG01948 = Row("HG01948", ALIGNER_A, "4", "DEL", 143858891, 144082966, 224075)
# The 200 kb row, ruled not to be GYPB*05N.05. It holds the exons of that
# definition (GYPE 1 to 3, GYPB 1 to 5) and is 11% shorter.
HG02478 = Row("HG02478", ALIGNER_A, "4", "DEL", 143832504, 144032744, 200240)
# The 118 kb row, ruled not to be a deletion. It holds the exons of
# GYPB*05N.04 (GYPE 1, GYPB 2 to 5; 96 kb) and is 23% longer.
HG02275 = Row("HG02275", ALIGNER_A, "4", "DEL", 143886876, 144005161, 118285)
# Ruled a different event from GYP*401.02: GYPA 5 to 7 and GYPB 1 to 3, where
# the definition holds GYPA 4 to 7 and GYPB 1 and 2.
HG02554 = Row("HG02554", ALIGNER_A, "4", "DUP", 143998734, 144118050, 119316)


class Matchers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        exons = load_coding_exons("GRCh38")
        cls.as_the_program = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"), exons=exons
        )
        cls.nothing_observed = SvMatcher(forms={}, exons=exons)

    def given(self, matcher, *rows):
        """[(allele, how)] for the rows, each row kept for its closest definition."""
        events = [symbolic(row) for row in rows]
        best = select_best_per_vcf(matcher.match(self.defs, events))
        return [(match.db.id, match.matched_by) for match in best]


class TestADefinitionNeverObserved(Matchers):
    def test_hg00129_rows_are_the_rhd_deletion_by_their_exons(self):
        for row in (HG00129_A, HG00129_B):
            with self.subTest(source=row.source):
                self.assertEqual(
                    self.given(self.nothing_observed, row),
                    [("RHD*01N.01", "best_guess_exons(RHD:1-10)")],
                )

    def test_hg01880_row_is_gypb_05n_03_by_its_exons(self):
        self.assertEqual(
            self.given(self.nothing_observed, HG01880),
            [("GYPB*05N.03", "best_guess_exons(GYPB:2-5)")],
        )

    def test_hg01242_row_fits_two_definitions_and_goes_to_the_closest(self):
        # GYPB*05N.01 (110 kb) and GYPB*05N.02 (103 kb) both hold GYPB 1 to 5.
        match = self.nothing_observed.match(self.defs, [symbolic(HG01242)])
        self.assertEqual(sorted(m.db.id for m in match), ["GYPB*05N.01", "GYPB*05N.02"])
        self.assertEqual(
            self.given(self.nothing_observed, HG01242),
            [("GYPB*05N.01", "best_guess_exons(GYPB:1-5)")],
        )

    def test_a_row_that_meets_the_criteria_from_the_token_is_matched_from_it(self):
        self.assertEqual(
            self.given(self.nothing_observed, HG01948), [("GYPB*05N.05", "token")]
        )

    def test_hg02275_row_is_too_long_for_the_definition_whose_exons_it_holds(self):
        self.assertEqual(self.given(self.nothing_observed, HG02275), [])

    def test_hg02554_duplication_holds_other_exons_than_gyp_401_02(self):
        self.assertEqual(self.given(self.nothing_observed, HG02554), [])

    def test_the_distance_is_measured_from_the_token(self):
        (match,) = self.nothing_observed.match(self.defs, [symbolic(HG00129_A)])
        self.assertEqual((match.pos_delta, match.len_delta), (7060, 10902))
        self.assertEqual(match.distance, 17962)
        self.assertIsNone(match.form)
        self.assertEqual(describe_exons(match.exons), "RHD:1-10")


class TestADefinitionThatHasBeenObserved(Matchers):
    def test_carriers_are_matched_through_their_form_as_before(self):
        for row, allele in (
            (HG00129_A, "RHD*01N.01"),
            (HG00129_B, "RHD*01N.01"),
            (HG01880, "GYPB*05N.03"),
            (HG01242, "GYPB*05N.01"),
            (HG01948, "GYPB*05N.05"),
        ):
            with self.subTest(sample=row.sample, source=row.source):
                ((got, how),) = self.given(self.as_the_program, row)
                self.assertEqual(got, allele)
                self.assertTrue(how.startswith("form(sv_forms.tsv:"), how)

    def test_the_200_kb_row_is_not_gypb_05n_05(self):
        self.assertEqual(self.given(self.as_the_program, HG02478), [])

    def test_the_200_kb_row_is_why_an_observed_definition_is_marked(self):
        # Were GYPB*05N.05 not marked as observed, its exons would take the row.
        self.assertEqual(
            self.given(self.nothing_observed, HG02478),
            [("GYPB*05N.05", "best_guess_exons(GYPE:1-3,GYPB:1-5)")],
        )

    def test_a_row_outside_every_form_is_not_matched_by_exons(self):
        # NA19238 (aligner A): an RHD deletion row 940 bp below the lowest
        # carrier of the form, in a sample whose assembly has no such deletion.
        row = Row("NA19238", ALIGNER_A, "1", "DEL", 25263261, 25333590, 70329)
        self.assertEqual(self.given(self.as_the_program, row), [])

    def test_the_other_rows_are_given_to_nothing_either_way(self):
        for row in (HG02275, HG02554):
            with self.subTest(sample=row.sample):
                self.assertEqual(self.given(self.as_the_program, row), [])


class TestWhatIsNeverMatchedByExons(Matchers):
    def test_a_definition_written_as_an_insertion(self):
        # RHD*01EL.23's second token, 25385709_INS_5205, gives the stretch of
        # RHCE (exons 5 to 7) that is copied into RHD. Made-up: a duplication
        # row that starts 700 bp before it, is 1,000 bp longer and holds the
        # same exons.
        row = Row("made-up", "made-up", "1", "DUP", 25385009, 25391214, 6205)
        held = load_coding_exons("GRCh38").touched("1", row.start + 1, row.end)
        self.assertEqual(describe_exons(held), "RHCE:5-7")
        self.assertEqual(self.given(self.nothing_observed, row), [])

    def test_a_row_of_another_kind(self):
        # Made-up: HG00129's row as a duplication.
        row = HG00129_A._replace(sample="made-up", row_type="DUP")
        self.assertEqual(self.given(self.nothing_observed, row), [])

    def test_a_definition_that_holds_no_coding_exon(self):
        # A4GALT*N.01, 42701149_del_33kb. Made-up: a row of its size 5 kb on.
        row = Row("made-up", "made-up", "22", "DEL", 42706149, 42739149, 33000)
        self.assertEqual(self.given(self.nothing_observed, row), [])

    def test_a_row_with_no_stretch_of_its_own(self):
        # Made-up: an insertion row of 119 kb inside the stretch of GYP*401.02.
        row = Row("made-up", "made-up", "4", "INS", 144001000, 144001000, 119000)
        self.assertEqual(self.given(self.nothing_observed, row), [])

    def test_nothing_with_an_empty_exon_table(self):
        tokens_alone = SvMatcher(forms={}, exons=CodingExons("GRCh38", []))
        for row in (HG00129_A, HG01880, HG02478):
            with self.subTest(sample=row.sample):
                self.assertEqual(self.given(tokens_alone, row), [])


class TestTheWording(unittest.TestCase):
    def test_a_token_written_as_a_size(self):
        for token in (
            "25272547_DEL_59419",
            "143914828_del_110kb",
            "143999961_dup_119kb",
            "25385709_INS_5205",
        ):
            with self.subTest(token=token):
                self.assertTrue(written_as_a_size(token))

    def test_a_token_that_spells_out_its_sequences(self):
        for token in ("25301629_CGTGGTGACAGCCA_C", "42693456_A_AGCGCCCCTGCACGGCC", ""):
            with self.subTest(token=token):
                self.assertFalse(written_as_a_size(token))

    def test_exons_are_written_without_a_space(self):
        exons = load_coding_exons("GRCh38").touched("4", 143832505, 144032744)
        self.assertEqual(describe_exons(exons), "GYPE:1-3,GYPB:1-5")
        self.assertEqual(describe_exons(()), "")


if __name__ == "__main__":
    unittest.main()
