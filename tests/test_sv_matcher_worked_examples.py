"""Rows of named samples through the matcher, with the shipped database and forms.

Each case is a row as a named sample's file writes it. The row goes through
``SvMatcher.match`` and ``select_best_per_vcf`` against every structural
definition of the database for GRCh38 and the forms shipped beside it, and the
test states which definition it is given to, and whether from the definition's
token or through a recorded form. A failure names the sample and the row.

The definitions are read from the database, never restated, so that the
positions and sizes are the ones the code uses. A definition is named here by
its allele; where several alleles list one token, any of them names it.

Inputs are named by kind: long reads on aligner A, long reads on aligner B
(linear), short reads.
"""

import unittest
from dataclasses import replace
from typing import NamedTuple

from rbceq2.core_logic.large_variants import (
    CodingExons,
    SvEvent,
    SvMatcher,
    load_coding_exons,
    load_db_defs,
    load_forms,
    select_best_per_vcf,
    sequence_indel_event,
)
from rbceq2.core_logic.utils import BeyondLogicError
from rbceq2.db.db import prepare_db

ALIGNER_A = "long reads, aligner A"
ALIGNER_B = "long reads, aligner B (linear)"
SHORT = "short reads"


class Row(NamedTuple):
    """One structural row of one sample, as its file writes it."""

    sample: str
    source: str
    chrom: str
    row_type: str
    start: int
    end: int
    length: int
    genotype: str = "0/1"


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
        sample_value=row.genotype,
        filter_value="PASS",
    )


def stated(sample: str, chrom: str, start: int, ref: str, alt: str) -> SvEvent:
    """The event the reader makes of a row that states its bases."""
    inferred = sequence_indel_event(ref, alt, 10)
    assert inferred is not None, sample
    row_type, signed_length, span = inferred
    return SvEvent(
        chrom=chrom,
        pos=start,
        end=start + span,
        svtype=row_type,
        svlen=signed_length,
        alt=alt,
        id=".",
        qual=".",
        variant=f"{chrom}:{start}_{ref}_{alt}",
        info={},
        sample_fmt="GT",
        sample_value="0/1",
        filter_value="PASS",
    )


# Rows matched from the definition's own token: (row, allele, distance).
FROM_THE_TOKEN = [
    (Row("HG01566", ALIGNER_A, "9", "DEL", 133252414, 133258231, 5817),
     "ABO*O.16", 1 + 183),
    (Row("HG01597", ALIGNER_B, "X", "DEL", 2776660, 2890506, 113846),
     "XG*01N.03", 52 + 154),
    # HG02585 is not a counted carrier of the recorded form of GYPB*05N.01
    # (its row starts 752 bp after the form's highest start) and meets the
    # criteria from the token instead: 51 bp after it, 238 bp longer.
    (Row("HG02585", ALIGNER_A, "4", "DEL", 143914879, 144025117, 110238),
     "GYPB*05N.01", 51 + 238),
    # GE adjudication of 9 December 2026: GE*01.-03.02 for both samples.
    (Row("HG01813", ALIGNER_A, "2", "DEL", 126691001, 126694587, 3586),
     "GE*01.-03.02", 222 + 75),
    (Row("HG01813", ALIGNER_B, "2", "DEL", 126691268, 126694847, 3579),
     "GE*01.-03.02", 45 + 82),
    (Row("HG01932", ALIGNER_A, "2", "DEL", 126691237, 126694821, 3584),
     "GE*01.-03.02", 14 + 77),
    (Row("HG01932", ALIGNER_B, "2", "DEL", 126691264, 126694847, 3583),
     "GE*01.-03.02", 41 + 78),
    # A duplication row and a definition written as an insertion are one kind.
    (Row("NA20867", SHORT, "1", "DUP", 25284749, 25296781, 12032),
     "RHD*01W.150", 0),
    (Row("NA20867", ALIGNER_B, "1", "DUP", 25284749, 25296782, 12033),
     "RHD*01W.150", 1),
]

# Rows matched through a recorded form: (row, allele, the form's lengths,
# distance). Inside the form's ranges a row is at no distance from it.
RHD_FORM_A = (70314, 70476)
RHD_FORM_B = (60996, 61023)
THROUGH_A_FORM = [
    (Row("HG00129", ALIGNER_A, "1", "DEL", 25265487, 25335808, 70321, "1/1"),
     "RHD*01N.01", RHD_FORM_A, 0),
    (Row("HG00129", ALIGNER_B, "1", "DEL", 25268025, 25329024, 61000, "1/1"),
     "RHD*01N.01", RHD_FORM_B, 0),
    # The five samples whose RHD deletion comes from this row in the public
    # truth set: all lie in the linear-aligner form ruled on 9 December 2026.
    (Row("HG00149", ALIGNER_B, "1", "DEL", 25268025, 25329024, 61000),
     "RHD*01N.01", RHD_FORM_B, 0),
    (Row("HG01257", ALIGNER_B, "1", "DEL", 25268025, 25329024, 61000),
     "RHD*01N.01", RHD_FORM_B, 0),
    (Row("HG02478", ALIGNER_B, "1", "DEL", 25268025, 25329024, 61000, "1/1"),
     "RHD*01N.01", RHD_FORM_B, 0),
    (Row("NA20276", ALIGNER_B, "1", "DEL", 25268025, 25329024, 61000),
     "RHD*01N.01", RHD_FORM_B, 0),
    (Row("HG02231", ALIGNER_B, "1", "DEL", 25268009, 25329024, 61016, "1/1"),
     "RHD*01N.01", RHD_FORM_B, 0),
    (Row("HG01242", ALIGNER_A, "4", "DEL", 143914127, 144024365, 110238),
     "GYPB*05N.01", (110236, 110240), 0),
    (Row("HG01880", ALIGNER_A, "4", "DEL", 143983667, 144002273, 18606),
     "GYPB*05N.03", (18606, 18606), 0),
    # The same deletion in the short-read file starts 2 bp before the one
    # start the form records: inside the margin, at a distance of 2.
    (Row("HG01880", SHORT, "4", "DEL", 143983665, 144002271, 18606),
     "GYPB*05N.03", (18606, 18606), 2),
]

# Rows of three definitions whose token sits at the observed place: (row,
# allele, the form's lengths, distance from the token). The carriers meet the
# criteria from the token; the form line records that the definition has been
# observed, and inside it the row is at no distance.
OBSERVED_AT_THE_TOKEN = [
    (Row("HG01948", ALIGNER_A, "4", "DEL", 143858891, 144082966, 224075),
     "GYPB*05N.05", (224075, 224076), 75),
    (Row("HG01241", ALIGNER_A, "4", "DEL", 143991846, 144095101, 103255),
     "GYPB*05N.02", (103254, 103259), 127 + 255),
    (Row("HG00692", ALIGNER_A, "4", "DUP", 143999961, 144119263, 119302),
     "GYP*401.02", (119302, 119302), 302),
]

# Rows given to no definition: (row, what the row is).
NOT_MATCHED = [
    (Row("HG02478", ALIGNER_A, "4", "DEL", 143832504, 144032744, 200240),
     "the 200 kb row: 26,387 bp before GYPB*05N.05 and 23,760 bp shorter"),
    (Row("HG02275", ALIGNER_A, "4", "DEL", 143886876, 144005161, 118285),
     "6,419 bp after GYPB*01N"),
    (Row("HG03729", ALIGNER_A, "4", "DEL", 143990188, 144069062, 78874),
     "1,531 bp before GYPB*05N.02 and 24,126 bp shorter"),
    (Row("HG02554", ALIGNER_A, "4", "DUP", 143998734, 144118050, 119316),
     "1,227 bp before GYP*401.02"),
    (Row("HG02111", SHORT, "4", "DUP", 143985485, 144079392, 93907),
     "14,476 bp before GYP*401.02 and 25,093 bp shorter"),
    (Row("HG02678", SHORT, "4", "DUP", 143985485, 144079392, 93907),
     "14,476 bp before GYP*401.02 and 25,093 bp shorter"),
    (Row("NA20867", ALIGNER_B, "1", "INS", 25296760, 25296760, 11930),
     "an insertion row 12,011 bp after RHD*01W.150, itself an insertion"),
    # A row typed as a copy-number row is not a deletion row, whatever it
    # spans. Depth rows are not read against the RHD deletion yet.
    (Row("HG00129", SHORT, "1", "CNV", 25271073, 25331683, 60610, "1/1"),
     "a copy-number row over the RHD deletion"),
]


class TestNamedRowsThroughTheMatcher(unittest.TestCase):
    """What each named row is given to, with the shipped database and forms."""

    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"),
            exons=load_coding_exons("GRCh38"),
        )
        cls.token_of = {d.id: d.raw for d in cls.defs}

    def given_to(self, *events: SvEvent):
        """Run the rows of one file through matching and selection."""
        return select_best_per_vcf(self.matcher.match(self.defs, events))

    def only_match(self, event: SvEvent, label: str):
        """The one definition a single row is given to."""
        selected = self.given_to(event)
        self.assertEqual(len(selected), 1, label)
        return selected[0]

    def test_rows_matched_from_the_token(self):
        for row, allele, distance in FROM_THE_TOKEN:
            label = f"{row.sample}, {row.source}: {row.chrom}:{row.start}"
            with self.subTest(row=label, definition=allele):
                match = self.only_match(symbolic(row), label)
                self.assertEqual(match.db.raw, self.token_of[allele], label)
                self.assertEqual(match.matched_by, "token", label)
                self.assertEqual(match.distance, distance, label)

    def test_rows_matched_through_a_form(self):
        for row, allele, form_lengths, distance in THROUGH_A_FORM:
            label = f"{row.sample}, {row.source}: {row.chrom}:{row.start}"
            with self.subTest(row=label, definition=allele):
                match = self.only_match(symbolic(row), label)
                self.assertEqual(match.db.raw, self.token_of[allele], label)
                self.assertIsNotNone(match.form, label)
                self.assertEqual(
                    (match.form.length_low, match.form.length_high),
                    form_lengths,
                    label,
                )
                self.assertTrue(match.matched_by.startswith("form("), label)
                self.assertEqual(match.distance, distance, label)

    def test_rows_of_a_definition_observed_at_its_token(self):
        from_tokens_alone = SvMatcher(forms={}, exons=CodingExons("GRCh38", []))
        for row, allele, form_lengths, from_token in OBSERVED_AT_THE_TOKEN:
            label = f"{row.sample}, {row.source}: {row.chrom}:{row.start}"
            with self.subTest(row=label, definition=allele):
                match = self.only_match(symbolic(row), label)
                self.assertEqual(match.db.raw, self.token_of[allele], label)
                self.assertEqual(
                    (match.form.length_low, match.form.length_high),
                    form_lengths,
                    label,
                )
                self.assertEqual(match.distance, 0, label)
                (alone,) = from_tokens_alone.match(self.defs, [symbolic(row)])
                self.assertEqual(
                    (alone.db.id, alone.matched_by, alone.distance),
                    (allele, "token", from_token),
                    label,
                )

    def test_rows_given_to_no_definition(self):
        for row, why in NOT_MATCHED:
            label = f"{row.sample}, {row.source}: {row.chrom}:{row.start} ({why})"
            with self.subTest(row=label):
                self.assertEqual(self.given_to(symbolic(row)), [], label)

    def test_hg03484_long_read_row_is_not_given_to_jk_01n_09(self):
        """The 26 bp row 20 bp after the 24 bp definition: direction of 9 December."""
        row = stated("HG03484", "18", 45730345, "AGAGTGGACAGCCCCACTATGGTTAGG", "A")
        self.assertEqual(self.given_to(row), [])

    def test_hg03484_short_read_row_is_given_to_jk_01n_09(self):
        """Short reads: the row is the definition, base for base."""
        row = stated("HG03484", "18", 45730325, "AGGACAGCCCCACTATGGTTAGAGT", "A")
        match = self.only_match(row, "HG03484, short reads")
        self.assertEqual(match.db.raw, self.token_of["JK*01N.09"])
        self.assertEqual((match.distance, match.matched_by), (0, "token"))

    def test_hg01813_and_hg01932_are_not_given_to_ge_01_03_01(self):
        """Before the criteria the tie-break among zero scores gave GE*01.-03.01."""
        other = self.token_of["GE*01.-03.01"]
        for row, allele, _ in FROM_THE_TOKEN:
            if allele != "GE*01.-03.02":
                continue
            with self.subTest(sample=row.sample, source=row.source):
                matched = self.matcher.match(self.defs, [symbolic(row)])
                self.assertNotIn(other, {m.db.raw for m in matched})

    def test_hg01258_row_fits_two_ge_definitions_and_goes_to_the_closest(self):
        """Aligner A: DEL 2:126,690,215-126,693,824, 3,609 bp.

        1 bp after GE*01.-02.01, and of its length; 236 bp before GE*01.-03.03
        and 41 bp shorter. Both meet the criteria. The row goes to the closest.
        """
        row = symbolic(
            Row("HG01258", ALIGNER_A, "2", "DEL", 126690215, 126693824, 3609)
        )
        matched = {m.db.raw: m.distance for m in self.matcher.match(self.defs, [row])}
        self.assertEqual(
            matched,
            {self.token_of["GE*01.-02.01"]: 1, self.token_of["GE*01.-03.03"]: 277},
        )
        match = self.only_match(row, "HG01258, long reads, aligner A")
        self.assertEqual(match.db.raw, self.token_of["GE*01.-02.01"])

    def test_two_different_rows_in_one_form_cannot_be_chosen_between(self):
        """A made-up file holding the RHD deletion rows of two carriers.

        HG00129's row (25,265,487-25,335,808, 1/1) and HG00149's
        (25,265,487-25,335,807, 0/1) are both inside the aligner A form, so
        both are at no distance from it. They state different genotypes, and
        nothing says which to report: the run stops, in either order.
        """
        first = symbolic(
            Row("HG00129", ALIGNER_A, "1", "DEL", 25265487, 25335808, 70321, "1/1")
        )
        second = symbolic(
            Row("HG00149", ALIGNER_A, "1", "DEL", 25265487, 25335807, 70320, "0/1")
        )
        for events in ((first, second), (second, first)):
            with self.assertRaises(BeyondLogicError) as caught:
                self.matcher.match(self.defs, events)
            self.assertIn("25272547_DEL_59419", str(caught.exception))

    def test_hg03548_row_written_as_the_definition_is_taken_over_its_twin(self):
        """Public truth file: the 37 bp insertion of RHD*08N.01 written twice.

        One row is the definition base for base (T to T plus 37 bases, 1|0 in
        phase set 25210902). The other is a structural row for the same
        insertion (INS, SVLEN 37, 0/1). Both are at the definition's position
        and of its length, so neither is closer. The row written as the
        definition is taken, in either order.
        """
        inserted = "CTTACTGGGTTTTATTGCAGACAGACTACCACATGAA"
        own = replace(
            stated("HG03548", "1", 25300925, "T", "T" + inserted),
            sample_fmt="GT:PS",
            sample_value="1|0:25210902",
        )
        twin = SvEvent(
            chrom="1", pos=25300925, end=25300925, svtype="INS", svlen=37,
            alt=inserted, id=".", qual="57", variant="1:25300925_ins_37bp",
            info={}, sample_fmt="GT", sample_value="0/1", filter_value="PASS",
        )
        token = self.token_of["RHD*08N.01"]
        self.assertEqual(own.variant, f"1:{token}")
        for events in ((own, twin), (twin, own)):
            matched = self.matcher.match(self.defs, events)
            self.assertEqual([m.db.raw for m in matched], [token])
            self.assertIs(matched[0].vcf, own)

    def test_two_tied_rows_neither_written_as_the_definition_still_stop(self):
        """Made up from HG03548's structural row: the same row with 1/1 beside it."""
        inserted = "CTTACTGGGTTTTATTGCAGACAGACTACCACATGAA"
        first = SvEvent(
            chrom="1", pos=25300925, end=25300925, svtype="INS", svlen=37,
            alt=inserted, id=".", qual="57", variant="1:25300925_ins_37bp",
            info={}, sample_fmt="GT", sample_value="0/1", filter_value="PASS",
        )
        second = replace(first, sample_value="1/1")
        for events in ((first, second), (second, first)):
            with self.assertRaises(BeyondLogicError):
                self.matcher.match(self.defs, events)

    def test_without_the_forms_the_rhd_deletion_rows_are_not_matched(self):
        """The forms are what carries these rows; the criteria alone do not."""
        from_tokens_alone = SvMatcher(forms={}, exons=CodingExons("GRCh38", []))
        for row, allele, _, _ in THROUGH_A_FORM:
            with self.subTest(sample=row.sample, source=row.source):
                matched = from_tokens_alone.match(self.defs, [symbolic(row)])
                self.assertEqual(matched, [])


if __name__ == "__main__":
    unittest.main()
