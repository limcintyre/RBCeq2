"""The matching criteria for one row against one definition, on named examples.

Each case is a row from a named sample's file set against a database token,
with the verdict the criteria give. The definition is read from its token by
``parse_db_token`` so that its position and size are the ones the code uses.
A failure names the sample, the row and the definition.

The criteria are tested alone here: start and length only. Whether a row and a
definition are the same kind, and rows matched through a recorded form of a
definition, are outside these tests. Where a carrier is "not met by the
criteria alone", that is the verdict of the start and length test and nothing
more.

Inputs are named by kind: long reads on aligner A, long reads on aligner B
(linear), short reads.
"""

import unittest
from typing import NamedTuple

from rbceq2.core_logic.large_variants import (
    EXACT_BELOW_BP,
    meets_matching_criteria,
    parse_db_token,
    sequence_indel_event,
)


class Case(NamedTuple):
    """One row of one sample against one definition."""

    sample: str
    source: str
    allele: str
    chrom: str
    token: str
    row_start: int
    row_length: int
    expected: bool
    why: str


def bases(ref: str, alt: str) -> int:
    """Length of a row that states its bases, as the reader measures it."""
    event = sequence_indel_event(ref, alt, 1)
    assert event is not None
    return abs(event[1])


JK_01N_09 = "45730325_AGGACAGCCCCACTATGGTTAGAGT_A"
RHD_01N_36 = "25317005_GCTTCCAGGTC_G"

# Definitions under 30 bp: same position and same length, or no match.
UNDER_30_BP = [
    Case(
        "NA20539", "long reads, aligner A", "VEL*01N.01", "1",
        "3775433_AGTCAGCCTAGGGGCTGT_A",
        3775433, bases("AGTCAGCCTAGGGGCTGT", "A"), True,
        "17 bp definition, the same row",
    ),
    Case(
        "HG03485", "long reads, aligner A", "JK*01N.09", "18", JK_01N_09,
        45730325, bases("AGGACAGCCCCACTATGGTTAGAGT", "A"), True,
        "24 bp definition, the same row",
    ),
    Case(
        "HG03484", "short reads", "JK*01N.09", "18", JK_01N_09,
        45730325, bases("AGGACAGCCCCACTATGGTTAGAGT", "A"), True,
        "24 bp definition, the same row",
    ),
    Case(
        "HG03484", "long reads, aligner A", "JK*01N.09", "18", JK_01N_09,
        45730345, bases("AGAGTGGACAGCCCCACTATGGTTAGG", "A"), False,
        "26 bp row 20 bp after a 24 bp definition",
    ),
    Case(
        "HG03838", "long reads, aligner A", "RHD*01N.44", "1",
        "25328895_CAGTTTCCTCATTTGGCTGTTGG_C",
        25328873, bases("AAAAATGTTTG", "A"), False,
        "10 bp row 22 bp before a 22 bp definition",
    ),
    Case(
        "NA19019", "long reads, aligner A", "RHD*01N.28", "1",
        "25306631_CTCCATCATGGGCTACA_C",
        25306766, bases("TCCCCTCCAAC", "T"), False,
        "10 bp row 135 bp after a 16 bp definition",
    ),
    Case(
        "NA19661", "long reads, aligner A", "ABCB6*01N.21", "2",
        "219215026_TAGATGATGCCAA_T",
        219215089, bases("GGGCAGGTCAAGTGAAT", "G"), False,
        "16 bp row 63 bp after a 12 bp definition",
    ),
    Case(
        "HG04025", "long reads, aligner A", "LW*05N.01", "19",
        "10287356_TGACCTGCGCA_T",
        10287176, bases("AGTTCGTGGCT", "A"), False,
        "10 bp row 180 bp before a 10 bp definition: length equal, place not",
    ),
    Case(
        "HG02364", "long reads, aligner A", "RHCE*03.31", "1",
        "25402722_AGCACTCATG_A",
        25402798, bases("CTCATTCATTCAT", "C"), False,
        "12 bp row 76 bp after a 9 bp definition",
    ),
    Case(
        "HG02285", "long reads, aligner A", "RHD*01N.36", "1", RHD_01N_36,
        25316807, bases("GCCTCCCTCCCTC", "G"), False,
        "12 bp row 198 bp before a 10 bp definition",
    ),
    Case(
        "HG03793", "long reads, aligner A", "RHD*01N.36", "1", RHD_01N_36,
        25317147, bases("CCGTGTGGCTGGA", "C"), False,
        "12 bp row 142 bp after a 10 bp definition",
    ),
    Case(
        "HG04210", "long reads, aligner A", "RHD*01N.41", "1",
        "25290660_AGTGCTTTGTCG_A",
        25290495, bases("GGGTAGAAATCTT", "G"), False,
        "12 bp row 165 bp before an 11 bp definition",
    ),
]

RHD_01N_01 = "25272547_DEL_59419"
GYPB_05N_01 = "143914828_del_110kb"
GYPB_05N_02 = "143991719_del_103kb"
GYPB_05N_05 = "143858891_del_224kb"
GYP_401_02 = "143999961_dup_119kb"

# Definitions of 30 bp and over: start within 300 bp (twice the size if that
# is less), length within 0.2 x size.
FROM_30_BP = [
    Case(
        "HG01948", "long reads, aligner A", "GYPB*05N.05", "4", GYPB_05N_05,
        143858891, 224075, True,
        "at the definition's position, 75 bp longer",
    ),
    Case(
        "HG02478", "long reads, aligner A", "GYPB*05N.05", "4", GYPB_05N_05,
        143832504, 200240, False,
        "the 200 kb row: 26,387 bp before, 23,760 bp shorter",
    ),
    Case(
        "HG02585", "long reads, aligner A", "GYPB*05N.01", "4", GYPB_05N_01,
        143914879, 110238, True,
        "51 bp after, 238 bp longer",
    ),
    Case(
        "HG01242", "long reads, aligner A", "GYPB*05N.01", "4", GYPB_05N_01,
        143914127, 110238, False,
        "701 bp before: a carrier not met by the criteria alone",
    ),
    Case(
        "HG01241", "long reads, aligner A", "GYPB*05N.02", "4", GYPB_05N_02,
        143991846, 103255, True,
        "127 bp after, 255 bp longer",
    ),
    Case(
        "HG03729", "long reads, aligner A", "GYPB*05N.02", "4", GYPB_05N_02,
        143990188, 78874, False,
        "1,531 bp before and 24,126 bp shorter",
    ),
    Case(
        "HG00129", "long reads, aligner A", "RHD*01N.01", "1", RHD_01N_01,
        25265487, 70321, False,
        "7,060 bp before: a carrier not met by the criteria alone",
    ),
    Case(
        "HG00129", "long reads, aligner B (linear)", "RHD*01N.01", "1",
        RHD_01N_01, 25268025, 60999, False,
        "4,522 bp before; the length alone, 1,580 bp longer, is inside",
    ),
    Case(
        "HG00129", "short reads, copy-number row", "RHD*01N.01", "1",
        RHD_01N_01, 25271073, 60610, False,
        "1,474 bp before; the length alone, 1,191 bp longer, is inside",
    ),
    Case(
        "HG01880", "long reads, aligner A", "GYPB*05N.03", "4",
        "143990949_del_19kb", 143983667, 18606, False,
        "7,282 bp before: a carrier not met by the criteria alone",
    ),
    Case(
        "HG02275", "long reads, aligner A", "GYPB*01N", "4",
        "143880457_del_121kb", 143886876, 118285, False,
        "6,419 bp after",
    ),
    Case(
        "NA20867", "long reads, aligner A", "GYPA*01N", "4",
        "144001224_del_119kb", 144000077, 119302, False,
        "1,147 bp before; the length alone, 302 bp longer, is inside",
    ),
    Case(
        "HG00692", "long reads, aligner A", "GYP*401.02", "4", GYP_401_02,
        143999961, 119302, True,
        "at the definition's position, 302 bp longer",
    ),
    Case(
        "HG02554", "long reads, aligner A", "GYP*401.02", "4", GYP_401_02,
        143998734, 119316, False,
        "1,227 bp before",
    ),
    Case(
        "HG01566", "long reads, aligner A", "ABO*O.16", "9",
        "133252413_del_6kb", 133252414, 5817, True,
        "1 bp after, 183 bp shorter",
    ),
    Case(
        "HG03074", "long reads, aligner B (linear)", "ABO*O.16", "9",
        "133252413_del_6kb", 133252416, 5814, True,
        "3 bp after, 186 bp shorter",
    ),
    Case(
        "HG01597", "long reads, aligner B (linear)", "XG*01N.03", "X",
        "2776608_del_114kb", 2776660, 113846, True,
        "52 bp after, 154 bp shorter",
    ),
]


class TestWorkedExamples(unittest.TestCase):
    """Named rows against named definitions."""

    def check(self, cases: list[Case], under_30_bp: bool) -> None:
        for case in cases:
            definition = parse_db_token(case.chrom, case.token, case.allele)
            self.assertIsNotNone(definition, case.token)
            with self.subTest(
                sample=case.sample,
                source=case.source,
                definition=f"{case.allele} {case.chrom}:{case.token}",
                row=f"{case.chrom}:{case.row_start} length {case.row_length}",
                why=case.why,
            ):
                self.assertEqual(definition.length < EXACT_BELOW_BP, under_30_bp)
                self.assertIs(
                    meets_matching_criteria(
                        definition.pos,
                        definition.length,
                        case.row_start,
                        case.row_length,
                    ),
                    case.expected,
                )

    def test_definitions_under_30_bp_are_matched_exactly(self):
        self.check(UNDER_30_BP, under_30_bp=True)

    def test_definitions_of_30_bp_and_over_take_the_fixed_allowance(self):
        self.check(FROM_30_BP, under_30_bp=False)

    def test_hg03484_26_bp_row_does_not_match_jk_01n_09(self):
        """The 26 bp row at 18:45,730,345 against the 24 bp definition."""
        definition = parse_db_token("18", JK_01N_09, "JK*01N.09")
        self.assertEqual((definition.pos, definition.length), (45730325, 24))
        self.assertFalse(
            meets_matching_criteria(definition.pos, definition.length, 45730345, 26)
        )

    def test_200_kb_row_does_not_match_gypb_05n_05(self):
        """The row 4:143,832,504 of 200,240 bp against the 224 kb definition."""
        definition = parse_db_token("4", GYPB_05N_05, "GYPB*05N.05")
        self.assertEqual((definition.pos, definition.length), (143858891, 224000))
        self.assertFalse(
            meets_matching_criteria(
                definition.pos, definition.length, 143832504, 200240
            )
        )


class TestEdgesOfTheCriteria(unittest.TestCase):
    """The limits themselves, on made-up positions."""

    START = 1_000_000

    def fits(self, size: int, start_shift: int, length_shift: int) -> bool:
        return meets_matching_criteria(
            self.START, size, self.START + start_shift, size + length_shift
        )

    def test_29_bp_definition_is_exact_only(self):
        self.assertTrue(self.fits(29, 0, 0))
        for start_shift, length_shift in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            with self.subTest(start_shift=start_shift, length_shift=length_shift):
                self.assertFalse(self.fits(29, start_shift, length_shift))

    def test_30_bp_definition_takes_twice_its_size_and_a_fifth(self):
        for start_shift in (60, -60):
            self.assertTrue(self.fits(30, start_shift, 0), start_shift)
        for start_shift in (61, -61):
            self.assertFalse(self.fits(30, start_shift, 0), start_shift)
        for length_shift in (6, -6):
            self.assertTrue(self.fits(30, 0, length_shift), length_shift)
        for length_shift in (7, -7):
            self.assertFalse(self.fits(30, 0, length_shift), length_shift)

    def test_start_allowance_stops_growing_at_300_bp(self):
        self.assertTrue(self.fits(149, 298, 0))
        self.assertFalse(self.fits(149, 299, 0))
        for size in (150, 1_000, 59_419, 224_000):
            with self.subTest(size=size):
                self.assertTrue(self.fits(size, 300, 0))
                self.assertTrue(self.fits(size, -300, 0))
                self.assertFalse(self.fits(size, 301, 0))
                self.assertFalse(self.fits(size, -301, 0))

    def test_length_allowance_is_a_fifth_of_the_size_at_every_size(self):
        for size, inside in ((37, 7), (1_000, 200), (224_000, 44_800)):
            with self.subTest(size=size):
                self.assertTrue(self.fits(size, 0, inside))
                self.assertTrue(self.fits(size, 0, -inside))
                self.assertFalse(self.fits(size, 0, inside + 1))
                self.assertFalse(self.fits(size, 0, -inside - 1))

    def test_start_and_length_must_both_be_inside(self):
        self.assertTrue(self.fits(1_000, 300, 200))
        self.assertFalse(self.fits(1_000, 301, 200))
        self.assertFalse(self.fits(1_000, 300, 201))

    def test_the_line_is_on_the_definitions_size_not_the_rows(self):
        # A 29 bp definition and a 31 bp row: exact only, so no match.
        self.assertFalse(meets_matching_criteria(self.START, 29, self.START, 31))
        # A 31 bp definition and a 29 bp row: the allowance applies.
        self.assertTrue(meets_matching_criteria(self.START, 31, self.START, 29))


if __name__ == "__main__":
    unittest.main()
