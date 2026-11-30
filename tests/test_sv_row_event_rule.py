"""The rule for which untyped rows carry a structural event, and its agreement
with the structural reader."""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    SvReader,
    sequence_indel_event,
    untyped_row_can_emit_event,
)

SEQUENCE_REFS = ["A", "AC", "ACGTACGTA", "ACGTACGTAC", "ACGTACGTACGTACGTACGTA"]
SEQUENCE_ALTS = [
    "C",
    "AC",
    "ACGTACGTA",
    "ACGTACGTAC",
    "ACGTACGTACGTACGTACGTA",
    "C,<NON_REF>",
    "AC,<NON_REF>",
    "ACGTACGTAC,<NON_REF>",
    "ACGTACGTACGTACGTACGTA,<NON_REF>",
    "C,<*>",
    "C,G",
    "C,ACGTACGTACGT",
    "*",
    ".",
]
SYMBOLIC_ALTS = ["<DEL>", "<DUP>", "<INS>", "<BND>", "<NON_REF>", "<*>"]
THRESHOLDS = [1, 2, 5, 9, 10, 11, 50]


def reader_emits(ref: str, alt: str, min_size: int, info: str = ".") -> bool:
    """Does SvReader emit an event for this single row?"""
    frame = pd.DataFrame(
        {
            "CHROM": ["1"],
            "POS": [1000],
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
    return bool(list(SvReader(frame, min_size=min_size).events()))


class TestSequenceIndelEvent(unittest.TestCase):
    def test_deletion_is_typed_from_first_alt(self):
        self.assertEqual(
            sequence_indel_event("ACGTACGTACGTA", "A,<NON_REF>", 10),
            ("DEL", -12, 13),
        )

    def test_insertion_is_typed_from_first_alt(self):
        self.assertEqual(
            sequence_indel_event("A", "ACGTACGTACGTA", 10), ("INS", 12, 1)
        )

    def test_equal_lengths_are_an_indel_of_no_net_length(self):
        self.assertEqual(
            sequence_indel_event("ACGTACGTAC", "TGCATGCATG", 10),
            ("INDEL", 0, 10),
        )

    def test_short_sequences_carry_no_event(self):
        self.assertIsNone(sequence_indel_event("A", "C", 10))
        self.assertIsNone(sequence_indel_event("ACG", "A", 10))

    def test_wholly_symbolic_alt_is_not_typed_from_sequence(self):
        self.assertIsNone(sequence_indel_event("N", "<DEL>", 10))


class TestUntypedRowCanEmitEvent(unittest.TestCase):
    def test_single_base_change_beside_placeholder_cannot_emit(self):
        self.assertFalse(untyped_row_can_emit_event("A", "C,<NON_REF>", 10))

    def test_short_indel_beside_placeholder_cannot_emit(self):
        self.assertFalse(untyped_row_can_emit_event("ACGT", "A,<NON_REF>", 10))

    def test_short_indel_can_emit_under_a_lower_threshold(self):
        self.assertTrue(untyped_row_can_emit_event("ACGTAC", "A,<NON_REF>", 5))

    def test_long_deletion_beside_placeholder_can_emit(self):
        self.assertTrue(
            untyped_row_can_emit_event("ACGTACGTACGTA", "A,<NON_REF>", 10)
        )

    def test_wholly_symbolic_alt_is_never_ruled_out(self):
        for alt in SYMBOLIC_ALTS:
            with self.subTest(alt=alt):
                self.assertTrue(untyped_row_can_emit_event("N", alt, 10))


class TestAgreementWithReader(unittest.TestCase):
    def test_sequence_rows_agree_with_reader_at_every_threshold(self):
        for min_size in THRESHOLDS:
            for ref in SEQUENCE_REFS:
                for alt in SEQUENCE_ALTS:
                    with self.subTest(min_size=min_size, ref=ref, alt=alt):
                        self.assertEqual(
                            untyped_row_can_emit_event(ref, alt, min_size),
                            reader_emits(ref, alt, min_size),
                        )

    def test_reader_never_emits_a_row_the_rule_excludes(self):
        infos = [".", "END=1500", "END=1005"]
        for min_size in THRESHOLDS:
            for alt in SYMBOLIC_ALTS:
                for info in infos:
                    with self.subTest(min_size=min_size, alt=alt, info=info):
                        if reader_emits("N", alt, min_size, info):
                            self.assertTrue(
                                untyped_row_can_emit_event("N", alt, min_size)
                            )

    def test_typed_rows_still_reach_the_reader(self):
        self.assertTrue(
            reader_emits("N", "<DEL>", 10, "SVTYPE=DEL;END=1070;SVLEN=-70")
        )
        self.assertTrue(
            reader_emits("N", "<DUP>", 10, "SVTYPE=DUP;END=1074;SVLEN=74")
        )


if __name__ == "__main__":
    unittest.main()
