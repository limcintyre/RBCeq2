"""An undetermined genotype is its own report class, not a detected variant."""
import unittest

import pandas as pd

from rbceq2.IO import PDF_reports as pdf
from rbceq2.IO.PDF_reports import (
    ROW_NON_REFERENCE,
    ROW_REFERENCE,
    ROW_UNDETERMINED,
    _build_table_from_keys,
    _create_consolidated_table,
    _is_undetermined,
    _row_class,
    _setup_styles,
    _summary_part,
)


def backgrounds(table) -> dict[int, object]:
    """Last background colour set for each data row of a report table."""
    colours = {}
    for command in table._bkgrndcmds:
        if command[0] == "BACKGROUND" and command[1][1] == command[2][1]:
            colours[command[1][1]] = command[3]
    return colours


class TestRowClass(unittest.TestCase):
    def test_no_genotype_at_all_is_undetermined(self):
        self.assertEqual(
            _row_class("CROM", "Undetermined/Undetermined"), ROW_UNDETERMINED
        )
        self.assertEqual(
            _row_class("HPA17", "Undetermined/Undetermined"), ROW_UNDETERMINED
        )

    def test_reference_beside_undetermined_names_no_variant(self):
        self.assertEqual(_row_class("CROM", "CROM*01/Undetermined"), ROW_UNDETERMINED)

    def test_named_variant_beside_undetermined_is_non_reference(self):
        self.assertEqual(
            _row_class("KN", "KN*01.-05/Undetermined"), ROW_NON_REFERENCE
        )

    def test_named_pairs_with_one_undetermined_candidate_are_non_reference(self):
        cell = "KN*01.-05+KN*01.10/KN*01W,KN*01.-05+KN*01.10+KN*01W/Undetermined"
        self.assertEqual(_row_class("KN", cell), ROW_NON_REFERENCE)

    def test_classes_without_an_undetermined_slot_are_unchanged(self):
        self.assertEqual(_row_class("CROM", "CROM*01/CROM*01"), ROW_REFERENCE)
        self.assertEqual(_row_class("KEL", "KEL*02/KEL*02.03"), ROW_NON_REFERENCE)
        self.assertEqual(_row_class("XK", "XK*01/-"), ROW_NON_REFERENCE)
        self.assertEqual(_row_class("CROM", None), ROW_REFERENCE)
        self.assertEqual(_row_class("CROM", ""), ROW_REFERENCE)

    def test_unknown_system_is_undetermined_only_when_nothing_is_named(self):
        self.assertEqual(
            _row_class("NOVEL", "Undetermined/Undetermined"), ROW_UNDETERMINED
        )
        self.assertEqual(_row_class("NOVEL", "NOVEL*01/Undetermined"), ROW_REFERENCE)

    def test_is_undetermined_ignores_missing_values(self):
        self.assertFalse(_is_undetermined("CROM", None))
        self.assertFalse(_is_undetermined("CROM", float("nan")))
        self.assertFalse(_is_undetermined("CROM", ""))


class TestSummaryPart(unittest.TestCase):
    def test_no_undetermined_rows_reads_as_before(self):
        self.assertEqual(
            _summary_part(18, 0, 51, "blood group system"),
            "18 of 51 blood group systems show non-reference genotypes",
        )
        self.assertEqual(
            _summary_part(1, 0, 1, "HPA system"),
            "1 of 1 HPA system shows non-reference genotype",
        )

    def test_undetermined_rows_are_counted_apart(self):
        self.assertEqual(
            _summary_part(2, 6, 35, "HPA system"),
            "2 of 35 HPA systems show non-reference genotypes, 6 undetermined",
        )


class TestTableShading(unittest.TestCase):
    KEYS = ["CROM", "GYPA", "KEL", "KN"]
    GENOTYPES = {
        "CROM": "CROM*01/CROM*01",
        "GYPA": "Undetermined/Undetermined",
        "KEL": "KEL*02/KEL*02.03",
        "KN": "KN*01.-05/KN*01.10,KN*01.-05+KN*01.10/Undetermined",
    }

    def setUp(self):
        self.sample_data = {
            "genotype": pd.Series(self.GENOTYPES),
            "alpha": None,
            "numeric": None,
        }
        self.styles = _setup_styles()

    def test_counts_keep_undetermined_out_of_non_reference(self):
        _, non_reference, undetermined = _build_table_from_keys(
            self.KEYS, self.sample_data, self.styles
        )
        self.assertEqual((non_reference, undetermined), (2, 1))

    def test_each_class_has_its_own_shade(self):
        table, _, _ = _build_table_from_keys(
            self.KEYS, self.sample_data, self.styles
        )
        colours = backgrounds(table)
        self.assertEqual(colours[1], pdf.DEFAULT_ROW_COLOR_EVEN)  # CROM
        self.assertEqual(colours[2], pdf.UNDETERMINED_COLOR)  # GYPA
        self.assertEqual(colours[3], pdf.HIGHLIGHT_COLOR)  # KEL
        self.assertEqual(colours[4], pdf.HIGHLIGHT_COLOR)  # KN
        self.assertNotEqual(pdf.UNDETERMINED_COLOR, pdf.HIGHLIGHT_COLOR)

    def test_blood_group_and_platelet_counts_are_reported_apart(self):
        genotypes = dict(self.GENOTYPES)
        genotypes.update(
            {"HPA1": "HPA1*01/HPA1*02", "HPA17": "Undetermined/Undetermined"}
        )
        sample_data = {
            "genotype": pd.Series(genotypes),
            "alpha": None,
            "numeric": None,
        }
        _, bg, hpa, bg_undetermined, hpa_undetermined = _create_consolidated_table(
            sample_data, set(genotypes), self.styles
        )
        self.assertEqual((bg, hpa, bg_undetermined, hpa_undetermined), (2, 1, 1, 1))

    def test_no_data_reports_no_counts(self):
        _, *counts = _create_consolidated_table(
            {"genotype": None, "alpha": None, "numeric": None}, set(), self.styles
        )
        self.assertEqual(counts, [0, 0, 0, 0])


if __name__ == "__main__":
    unittest.main()
