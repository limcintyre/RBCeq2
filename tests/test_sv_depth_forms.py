"""Forms recorded from rows that state a loss or a gain from depth alone.

The edge of a depth row is where the depth changes, not where a junction
lies, so the shape such a row has for a definition is recorded on lines of
its own kind: ``LOSS`` and ``GAIN``. A line of those kinds is fitted only by
a depth-alone row, and a depth-alone row by no line of another kind.

The forms file as shipped has no such line yet; the lines here are given to
the matcher directly. The rows are those of named samples in their short-read
files (GRCh38), with INFO cut down to the fields the reader uses and the row
ids shortened. Rows said to be made up are in no file measured.
"""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    FORM_COLUMNS,
    FORM_ROW_KINDS,
    GAIN_FORM_KIND,
    LOSS_FORM_KIND,
    SvForm,
    SvMatcher,
    SvReader,
    fits_form,
    form_kind_of_row,
    load_coding_exons,
    load_db_defs,
    load_forms,
    parse_forms,
)
from rbceq2.db.db import prepare_db

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
GYP_401_02 = "143999961_dup_119kb"


def copy_number_row(chrom, pos, end, alt, sample, claim="D"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        chrom, pos, f"ROW.{pos}", "N", alt, "50", "PASS",
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM={claim}", "GT:CN", sample,
    )


# The whole-gene RHD deletion as depth alone writes it: the two shapes ruled
# on 9 December. HG00129 has the first, HG00252 and HG02012 the second.
HG00129 = copy_number_row("chr1", 25271073, 25331683, "<DEL>", "1/1:0")
HG00252 = copy_number_row("chr1", 25273063, 25331683, "<DEL>", "0/1:1")
# HG00099: the first piece of a deletion written in two rows.
HG00099 = copy_number_row("chr1", 25271073, 25283065, "<DEL>", "0/1:1")
# HG02283: RHD exons 4 to 7, the loss of the 16 kb conversion.
HG02283 = copy_number_row("chr1", 25294315, 25310557, "<DEL>", "0/1:1")
# HG00651: the duplication from GYPB to GYPA as depth alone writes it.
HG00651 = copy_number_row("chr4", 143999879, 144119377, "<DUP>", "./1:3")
# HG00622: the same duplication in a row that claims depth and a junction.
HG00622 = copy_number_row("chr4", 143999708, 144119011, "<DUP>", "./1:3", claim="DJ")


def depth_form(token, kind, chrom, start, end, line):
    return SvForm(
        build="GRCh38", chrom=chrom, token=token, row_kind=kind,
        start_low=start, start_high=start, end_low=end, end_high=end,
        length_low=end - start, length_high=end - start, carriers=1,
        examples="named in the test", input_kind="short reads, depth",
        ruled="2026-12-09, maintainer", note="", line=line,
    )


# The two shapes of the RHD deletion, one line each, as ruled on 15 December.
RHD_LOSS_LINES = (
    depth_form(RHD_DELETION, LOSS_FORM_KIND, "1", 25271073, 25331683, 2),
    depth_form(RHD_DELETION, LOSS_FORM_KIND, "1", 25273063, 25331683, 3),
)
# Made up: the shape of HG00651's row as a line. No gain shape is ruled yet.
GYP_GAIN_LINE = depth_form(GYP_401_02, GAIN_FORM_KIND, "4", 143999879, 144119377, 4)


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class TestTheKindOfARow(unittest.TestCase):
    def test_a_depth_alone_row_is_a_loss_or_a_gain(self):
        (loss,) = events(HG00252)
        (gain,) = events(HG00651)
        self.assertEqual(form_kind_of_row(loss), "LOSS")
        self.assertEqual(form_kind_of_row(gain), "GAIN")

    def test_a_row_that_claims_a_junction_too_keeps_the_kind_of_its_alt(self):
        (row,) = events(HG00622)
        self.assertEqual(form_kind_of_row(row), "DUP")

    def test_a_typed_row_keeps_its_type(self):
        typed = (*HG00252[:7], "SVLEN=-58620;SVTYPE=DEL;END=25331683", *HG00252[8:])
        (row,) = events(typed)
        self.assertEqual(form_kind_of_row(row), "DEL")


class TestTheFormsFileTakesTheTwoKinds(unittest.TestCase):
    def test_loss_and_gain_are_row_kinds(self):
        self.assertIn(LOSS_FORM_KIND, FORM_ROW_KINDS)
        self.assertIn(GAIN_FORM_KIND, FORM_ROW_KINDS)

    def test_a_loss_line_is_read_as_written(self):
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cells = {
            "build": "GRCh38", "chrom": "chr1", "token": RHD_DELETION,
            "row_kind": "LOSS", "start_low": "25273063", "start_high": "25273063",
            "end_low": "25331683", "end_high": "25331683", "length_low": "58620",
            "length_high": "58620", "carriers": "11", "examples": "HG00252,HG02012",
            "input": "short reads, depth", "ruled": "2026-12-09, maintainer",
            "note": "",
        }
        text = "\n".join(
            ("\t".join(FORM_COLUMNS), "\t".join(cells[c] for c in FORM_COLUMNS))
        )
        (form,) = parse_forms(text, defs, "GRCh38")[("1", RHD_DELETION)]
        self.assertEqual(form.row_kind, LOSS_FORM_KIND)
        self.assertEqual((form.start_low, form.end_high, form.length_low),
                         (25273063, 25331683, 58620))

    def test_the_shipped_file_has_no_line_of_either_kind_yet(self):
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        kinds = {
            form.row_kind
            for forms in load_forms(defs, "GRCh38").values()
            for form in forms
        }
        self.assertFalse(kinds & {LOSS_FORM_KIND, GAIN_FORM_KIND})


class TestWhichRowsFitADepthLine(unittest.TestCase):
    def test_a_loss_line_is_fitted_by_a_loss_only(self):
        line = RHD_LOSS_LINES[1]
        self.assertTrue(fits_form(line, "LOSS", 25273063, 25331683, 58620))
        for kind in ("DEL", "GAIN", "DUP", "CNV", "INS", "BND"):
            with self.subTest(kind=kind):
                self.assertFalse(fits_form(line, kind, 25273063, 25331683, 58620))

    def test_a_gain_line_is_fitted_by_a_gain_only(self):
        self.assertTrue(
            fits_form(GYP_GAIN_LINE, "GAIN", 143999879, 144119377, 119498)
        )
        for kind in ("DUP", "INS", "LOSS", "DEL", "CNV"):
            with self.subTest(kind=kind):
                self.assertFalse(
                    fits_form(GYP_GAIN_LINE, kind, 143999879, 144119377, 119498)
                )

    def test_the_margin_is_that_of_every_form(self):
        line = RHD_LOSS_LINES[1]
        self.assertTrue(fits_form(line, "LOSS", 25273063 + 300, 25331683, 58620 - 300))
        self.assertFalse(fits_form(line, "LOSS", 25273063 + 301, 25331683, 58620 - 301))

    def test_neither_shape_is_fitted_by_a_row_between_the_two(self):
        # Made up: a row starting half-way between the two shapes' starts.
        start = (25271073 + 25273063) // 2
        for line in RHD_LOSS_LINES:
            with self.subTest(line=line.line):
                self.assertFalse(
                    fits_form(line, "LOSS", start, 25331683, 25331683 - start)
                )


class TestTheMatcherReadsDepthRowsThroughDepthLines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.exons = load_coding_exons("GRCh38")
        cls.shipped = load_forms(cls.defs, "GRCh38")

    def matched(self, forms, *rows):
        matcher = SvMatcher(forms=forms, exons=self.exons)
        return {
            (match.db.raw, match.matched_by)
            for match in matcher.match(self.defs, events(*rows))
        }

    def with_lines(self, *lines):
        forms = dict(self.shipped)
        for line in lines:
            key = (line.chrom, line.token)
            forms[key] = (*forms.get(key, ()), line)
        return forms

    def test_hg00129_and_hg00252_each_fit_the_line_of_their_shape(self):
        forms = self.with_lines(*RHD_LOSS_LINES)
        self.assertEqual(
            self.matched(forms, HG00129), {(RHD_DELETION, "form(sv_forms.tsv:2)")}
        )
        self.assertEqual(
            self.matched(forms, HG00252), {(RHD_DELETION, "form(sv_forms.tsv:3)")}
        )

    def test_with_the_file_as_shipped_they_are_matched_to_nothing(self):
        self.assertEqual(self.matched(self.shipped, HG00129, HG00252), set())

    def test_a_piece_of_the_deletion_and_the_loss_of_a_conversion_fit_neither(self):
        forms = self.with_lines(*RHD_LOSS_LINES)
        self.assertEqual(self.matched(forms, HG00099, HG02283), set())

    def test_a_typed_row_of_the_same_shape_does_not_fit_a_loss_line(self):
        # Made up: HG00252's row typed as a deletion that claims a junction.
        typed = (
            *HG00252[:7], "SVLEN=-58620;SVTYPE=DEL;END=25331683;SVCLAIM=J",
            *HG00252[8:],
        )
        forms = self.with_lines(*RHD_LOSS_LINES)
        self.assertEqual(self.matched(forms, typed), set())

    def test_made_up_a_gain_line_is_fitted_by_hg00651_and_not_by_a_typed_row(self):
        forms = {("4", GYP_401_02): (GYP_GAIN_LINE,)}
        self.assertEqual(
            self.matched(forms, HG00651), {(GYP_401_02, "form(sv_forms.tsv:4)")}
        )
        # HG00622's row claims a junction too and is read as a duplication: it
        # meets the criteria from the token and does not fit the gain line.
        self.assertEqual(self.matched(forms, HG00622), {(GYP_401_02, "token")})

    def test_hg00622_still_fits_the_duplication_line_of_the_shipped_file(self):
        (found,) = self.matched(self.shipped, HG00622)
        self.assertEqual(found[0], GYP_401_02)
        self.assertTrue(found[1].startswith("form(sv_forms.tsv:"))


if __name__ == "__main__":
    unittest.main()
