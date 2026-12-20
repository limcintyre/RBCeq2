"""Forms recorded from rows that state a loss or a gain from depth alone.

The edge of a depth row is where the depth changes, not where a junction
lies, so the shape such a row has for a definition is recorded on lines of
its own kind: ``LOSS`` and ``GAIN``. A line of those kinds is fitted only by
a depth-alone row, and a depth-alone row by no line of another kind.

The forms file as shipped has nine such lines: four for the shapes the
whole-gene RHD deletion has as one loss row, and five at the glycophorin
genes, which have a test file of their own. The two RHD shapes that end
short of the gene's last exons have a test file of their own too; the tests
here use the first two. The rows are those of named
samples in their short-read files (GRCh38), with INFO cut down to the fields
the reader uses and the row ids shortened. Rows said to be made up are in no
file measured.
"""

import unittest

import pandas as pd
from loguru import logger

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
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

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


# The two shapes of the RHD deletion, one line each, as ruled on 15 December:
# lines 11 and 12 of the forms file as shipped.
RHD_LOSS_LINES = (
    depth_form(RHD_DELETION, LOSS_FORM_KIND, "1", 25271073, 25331683, 11),
    depth_form(RHD_DELETION, LOSS_FORM_KIND, "1", 25273063, 25331683, 12),
)
# The shape of HG00651's row, as ruled on 19 December: line 16 of the forms
# file as shipped, here given to the matcher with no other line.
GYP_GAIN_LINE = depth_form(GYP_401_02, GAIN_FORM_KIND, "4", 143999879, 144119377, 16)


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

    def test_the_shipped_file_has_nine_lines_recorded_from_depth_rows(self):
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        shipped = load_forms(defs, "GRCh38")
        from_depth = [
            form
            for forms in shipped.values()
            for form in forms
            if form.row_kind in (LOSS_FORM_KIND, GAIN_FORM_KIND)
        ]
        self.assertEqual(
            [
                (f.token, f.row_kind, f.line, f.start_low, f.start_high, f.end_low,
                 f.end_high, f.length_low, f.length_high, f.carriers)
                for f in from_depth
            ],
            [
                (RHD_DELETION, "LOSS", 11, 25271073, 25271073, 25331683, 25331683,
                 60610, 60610, 228),
                (RHD_DELETION, "LOSS", 12, 25273063, 25273063, 25331683, 25331683,
                 58620, 58620, 11),
                (RHD_DELETION, "LOSS", 18, 25271073, 25271073, 25323028, 25323028,
                 51955, 51955, 2),
                (RHD_DELETION, "LOSS", 19, 25271073, 25271073, 25316538, 25316538,
                 45465, 45465, 4),
                ("143914828_del_110kb", "LOSS", 13, 143918160, 143918160,
                 144022741, 144022741, 104581, 104581, 17),
                ("143991719_del_103kb", "LOSS", 14, 143992550, 143992550,
                 144094798, 144094798, 102248, 102248, 10),
                ("143858891_del_224kb", "LOSS", 15, 143857904, 143857904,
                 144082684, 144082684, 224780, 224780, 2),
                (GYP_401_02, "GAIN", 16, 143999879, 143999879, 144119377,
                 144119377, 119498, 119498, 6),
                (GYP_401_02, "GAIN", 17, 144001867, 144001867, 144119377,
                 144119377, 117510, 117510, 1),
            ],
        )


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

    def without_depth_lines(self):
        return {
            key: tuple(f for f in forms if f.row_kind != LOSS_FORM_KIND)
            for key, forms in self.shipped.items()
        }

    def test_hg00129_and_hg00252_each_fit_the_line_of_their_shape(self):
        self.assertEqual(
            self.matched(self.shipped, HG00129),
            {(RHD_DELETION, "form(sv_forms.tsv:11)")},
        )
        self.assertEqual(
            self.matched(self.shipped, HG00252),
            {(RHD_DELETION, "form(sv_forms.tsv:12)")},
        )

    def test_without_the_two_lines_they_are_matched_to_nothing(self):
        forms = self.without_depth_lines()
        for row in (HG00129, HG00252):
            with self.subTest(row=row[2]):
                self.assertEqual(self.matched(forms, row), set())

    def test_a_piece_of_the_deletion_and_the_loss_of_a_conversion_fit_neither(self):
        self.assertEqual(self.matched(self.shipped, HG00099, HG02283), set())

    def test_a_typed_row_of_the_same_shape_does_not_fit_a_loss_line(self):
        # Made up: HG00252's row typed as a deletion that claims a junction.
        typed = (
            *HG00252[:7], "SVLEN=-58620;SVTYPE=DEL;END=25331683;SVCLAIM=J",
            *HG00252[8:],
        )
        self.assertEqual(self.matched(self.shipped, typed), set())

    def test_the_gain_line_alone_is_fitted_by_hg00651_and_not_by_a_typed_row(self):
        forms = {("4", GYP_401_02): (GYP_GAIN_LINE,)}
        self.assertEqual(
            self.matched(forms, HG00651), {(GYP_401_02, "form(sv_forms.tsv:16)")}
        )
        # HG00622's row claims a junction too and is read as a duplication: it
        # meets the criteria from the token and does not fit the gain line.
        self.assertEqual(self.matched(forms, HG00622), {(GYP_401_02, "token")})

    def test_hg00622_still_fits_the_duplication_line_of_the_shipped_file(self):
        (found,) = self.matched(self.shipped, HG00622)
        self.assertEqual(found[0], GYP_401_02)
        self.assertTrue(found[1].startswith("form(sv_forms.tsv:"))


# The ordinary row both samples have at 25,317,062, called homozygous.
ORDINARY_ROW = ("chr1", 25317062, ".", "T", "C", "50", "PASS", ".", "GT", "1/1")


class TestTheRhdDeletionFromDepthThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the forms file as shipped."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, *rows):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        table = pd.DataFrame([[str(cell) for cell in row] for row in rows], columns=COLUMNS)
        try:
            result = find_hits(
                self.db, (table, "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH"]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, alphanumeric, _, _ = result
        selected = [
            str(line).strip() for line in lines if "Selected SV evidence" in str(line)
        ]
        return genotypes, alphanumeric, selected

    def test_hg00129_both_copies_lost(self):
        genotypes, alphanumeric, selected = self.run_rows(HG00129, ORDINARY_ROW)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        self.assertEqual(alphanumeric["RHD"], "D-")
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=1:25272547_DEL_59419 source=1:25271073_cnv_60kb "
                "POS=25271073 END=25331683 SVLEN=-60610 GT=1/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:11) claim=D"
            ],
        )

    def test_hg00252_one_copy_lost(self):
        genotypes, alphanumeric, selected = self.run_rows(HG00252, ORDINARY_ROW)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.01")
        self.assertEqual(alphanumeric["RHD"], "D+")
        (line,) = selected
        self.assertIn("GT=0/1", line)
        self.assertIn("matched_by=form(sv_forms.tsv:12) claim=D", line)

    def test_hg00099_a_piece_of_the_deletion_is_not_entered(self):
        genotypes, _, selected = self.run_rows(HG00099, ORDINARY_ROW)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        self.assertEqual(selected, [])


if __name__ == "__main__":
    unittest.main()
