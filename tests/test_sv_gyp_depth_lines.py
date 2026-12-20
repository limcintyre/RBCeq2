"""The depth shapes recorded at the glycophorin genes.

A row that states a loss or a gain from depth alone is matched to a
definition that has been observed through a line recorded from such rows.
Five shapes at the glycophorin genes were ruled on 18 and 19 December and are
lines 13 to 17 of the forms file as shipped:

    line 13  loss  143,918,160 to 144,022,741  GYPB*05N.01
    line 14  loss  143,992,550 to 144,094,798  GYPB*05N.02
    line 15  loss  143,857,904 to 144,082,684  GYPB*05N.05
    line 16  gain  143,999,879 to 144,119,377  GYP*401.02
    line 17  gain  144,001,867 to 144,119,377  GYP*401.02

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
    calls_an_alternate,
    load_coding_exons,
    load_db_defs,
    load_forms,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
GYPB_05N_01 = "143914828_del_110kb"
GYPB_05N_02 = "143991719_del_103kb"
GYPB_05N_05 = "143858891_del_224kb"
GYP_401_02 = "143999961_dup_119kb"


def depth_row(pos, end, alt, sample):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        "chr4", pos, f"DEPTH.{pos}", "N", alt, "50", "PASS",
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


# HG01242, and the same row in 17 more files: one copy of GYPB lost.
HG01242 = depth_row(143918160, 144022741, "<DEL>", "0/1:1")
# HG02545: the same shape with no copy left.
HG02545 = depth_row(143918160, 144022741, "<DEL>", "1/1:0")
# HG01241, and the same row in nine more files.
HG01241 = depth_row(143992550, 144094798, "<DEL>", "0/1:1")
# HG01948 and HG04039: one copy of GYPB and of GYPE lost.
HG01948 = depth_row(143857904, 144082684, "<DEL>", "0/1:1")
# HG00651, and the same row in six more files: one more copy from GYPB to GYPA.
HG00651 = depth_row(143999879, 144119377, "<DUP>", "./1:3")
# NA18625: the same gain starting 1,988 bp later.
NA18625 = depth_row(144001867, 144119377, "<DUP>", "./1:3")
# HG02970 has three losses; no one of them alone is a recorded shape. Two by
# two they are, as runs of rows (test_sv_runs_of_loss_rows).
HG02970 = (
    depth_row(143918160, 143990039, "<DEL>", "0/1:1"),
    depth_row(143992550, 144022741, "<DEL>", "1/1:0"),
    depth_row(144028393, 144094798, "<DEL>", "0/1:1"),
)
# NA20867: a loss with the coordinates of the first gain shape.
NA20867 = depth_row(143999879, 144119377, "<DEL>", "0/1:1")
# HG02554: a short loss from the start of the second loss shape.
HG02554 = depth_row(143992550, 143997684, "<DEL>", "0/1:1")
# HG02679: a gain from the start of the third loss shape.
HG02679 = depth_row(143857904, 143979068, "<DUP>", "./1:3")
# The gain HG02982 has beside its loss of GYPB; it fits no definition.
HG02982_GAIN = depth_row(143796571, 143829197, "<DUP>", "./1:3")


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class TestEachShapeIsMatchedThroughItsLine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.exons = load_coding_exons("GRCh38")
        cls.shipped = load_forms(cls.defs, "GRCh38")
        cls.matcher = SvMatcher(forms=cls.shipped, exons=cls.exons)

    def matched(self, *rows, forms=None):
        matcher = self.matcher if forms is None else SvMatcher(forms=forms, exons=self.exons)
        return {
            (match.db.raw, match.matched_by)
            for match in matcher.match(self.defs, events(*rows))
        }

    def test_the_named_rows_fit_the_line_of_their_shape(self):
        expected = {
            "HG01242": (HG01242, GYPB_05N_01, 13),
            "HG02545": (HG02545, GYPB_05N_01, 13),
            "HG01241": (HG01241, GYPB_05N_02, 14),
            "HG01948": (HG01948, GYPB_05N_05, 15),
            "HG00651": (HG00651, GYP_401_02, 16),
            "NA18625": (NA18625, GYP_401_02, 17),
        }
        for sample, (row, token, line) in expected.items():
            with self.subTest(sample=sample):
                self.assertEqual(
                    self.matched(row), {(token, f"form(sv_forms.tsv:{line})")}
                )

    def test_without_the_five_lines_the_named_rows_are_matched_to_nothing(self):
        typed_only = {
            key: tuple(f for f in forms if f.row_kind not in ("LOSS", "GAIN"))
            for key, forms in self.shipped.items()
        }
        for row in (HG01242, HG01241, HG01948, HG00651, NA18625):
            with self.subTest(row=row[2]):
                self.assertEqual(self.matched(row, forms=typed_only), set())

    def test_no_one_of_hg02970s_three_losses_is_matched_alone(self):
        for row in HG02970:
            with self.subTest(row=row[2]):
                self.assertEqual(self.matched(row), set())

    def test_na20867_a_loss_does_not_fit_a_gain_line(self):
        self.assertEqual(self.matched(NA20867), set())

    def test_hg02554_and_hg02679_share_a_start_with_a_shape_and_fit_nothing(self):
        self.assertEqual(self.matched(HG02554), set())
        self.assertEqual(self.matched(HG02679), set())

    def test_hg02982_the_loss_is_matched_and_the_gain_beside_it_is_not(self):
        self.assertEqual(
            self.matched(HG01242, HG02982_GAIN),
            {(GYPB_05N_01, "form(sv_forms.tsv:13)")},
        )

    def test_made_up_the_margin_of_a_gain_line_is_300_bp(self):
        at_the_margin = depth_row(143999879 - 300, 144119377, "<DUP>", "./1:3")
        one_past_it = depth_row(143999879 - 301, 144119377, "<DUP>", "./1:3")
        self.assertEqual(
            self.matched(at_the_margin), {(GYP_401_02, "form(sv_forms.tsv:16)")}
        )
        self.assertEqual(self.matched(one_past_it), set())

    def test_made_up_a_gain_that_starts_between_the_two_shapes_fits_neither(self):
        # 994 bp after the first shape's start and 994 bp before the second's.
        between = depth_row(144000873, 144119377, "<DUP>", "./1:3")
        self.assertEqual(self.matched(between), set())

    def test_made_up_a_typed_row_of_a_shape_does_not_fit_its_loss_line(self):
        # HG01242's row typed as a deletion that claims a junction: it lies
        # more than 300 bp from the token and outside the typed line's ranges.
        typed = (
            *HG01242[:7], "SVLEN=-104581;SVTYPE=DEL;END=144022741;SVCLAIM=J",
            *HG01242[8:],
        )
        self.assertEqual(self.matched(typed), set())

    def test_made_up_a_sample_that_calls_no_alternate_allele_on_the_row(self):
        # A file of several samples has the row for every one of them. The
        # definition is entered as not called.
        uncalled = depth_row(143918160, 144022741, "<DEL>", "./.:.")
        (match,) = self.matcher.match(self.defs, events(uncalled))
        self.assertEqual(match.db.raw, GYPB_05N_01)
        self.assertFalse(calls_an_alternate(match.vcf))


class TestThroughTheProgram(unittest.TestCase):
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

    def test_hg01242_one_copy_of_gypb_lost(self):
        genotypes, alphanumeric, selected = self.run_rows(HG01242)
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.01")
        self.assertEqual(alphanumeric["GYPB"], "S-,s+,U+")
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=4:143914828_del_110kb source=4:143918160_cnv_104kb "
                "POS=143918160 END=144022741 SVLEN=-104581 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:13) claim=D"
            ],
        )

    def test_hg02545_no_copy_of_gypb_left(self):
        genotypes, alphanumeric, selected = self.run_rows(HG02545)
        self.assertEqual(genotypes["GYPB"], "GYPB*05N.01/GYPB*05N.01")
        self.assertEqual(alphanumeric["GYPB"], "S-,s-,U-")
        (line,) = selected
        self.assertIn("GT=1/1", line)

    def test_hg01241_and_hg01948_each_enter_their_own_deletion(self):
        genotypes, _, selected = self.run_rows(HG01241)
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.02")
        self.assertIn("matched_by=form(sv_forms.tsv:14) claim=D", selected[0])
        genotypes, _, selected = self.run_rows(HG01948)
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.05")
        self.assertIn("matched_by=form(sv_forms.tsv:15) claim=D", selected[0])

    def test_hg00651_one_more_copy_is_read_as_the_duplication_on_one_copy(self):
        genotypes, _, selected = self.run_rows(HG00651)
        self.assertEqual(genotypes["GYP"], "GYP*00/GYP*401.02")
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*04")
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=4:143999961_dup_119kb source=4:143999879_cnv_119kb "
                "POS=143999879 END=144119377 SVLEN=119498 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:16) claim=D GT_written=./1 CN=3"
            ],
        )

    def test_na18625_the_second_gain_shape_enters_the_same_duplication(self):
        genotypes, _, selected = self.run_rows(NA18625)
        self.assertEqual(genotypes["GYP"], "GYP*00/GYP*401.02")
        (line,) = selected
        self.assertIn("matched_by=form(sv_forms.tsv:17) claim=D", line)

    def test_na20867_and_each_of_hg02970s_losses_alone_enter_nothing(self):
        for rows in ((NA20867,), *((row,) for row in HG02970)):
            with self.subTest(row=rows[0][2], alt=rows[0][4]):
                genotypes, _, selected = self.run_rows(*rows)
                self.assertEqual(selected, [])
                self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*04")
                self.assertEqual(genotypes["GYP"], "GYP*00/GYP*00")


if __name__ == "__main__":
    unittest.main()
