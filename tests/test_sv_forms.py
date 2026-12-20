"""Recorded forms of structural definitions: the test of a row, and the file.

A form is what the rows of ruled carriers of a definition look like where they
do not meet the criteria from the definition's own token. The first half tests
rows of named samples against the forms in the file shipped beside the
database. The second half tests what the loader refuses, on made-up files.
The last part is the two lines that record an exchange observed as junctions.

Nothing in the first two parts goes through the matcher. Rows of named samples
through the matcher, forms included, are in test_sv_matcher_worked_examples.py.

Inputs are named by kind: long reads on aligner A, long reads on aligner B
(linear), short reads.
"""

import unittest
from typing import NamedTuple

from rbceq2.core_logic.large_variants import (
    EXCHANGE_FORM_KIND,
    FORM_COLUMNS,
    FORM_MARGIN_BP,
    SvEvent,
    SvForm,
    SvFormsFileError,
    SvMatcher,
    fits_form,
    load_coding_exons,
    load_db_defs,
    load_forms,
    meets_matching_criteria,
    parse_db_token,
    parse_forms,
    select_best_per_vcf,
)
from rbceq2.db.db import prepare_db

RHD_DELETION = ("1", "25272547_DEL_59419")  # RHD*01N.01
GYPB_110KB = ("4", "143914828_del_110kb")  # GYPB*05N.01
GYPB_19KB = ("4", "143990949_del_19kb")  # GYPB*05N.03
# The exchange of RHD exons 4 to 7 for RHCE exons 4 to 7 (the 16 kb
# conversion): the pair of RHD*03N.01, RHD*01N.06 and RHD*01N.07.
RHD_STRETCH_REPLACED = ("1", "25300945_DEL_5784")
RHCE_STRETCH_GIVEN = ("1", "25385710_INS_6431")

ALIGNER_A = "long reads, aligner A"
ALIGNER_B = "long reads, aligner B (linear)"


class Row(NamedTuple):
    """One row of one sample against one recorded form."""

    sample: str
    source: str
    token: tuple[str, str]
    form_input: str
    row_type: str
    start: int
    end: int
    length: int
    fits: bool
    why: str


CARRIERS = [
    Row("HG00129", "long reads, aligner A", RHD_DELETION, ALIGNER_A,
        "DEL", 25265487, 25335808, 70321, True, "the commonest row"),
    Row("HG03484", "long reads, aligner A", RHD_DELETION, ALIGNER_A,
        "DEL", 25264201, 25334526, 70325, True, "lowest start and end seen"),
    Row("HG00650", "long reads, aligner A", RHD_DELETION, ALIGNER_A,
        "DEL", 25267784, 25338112, 70328, True, "highest start and end seen"),
    Row("NA20899", "long reads, aligner A", RHD_DELETION, ALIGNER_A,
        "DEL", 25265553, 25336029, 70476, True, "longest row seen"),
    Row("HG00129", "long reads, aligner B (linear)", RHD_DELETION, ALIGNER_B,
        "DEL", 25268025, 25329024, 60999, True, "the commonest row"),
    Row("HG03265", "long reads, aligner B (linear)", RHD_DELETION, ALIGNER_B,
        "DEL", 25268087, 25329100, 61013, True, "highest start and end seen"),
    Row("HG01242", "long reads, aligner A", GYPB_110KB, ALIGNER_A,
        "DEL", 143914127, 144024365, 110238, True, "the commonest row"),
    Row("NA18499", "long reads, aligner A", GYPB_110KB, ALIGNER_A,
        "DEL", 143914034, 144024270, 110236, True, "lowest start seen"),
    Row("HG01880", "long reads, aligner A", GYPB_19KB, ALIGNER_A,
        "DEL", 143983667, 144002273, 18606, True, "the one carrier"),
    Row("HG01880", "short reads, junction row", GYPB_19KB, ALIGNER_A,
        "DEL", 143983665, 144002271, 18606, True,
        "same deletion written 2 bp lower, inside the margin"),
]

# The five samples of the public-truth set whose RHD deletion row is written
# in the linear-aligner form, with the row of each as its file has it.
PUBLIC_TRUTH_RHD = [
    Row("HG00149", "public-truth file", RHD_DELETION, ALIGNER_B,
        "DEL", 25268025, 25329024, 61000, True, "0/1"),
    Row("HG01257", "public-truth file", RHD_DELETION, ALIGNER_B,
        "DEL", 25268025, 25329024, 61000, True, "1/1"),
    Row("HG02231", "public-truth file", RHD_DELETION, ALIGNER_B,
        "DEL", 25268009, 25329024, 61016, True, "1/1, lowest start seen"),
    Row("HG02478", "public-truth file", RHD_DELETION, ALIGNER_B,
        "DEL", 25268025, 25329024, 61000, True, "1/1"),
    Row("NA20276", "public-truth file", RHD_DELETION, ALIGNER_B,
        "DEL", 25268025, 25329024, 61000, True, "0/1"),
]

OUTSIDE = [
    Row("HG00129", "long reads, aligner A", RHD_DELETION, ALIGNER_B,
        "DEL", 25265487, 25335808, 70321, False,
        "the 70 kb row is not the 61 kb form"),
    Row("HG00129", "long reads, aligner B (linear)", RHD_DELETION, ALIGNER_A,
        "DEL", 25268025, 25329024, 60999, False,
        "the 61 kb row is not the 70 kb form"),
    Row("NA19238", "long reads, aligner A", RHD_DELETION, ALIGNER_A,
        "DEL", 25263261, 25333590, 70329, False,
        "starts 940 bp below the lowest carrier; left out of the carriers"),
    Row("HG02585", "long reads, aligner A", GYPB_110KB, ALIGNER_A,
        "DEL", 143914879, 144025117, 110238, False,
        "starts 752 bp above the highest carrier; left out of the carriers"),
    Row("HG02478", "long reads, aligner A", GYPB_110KB, ALIGNER_A,
        "DEL", 143832504, 144032744, 200240, False,
        "the 200 kb row is no form of the 110 kb deletion"),
]


class TestRowsAgainstShippedForms(unittest.TestCase):
    """Rows of named samples against the forms shipped beside the database."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.forms = load_forms(cls.defs, "GRCh38")

    def form(self, token: tuple[str, str], form_input: str) -> SvForm:
        found = [f for f in self.forms[token] if f.input_kind == form_input]
        self.assertEqual(len(found), 1, f"{token} {form_input}")
        return found[0]

    def check(self, rows: list[Row]) -> None:
        for row in rows:
            with self.subTest(sample=row.sample, source=row.source, why=row.why):
                got = fits_form(
                    self.form(row.token, row.form_input),
                    row.row_type,
                    row.start,
                    row.end,
                    row.length,
                )
                self.assertEqual(
                    got,
                    row.fits,
                    f"{row.sample} ({row.source}) {row.row_type} "
                    f"{row.start}-{row.end} {row.length} bp against "
                    f"{row.token[1]}, form from {row.form_input}: {row.why}",
                )

    def test_carrier_rows_fit_their_form(self):
        self.check(CARRIERS)

    def test_public_truth_rhd_deletion_rows_fit_the_linear_form(self):
        self.check(PUBLIC_TRUTH_RHD)

    def test_rows_outside_a_form_do_not_fit(self):
        self.check(OUTSIDE)

    def test_the_shipped_file_holds_eighteen_forms_of_eight_definitions(self):
        # Three record that a definition has been observed; its carriers meet
        # the criteria from the token too. Two are the two halves of an
        # exchange observed as junctions. Nine are shapes a row written from
        # depth alone has: four of the RHD deletion, one of each of three
        # deletions of GYPB, two of the duplication from GYPB to GYPA.
        self.assertEqual(
            {token: len(forms) for token, forms in self.forms.items()},
            {
                RHD_DELETION: 6,
                GYPB_110KB: 2,
                GYPB_19KB: 1,
                ("4", "143991719_del_103kb"): 2,  # GYPB*05N.02
                ("4", "143858891_del_224kb"): 2,  # GYPB*05N.05
                ("4", "143999961_dup_119kb"): 3,  # GYP*401.02
                RHD_STRETCH_REPLACED: 1,
                RHCE_STRETCH_GIVEN: 1,
            },
        )
        self.assertEqual(
            [(f.row_kind, f.input_kind) for f in self.forms[RHD_DELETION]],
            [
                ("DEL", ALIGNER_A),
                ("DEL", ALIGNER_B),
                ("LOSS", "short reads, depth"),
                ("LOSS", "short reads, depth"),
                ("LOSS", "short reads, depth"),
                ("LOSS", "short reads, depth"),
            ],
        )

    def test_no_form_is_recorded_for_the_other_build(self):
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh37")
        self.assertEqual(load_forms(defs, "GRCh37"), {})

    def test_a_form_is_needed_because_the_criteria_alone_do_not_reach(self):
        """HG00129, HG01242 and HG01880: none meets the criteria from the token."""
        for row in (CARRIERS[0], CARRIERS[4], CARRIERS[6], CARRIERS[8]):
            with self.subTest(sample=row.sample, source=row.source):
                definition = parse_db_token(*row.token)
                self.assertFalse(
                    meets_matching_criteria(
                        definition.pos, definition.length, row.start, row.length
                    )
                )

    def test_hg01302_fits_although_left_out_of_the_carriers(self):
        """HG01302 has the commonest linear-aligner row and no 70 kb row.

        It was left out of the carrier count. A form is a test of the row and
        nothing else, so its row fits like any other row in the range.
        """
        form = self.form(RHD_DELETION, ALIGNER_B)
        self.assertTrue(fits_form(form, "DEL", 25268025, 25329024, 60999))

    def test_hg00129_depth_figures_fit_neither_form_of_the_rhd_deletion(self):
        """HG00129, short reads: loss row 25,271,073 to 25,331,683, 60,610 bp.

        Rows written from depth are not read yet and have their own forms to
        come. Taken as a deletion row, its figures are neither form here: it
        starts 2,986 bp above the highest start of the linear-aligner form.
        """
        for form in self.forms[RHD_DELETION]:
            with self.subTest(form=form.input_kind):
                self.assertFalse(fits_form(form, "DEL", 25271073, 25331683, 60610))

    def test_hg02585_meets_the_criteria_from_the_token_not_the_form(self):
        """HG02585's row is 51 bp from the token of GYPB*05N.01.

        It was left out of the form's carriers, and its row is outside the
        form. The criteria from the token are a separate test and it meets
        them. Both verdicts are stated here; neither is used by the matcher.
        """
        definition = parse_db_token(*GYPB_110KB)
        self.assertTrue(
            meets_matching_criteria(
                definition.pos, definition.length, 143914879, 110238
            )
        )
        form = self.form(GYPB_110KB, ALIGNER_A)
        self.assertFalse(fits_form(form, "DEL", 143914879, 144025117, 110238))


def made_up_form(**changes) -> SvForm:
    """A form with round figures, for the edges of the test."""
    figures = dict(
        build="GRCh38", chrom="1", token="100000_del_50kb", row_kind="DEL",
        start_low=100000, start_high=101000, end_low=150000, end_high=151000,
        length_low=50000, length_high=50100, carriers=3, examples="made-up",
        input_kind="made-up", ruled="made-up", note="", line=2,
    )
    figures.update(changes)
    return SvForm(**figures)


class TestEdgesOfTheFormTest(unittest.TestCase):
    """Made-up rows at the limits. No sample has these rows."""

    def test_the_margin_is_300_bp(self):
        self.assertEqual(FORM_MARGIN_BP, 300)

    def test_each_figure_fits_at_the_margin_and_not_one_past_it(self):
        form = made_up_form()
        inside = dict(row_start=100500, row_end=150500, row_length=50050)
        limits = {
            "row_start": (100000 - 300, 101000 + 300),
            "row_end": (150000 - 300, 151000 + 300),
            "row_length": (50000 - 300, 50100 + 300),
        }
        self.assertTrue(fits_form(form, "DEL", **inside))
        for name, (low, high) in limits.items():
            for value, expected in (
                (low, True), (low - 1, False), (high, True), (high + 1, False)
            ):
                with self.subTest(figure=name, value=value):
                    row = dict(inside, **{name: value})
                    self.assertEqual(fits_form(form, "DEL", **row), expected)

    def test_all_three_figures_are_tested(self):
        """A start and end inside their ranges do not make up for the length."""
        form = made_up_form()
        self.assertFalse(fits_form(form, "DEL", 100000, 151000, 51000))

    def test_a_row_of_another_type_does_not_fit(self):
        form = made_up_form()
        for row_type in ("DUP", "INS", "BND", "CNV", "INV"):
            with self.subTest(row_type=row_type):
                self.assertFalse(fits_form(form, row_type, 100500, 150500, 50050))


HEADER = "\t".join(FORM_COLUMNS)
MADE_UP_LINE = {
    "build": "GRCh38", "chrom": "chr1", "token": "100000_del_50kb",
    "row_kind": "DEL", "start_low": "100000", "start_high": "101000",
    "end_low": "150000", "end_high": "151000", "length_low": "50000",
    "length_high": "50100", "carriers": "3", "examples": "S1,S2,S3",
    "input": "made-up", "ruled": "made-up", "note": "",
}


def line(**changes: str) -> str:
    return "\t".join({**MADE_UP_LINE, **changes}[c] for c in FORM_COLUMNS)


def forms_text(*lines: str) -> str:
    return "\n".join((HEADER, *lines)) + "\n"


class TestWhatTheLoaderRefuses(unittest.TestCase):
    """Made-up forms files against a made-up database of two definitions."""

    def setUp(self) -> None:
        self.defs = [
            parse_db_token("1", "100000_del_50kb", "MADE*01N.01"),
            parse_db_token("4", "200000_dup_10kb", "MADE*02"),
        ]

    def refused(self, text: str, said: str, build: str = "GRCh38") -> None:
        with self.assertRaises(SvFormsFileError) as caught:
            parse_forms(text, self.defs, build)
        self.assertIn(said, str(caught.exception))

    def test_a_good_file_is_read_in_file_order(self):
        text = forms_text(
            line(),
            line(start_low="90000", start_high="90500", input="second"),
            line(chrom="chr4", token="200000_dup_10kb", row_kind="DUP"),
        )
        forms = parse_forms(text, self.defs, "GRCh38")
        self.assertEqual(
            list(forms), [("1", "100000_del_50kb"), ("4", "200000_dup_10kb")]
        )
        first, second = forms[("1", "100000_del_50kb")]
        self.assertEqual((first.line, first.input_kind), (2, "made-up"))
        self.assertEqual((second.line, second.input_kind), (3, "second"))
        self.assertEqual(
            (first.start_low, first.start_high, first.end_low, first.end_high,
             first.length_low, first.length_high, first.carriers),
            (100000, 101000, 150000, 151000, 50000, 50100, 3),
        )

    def test_a_token_the_database_does_not_have(self):
        self.refused(
            forms_text(line(), line(token="100000_del_51kb")),
            "line 3: token '100000_del_51kb' on chromosome 1 is not a structural "
            "definition of the database for GRCh38",
        )

    def test_a_token_on_another_chromosome_than_the_database_has_it(self):
        self.refused(forms_text(line(chrom="chr4")), "line 2: token")

    def test_a_low_above_its_high(self):
        for name in ("start", "end", "length"):
            with self.subTest(figure=name):
                text = forms_text(line(**{f"{name}_low": "900000"}))
                self.refused(text, f"line 2: {name}_low 900000 is above {name}_high")

    def test_a_figure_that_is_not_a_whole_number(self):
        for cell in ("50kb", "50000.0", "-50000", " 50000", "", "0", "5e4"):
            with self.subTest(cell=cell):
                self.refused(
                    forms_text(line(length_low=cell)),
                    f"line 2: length_low is '{cell}', which is not a whole number",
                )

    def test_carriers_must_be_a_whole_number(self):
        self.refused(forms_text(line(carriers="many")), "line 2: carriers is 'many'")

    def test_an_unknown_build(self):
        self.refused(forms_text(line(build="hg38")), "line 2: build 'hg38'")

    def test_an_unknown_row_kind(self):
        for kind in ("del", "bnd", "CNV", "INV", ""):
            with self.subTest(kind=kind):
                self.refused(forms_text(line(row_kind=kind)), f"row_kind '{kind}'")

    def test_the_same_form_twice(self):
        self.refused(
            forms_text(line(), line(input="written again", note="same figures")),
            "line 3: the same form as line 2",
        )

    def test_a_form_with_no_provenance(self):
        for column in ("examples", "input", "ruled"):
            with self.subTest(column=column):
                text = forms_text(line(**{column: ""}))
                self.refused(text, f"line 2: {column} is empty")

    def test_a_line_with_a_cell_missing_or_added(self):
        self.refused(forms_text(line().rsplit("\t", 1)[0]), "line 2: 14 cells")
        self.refused(forms_text(line() + "\textra"), "line 2: 16 cells")

    def test_a_header_that_is_not_the_expected_one(self):
        self.refused(line() + "\n", "line 1: the columns are")
        renamed = HEADER.replace("row_kind", "kind")
        self.refused(renamed + "\n", "line 1: the columns are")

    def test_an_empty_file(self):
        self.refused("", "line 1: the file is empty")

    def test_a_header_alone_holds_no_form(self):
        self.assertEqual(parse_forms(HEADER + "\n", self.defs, "GRCh38"), {})

    def test_a_line_of_the_other_build_is_checked_but_not_returned(self):
        """Its token cannot be checked against the build in use, the rest can."""
        other = line(build="GRCh37", token="90000_del_50kb")
        self.assertEqual(
            list(parse_forms(forms_text(other, line()), self.defs, "GRCh38")),
            [("1", "100000_del_50kb")],
        )
        self.refused(
            forms_text(line(build="GRCh37", start_low="x"), line()),
            "line 2: start_low is 'x'",
        )

    def test_the_build_in_use_must_be_a_known_build(self):
        with self.assertRaises(ValueError):
            parse_forms(forms_text(line()), self.defs, "hg38")


if __name__ == "__main__":
    unittest.main()


class TestTheLinesOfAnExchange(unittest.TestCase):
    """The two lines that record the exchange of RHD exons 4 to 7.

    The exchange was observed as two junctions between RHD and RHCE, in
    fifteen ruled carriers, and never as a row of its own. Each token of the
    pair has one line: the stretch of RHD replaced, and the stretch of RHCE
    given. The start and end of a line are the positions of the two junctions
    in that gene.
    """

    @classmethod
    def setUpClass(cls) -> None:
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.forms = load_forms(cls.defs, "GRCh38")
        (cls.replaced,) = cls.forms[RHD_STRETCH_REPLACED]
        (cls.given,) = cls.forms[RHCE_STRETCH_GIVEN]

    def test_each_token_of_the_pair_has_one_line_of_the_exchange_kind(self):
        self.assertEqual(EXCHANGE_FORM_KIND, "BND")
        for form in (self.replaced, self.given):
            with self.subTest(token=form.token):
                self.assertEqual(form.row_kind, EXCHANGE_FORM_KIND)
                self.assertEqual(form.carriers, 15)
                self.assertEqual(form.input_kind, ALIGNER_A)

    def test_the_ranges_are_the_ones_ruled(self):
        self.assertEqual(
            (self.replaced.start_low, self.replaced.start_high,
             self.replaced.end_low, self.replaced.end_high,
             self.replaced.length_low, self.replaced.length_high),
            (25293828, 25293977, 25309659, 25310043, 15792, 16167),
        )
        self.assertEqual(
            (self.given.start_low, self.given.start_high,
             self.given.end_low, self.given.end_high,
             self.given.length_low, self.given.length_high),
            (25382403, 25382910, 25399388, 25399705, 16598, 17086),
        )

    def test_the_junctions_of_named_carriers_are_inside_the_ranges(self):
        # (sample, junction positions in RHD, junction positions in RHCE).
        # HG02283 is the plain case; HG01883 and HG03163 hold the shortest and
        # the longest stretch of RHD; NA19391 and NA20294 its lowest and
        # highest start.
        carriers = [
            ("HG02283", (25293924, 25309851), (25382590, 25399441)),
            ("HG01883", (25293867, 25309659), (25382862, 25399705)),
            ("HG03163", (25293876, 25310043), (25382403, 25399489)),
            ("NA19391", (25293828, 25309990), (25382869, 25399536)),
            ("NA20294", (25293977, 25309986), (25382790, 25399388)),
        ]
        for sample, in_rhd, in_rhce in carriers:
            for form, (start, end) in ((self.replaced, in_rhd), (self.given, in_rhce)):
                with self.subTest(sample=sample, token=form.token):
                    self.assertTrue(form.start_low <= start <= form.start_high)
                    self.assertTrue(form.end_low <= end <= form.end_high)
                    self.assertTrue(
                        form.length_low <= end - start <= form.length_high
                    )

    def test_the_one_junction_of_na19137_and_of_na19019_is_inside(self):
        # NA19137 has the first junction only, NA19019 the second only.
        self.assertTrue(
            self.replaced.start_low <= 25293917 <= self.replaced.start_high
        )
        self.assertTrue(self.given.end_low <= 25399447 <= self.given.end_high)
        self.assertTrue(self.replaced.end_low <= 25309674 <= self.replaced.end_high)
        self.assertTrue(self.given.start_low <= 25382910 <= self.given.start_high)

    def test_no_row_fits_a_line_of_an_exchange(self):
        """HG02283's stretch of RHD, written as one row of any type."""
        for row_type in ("DEL", "DUP", "INS", "BND", "CNV", "INV"):
            with self.subTest(row_type=row_type):
                self.assertFalse(
                    fits_form(self.replaced, row_type, 25293924, 25309851, 15927)
                )
                self.assertFalse(
                    fits_form(self.given, row_type, 25382590, 25399441, 16851)
                )

    def test_a_made_up_line_of_the_exchange_kind_is_read(self):
        made_up = [parse_db_token("1", "100000_del_50kb", "MADE*01N.01")]
        forms = parse_forms(forms_text(line(row_kind="BND")), made_up, "GRCh38")
        (form,) = forms[("1", "100000_del_50kb")]
        self.assertEqual(form.row_kind, EXCHANGE_FORM_KIND)
        self.assertFalse(fits_form(form, "BND", 100500, 150500, 50050))
        self.assertFalse(fits_form(form, "DEL", 100500, 150500, 50050))

    def test_the_lines_mark_the_pair_observed(self):
        """A deletion row that holds RHD exons 4 to 7, 400 bp before the token.

        With nothing observed it is the best guess for the token. The line of
        the exchange marks the token observed, so the row is given to nothing.
        A row at the token still meets the criteria from it.
        """
        exons = load_coding_exons("GRCh38")
        as_the_program = SvMatcher(forms=self.forms, exons=exons)
        nothing_observed = SvMatcher(forms={}, exons=exons)

        def given(matcher: SvMatcher, start: int, end: int) -> list[tuple[str, str]]:
            row = SvEvent(
                chrom="1", pos=start, end=end, svtype="DEL", svlen=start - end,
                alt="<DEL>", id=".", qual=".", variant=f"1:{start}_DEL_{end - start}",
                info={}, sample_fmt="GT", sample_value="0/1", filter_value="PASS",
            )
            best = select_best_per_vcf(matcher.match(self.defs, [row]))
            return sorted({(match.db.raw, match.matched_by) for match in best})

        self.assertEqual(
            given(nothing_observed, 25300545, 25306929),
            [("25300945_DEL_5784", "best_guess_exons(RHD:4-7)")],
        )
        self.assertEqual(given(as_the_program, 25300545, 25306929), [])
        self.assertEqual(
            given(as_the_program, 25300945, 25306729),
            [("25300945_DEL_5784", "token")],
        )
