"""The claim a row writes decides how it is read.

A structural row may say what it was called from: abundance (depth), an
adjacency (a junction), or both. A row that claims depth alone is a
copy-number row, matched through a form recorded from such rows, or by its
coding exons where the definition has no line in the forms file. A row that
claims a junction is a row of the kind its ALT names. A row with no claim is
the type it is given.

The rows are those of named samples in their short-read files (GRCh38), with
INFO cut down to the fields the reader uses and the row ids shortened.
"""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    SvMatcher,
    SvReader,
    claim_of,
    kind_from_claim,
    load_coding_exons,
    load_db_defs,
    load_forms,
    select_best_per_vcf,
)
from rbceq2.db.db import prepare_db

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
FORMAT = "GT:CN"

# A deletion in ABO, claimed from depth and a junction: HG01566, and the same
# row in HG02283, HG02111, HG03074, NA19043, NA18520 and HG01308.
HG01566_ABO = (
    "chr9", 133252413, "LOSS.1", "N", "<DEL>", "150", "PASS",
    "SVLEN=-5817;SVTYPE=CNV;END=133258230;SVCLAIM=DJ", FORMAT, "0/1:1",
)
# A deletion in GE, claimed from depth and a junction.
HG01257_GE = (
    "chr2", 126690214, "LOSS.2", "N", "<DEL>", "150", "PASS",
    "SVLEN=-3631;SVTYPE=CNV;END=126693845;SVCLAIM=DJ", FORMAT, "0/1:1",
)
# The duplication from GYPB to GYPA, claimed from depth and a junction. The
# file does not call the second allele of a gain.
HG00622_GYP = (
    "chr4", 143999708, "GAIN.1", "N", "<DUP>", "150", "PASS",
    "SVLEN=119303;SVTYPE=CNV;END=144119011;SVCLAIM=DJ", FORMAT, "./1:3",
)
# The RHD deletion as depth alone writes it, the second of its two shapes.
HG02012_RHD = (
    "chr1", 25273063, "LOSS.3", "N", "<DEL>", "49", "PASS",
    "SVLEN=-58620;SVTYPE=CNV;END=25331683;SVCLAIM=D", FORMAT, "0/1:1",
)
# The RHD deletion with its start moved to a junction and its end left where
# depth changes.
NA20342_RHD = (
    "chr1", 25271767, "LOSS.4", "N", "<DEL>", "42", "PASS",
    "SVLEN=-59916;SVTYPE=CNV;END=25331683;SVCLAIM=DJ", FORMAT, "0/1:1",
)
# A deletion of GYPB exons 2 to 5 in two rows of one file: a typed row, and a
# copy-number row that shares its end and starts 1,094 bp lower.
HG01880_TYPED = (
    "chr4", 143983665, "DEL.1", "N", "<DEL>", "150", "PASS",
    "END=144002271;SVTYPE=DEL;SVLEN=-18606;SVCLAIM=J", FORMAT, "0/1:.",
)
HG01880_COPY_NUMBER = (
    "chr4", 143982571, "LOSS.5", "N", "<DEL>", "33", "PASS",
    "SVLEN=-19700;SVTYPE=CNV;END=144002271;SVCLAIM=DJ", FORMAT, "0/1:1",
)


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


def with_info(row, info):
    return (*row[:7], info, *row[8:])


class TestClaimOf(unittest.TestCase):
    def test_the_three_claims_are_read_as_written(self):
        for claim in ("D", "J", "DJ"):
            with self.subTest(claim=claim):
                self.assertEqual(claim_of({"SVCLAIM": claim}), claim)

    def test_anything_else_is_no_claim(self):
        for info in ({}, {"SVCLAIM": "."}, {"SVCLAIM": ""}, {"SVCLAIM": "D,J"},
                     {"SVCLAIM": "dj"}, {"SVCLAIM": "JD"}, {"SVTYPE": "CNV"}):
            with self.subTest(info=info):
                self.assertEqual(claim_of(info), "")


class TestKindFromClaim(unittest.TestCase):
    def test_depth_alone_is_a_copy_number_row_whatever_the_type(self):
        for typed, alt in (("CNV", "<DEL>"), ("CNV", "<DUP>"), ("DEL", "<DEL>"),
                           ("DUP", "<DUP>"), ("DEL", "A"), ("CNV", "<CNV>")):
            with self.subTest(typed=typed, alt=alt):
                self.assertEqual(kind_from_claim(typed, alt, "D"), "CNV")

    def test_a_junction_claim_on_a_copy_number_row_gives_the_kind_of_its_alt(self):
        for claim in ("J", "DJ"):
            with self.subTest(claim=claim):
                self.assertEqual(kind_from_claim("CNV", "<DEL>", claim), "DEL")
                self.assertEqual(kind_from_claim("CNV", "<DUP>", claim), "DUP")
                self.assertEqual(kind_from_claim("CNV", "<DUP:TANDEM>", claim), "DUP")

    def test_a_junction_claim_leaves_any_other_type_as_given(self):
        for typed, alt in (("DEL", "<DEL>"), ("DUP", "<DUP:TANDEM>"), ("DEL", "A"),
                           ("INS", "<INS>"), ("BND", "N]chr1:25399455]")):
            with self.subTest(typed=typed, alt=alt):
                self.assertEqual(kind_from_claim(typed, alt, "J"), typed)

    def test_a_copy_number_row_whose_alt_names_no_direction_stays_one(self):
        self.assertEqual(kind_from_claim("CNV", "<CNV>", "DJ"), "CNV")

    def test_no_claim_leaves_the_type_as_given(self):
        for typed, alt in (("CNV", "<DEL>"), ("CNV", "<DUP>"), ("DEL", "<DEL>"),
                           ("DUP", "<DUP>"), ("BND", "N]chr1:25399455]")):
            with self.subTest(typed=typed, alt=alt):
                self.assertEqual(kind_from_claim(typed, alt, ""), typed)


class TestTheReaderAppliesTheClaim(unittest.TestCase):
    def test_hg01566_depth_and_junction_is_read_as_a_deletion(self):
        (event,) = events(HG01566_ABO)
        self.assertEqual((event.svtype, event.pos, event.end, event.svlen),
                         ("DEL", 133252413, 133258230, -5817))
        self.assertEqual(event.info["SVCLAIM"], "DJ")

    def test_hg00622_depth_and_junction_is_read_as_a_duplication(self):
        (event,) = events(HG00622_GYP)
        self.assertEqual((event.svtype, event.sample_value), ("DUP", "./1:3"))

    def test_hg02012_depth_alone_stays_a_copy_number_row(self):
        (event,) = events(HG02012_RHD)
        self.assertEqual(event.svtype, "CNV")

    def test_a_row_typed_as_a_deletion_that_claims_depth_alone(self):
        typed = with_info(HG02012_RHD, "SVLEN=-58620;SVTYPE=DEL;END=25331683;SVCLAIM=D")
        (event,) = events(typed)
        self.assertEqual(event.svtype, "CNV")

    def test_a_symbolic_row_with_no_type_in_info_is_read_by_its_claim(self):
        depth = with_info(HG01566_ABO, "SVLEN=-5817;END=133258230;SVCLAIM=D")
        both = with_info(HG01566_ABO, "SVLEN=-5817;END=133258230;SVCLAIM=DJ")
        self.assertEqual([e.svtype for e in events(depth)], ["CNV"])
        self.assertEqual([e.svtype for e in events(both)], ["DEL"])

    def test_with_no_claim_the_type_decides(self):
        copy_number = with_info(HG01566_ABO, "SVLEN=-5817;SVTYPE=CNV;END=133258230")
        deletion = with_info(HG01566_ABO, "SVLEN=-5817;SVTYPE=DEL;END=133258230")
        self.assertEqual([e.svtype for e in events(copy_number)], ["CNV"])
        self.assertEqual([e.svtype for e in events(deletion)], ["DEL"])


class TestNamedRowsThroughTheMatcher(unittest.TestCase):
    """What each named row is given to, with the shipped database and forms."""

    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"),
            exons=load_coding_exons("GRCh38"),
        )

    def given_to(self, *rows):
        selected = select_best_per_vcf(self.matcher.match(self.defs, events(*rows)))
        return [(match.db.raw, match.vcf.id, match.matched_by) for match in selected]

    def test_hg01566_is_matched_to_the_abo_deletion_from_its_token(self):
        self.assertEqual(
            self.given_to(HG01566_ABO), [("133252413_del_6kb", "LOSS.1", "token")]
        )

    def test_hg01257_is_matched_to_the_ge_deletion_from_its_token(self):
        ((token, row, matched_by),) = self.given_to(HG01257_GE)
        self.assertEqual((row, matched_by), ("LOSS.2", "token"))
        self.assertIn("GE*01.-02.01", {d.id for d in self.defs if d.raw == token})

    def test_hg00622_is_matched_to_the_gyp_duplication_through_its_form(self):
        ((token, row, matched_by),) = self.given_to(HG00622_GYP)
        self.assertEqual((token, row), ("143999961_dup_119kb", "GAIN.1"))
        self.assertTrue(matched_by.startswith("form"), matched_by)

    def test_hg02012_depth_alone_is_matched_through_the_line_of_its_shape(self):
        self.assertEqual(
            self.given_to(HG02012_RHD),
            [("25272547_DEL_59419", "LOSS.3", "form(sv_forms.tsv:12)")],
        )

    def test_na20342_one_edge_at_a_junction_is_matched_to_nothing(self):
        self.assertEqual(self.given_to(NA20342_RHD), [])

    def test_hg01880_the_typed_row_is_selected_and_the_copy_number_row_is_not(self):
        self.assertEqual(
            [(token, row) for token, row, _ in
             self.given_to(HG01880_TYPED, HG01880_COPY_NUMBER)],
            [("143990949_del_19kb", "DEL.1")],
        )

    # The same three rows read as depth alone (made up: each of them claims a
    # junction too). The ABO deletion is written as a size and has no line in
    # the forms file, so a loss that holds its coding exons is matched to it
    # by them. So is the GE deletion, which is written as sequence: a depth
    # row cannot state bases. Four definitions hold GYPC exon 2 at nearly one
    # size, and the row's 3,631 bp are nearest GE*01.-02.03, not the
    # GE*01.-02.01 its own breakpoints name. The duplication has a line
    # recorded from typed rows and is not matched by exons.
    AS_DEPTH_ALONE = {
        "LOSS.1": [("133252413_del_6kb", "LOSS.1", "best_guess_exons(ABO:5-7)")],
        "LOSS.2": [("GE*01.-02.03", "LOSS.2", "best_guess_exons(GYPC:2)")],
        "GAIN.1": [],
    }

    def read_as(self, row):
        """As ``given_to``, a token that spells out its bases named by its allele."""
        return [
            (
                token if len(token) < 40
                else min(d.id for d in self.defs if d.raw == token),
                row_id,
                matched_by,
            )
            for token, row_id, matched_by in self.given_to(row)
        ]

    def test_the_same_rows_with_the_claim_taken_away(self):
        """Typed as a copy-number row and claiming nothing: depth alone."""
        for row in (HG01566_ABO, HG01257_GE, HG00622_GYP):
            with self.subTest(row=row[2]):
                unclaimed = with_info(row, row[7].replace(";SVCLAIM=DJ", ""))
                self.assertEqual(
                    self.read_as(unclaimed), self.AS_DEPTH_ALONE[row[2]]
                )

    def test_the_same_rows_claiming_depth_alone(self):
        for row in (HG01566_ABO, HG01257_GE, HG00622_GYP):
            with self.subTest(row=row[2]):
                depth = with_info(row, row[7].replace("SVCLAIM=DJ", "SVCLAIM=D"))
                self.assertEqual(self.read_as(depth), self.AS_DEPTH_ALONE[row[2]])


if __name__ == "__main__":
    unittest.main()
