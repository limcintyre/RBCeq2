"""A loss written in pieces: a run of loss rows matched to a recorded depth shape.

Ruled on 19 and 20 December (depth rulings 22 to 26):

    22  a line recorded from loss rows is fitted by one row, or by a run of
        loss rows that follow one another whose first start and last end are
        each within 300 bp of the line's;
    23  the rows of a run together cover at least 0.8 of the line's length;
    24  a run is read with the fewest copies lost on any of its rows, and what
        a row has lost beyond that stays for one other reading;
    25  a run carries every FILTER value of its rows;
    26  rows that together fit no line enter nothing as a run, and each is
        read on its own as before;
    27  a gain row lying between two loss rows does not end the run.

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
    load_coding_exons,
    load_db_defs,
    load_forms,
    losses_and_gains_of_file,
    pair_defs,
    runs_short_of_copies,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import BeyondLogicError, sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
EXCHANGE_4_TO_7 = ("1:25300945_DEL_5784", "1:25385710_INS_6431")
GYPB_05N_01 = "143914828_del_110kb"
GYPB_05N_02 = "143991719_del_103kb"
LINE_11 = "form(sv_forms.tsv:11)"
LINE_18 = "form(sv_forms.tsv:18)"


def depth_row(pos, end, alt, sample, filter_value="PASS", chrom="chr1"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        chrom, pos, f"DEPTH.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


def loss(pos, end, sample="0/1:1", filter_value="PASS", chrom="chr1"):
    return depth_row(pos, end, "<DEL>", sample, filter_value, chrom)


def gain(pos, end, sample="./1:3"):
    return depth_row(pos, end, "<DUP>", sample)


# HG00099, and the same two rows in 66 more files: exon 1, and exons 3 to 10.
HG00099 = (loss(25271073, 25283065), loss(25288042, 25331683))
# HG00342 and HG03727: exons 1 and 2, and exons 3 to 10.
HG00342 = (loss(25271073, 25284636), loss(25288042, 25331683))
# HG01596: the widest gap measured, 8,947 bp; the rows cover 85% of the shape.
HG01596 = (loss(25271073, 25283065), loss(25292012, 25331683))
# HG03577, and the same rows in HG01107, HG02971 and HG03198: both copies lost
# over exons 4 to 7, and one more copy of RHCE exons 4 to 7.
HG03577 = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
    gain(25381890, 25401351),
)
# HG02144: both copies lost over exons 4 to 9, and a failing row at the end.
HG02144 = (
    loss(25271073, 25294011),
    loss(25294315, 25325028, "1/1:0"),
    loss(25329521, 25331683, filter_value="cnvLength"),
    gain(25366423, 25399049),
)
# HG01101: two failing rows.
HG01101 = (
    loss(25271073, 25321785),
    loss(25321786, 25325028, "1/1:0", "cnvLength"),
    loss(25329521, 25331683, filter_value="cnvLength"),
)
# HG01512: a failing row on which both copies are lost.
HG01512 = (
    loss(25271073, 25284636),
    loss(25288042, 25294011, "1/1:0", "cnvLength"),
    loss(25294315, 25331683),
)
# HG02970, at the glycophorin genes: the middle row is lost on both copies.
HG02970 = (
    loss(143918160, 143990039, chrom="chr4"),
    loss(143992550, 144022741, "1/1:0", chrom="chr4"),
    loss(144028393, 144094798, chrom="chr4"),
)
# HG00173: starts at the first shape's start and ends 6,655 bp short of its end.
# The first two rows are the third shape recorded for the deletion, which ends
# at 25,323,028; the third row is read on its own.
HG00173 = (
    loss(25271073, 25283065),
    loss(25288042, 25323028),
    loss(25323029, 25325028, "1/1:0", "cnvLength"),
)
# HG01883 and HG03109: neither edge of the shape.
HG01883 = (
    loss(25288042, 25310557),
    loss(25318537, 25325028, filter_value="cnvLength"),
    gain(25366423, 25416272),
)
HG03109 = (
    loss(25294315, 25298016, filter_value="cnvLength"),
    loss(25316539, 25325028, filter_value="cnvLength"),
    gain(25359582, 25377889),
)
# HG02283, and the same rows in NA19019: the exchange of exons 4 to 7 and a
# short loss after it.
HG02283 = (
    loss(25294315, 25310557),
    loss(25323029, 25325028, filter_value="cnvLength"),
    gain(25381890, 25399049),
)
# HG01047, and the same rows in NA20503 and NA20801: one more copy of exon 2
# between the two losses, and losses over RHCE exon 2. HG02697 has the same
# with the gain's FILTER cnvLength alone.
HG01047 = (
    loss(25271073, 25283065),
    depth_row(25283196, 25288041, "<DUP>", "./1:3", "cnvLength;cnvLikelihoodRatio"),
    loss(25288042, 25331683),
    loss(25405352, 25408800, "1/1:0", "cnvLength"),
    loss(25408801, 25410249, filter_value="cnvLength"),
)
# HG00129: the whole shape in one row, both copies lost.
HG00129 = loss(25271073, 25331683, "1/1:0")
# A typed row of the same deletion as long reads write it (line 2).
TYPED_DELETION = (
    "chr1", 25265487, "TYPED.1", "N", "<DEL>", "50", "PASS",
    "SVLEN=-70328;SVTYPE=DEL;END=25335815", "GT", "0/1",
)


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Matched(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.exons = load_coding_exons("GRCh38")
        cls.shipped = load_forms(cls.defs, "GRCh38")
        cls.matcher = SvMatcher(forms=cls.shipped, exons=cls.exons)

    def matches(self, *rows, forms=None):
        matcher = self.matcher if forms is None else SvMatcher(forms=forms, exons=self.exons)
        return matcher.match(self.defs, events(*rows))

    def matched(self, *rows, forms=None):
        return {
            (match.db.raw, match.matched_by) for match in self.matches(*rows, forms=forms)
        }


class TestARunFitsTheLineOfItsShape(Matched):
    def test_the_named_runs_of_two_rows_fit_the_rhd_line(self):
        for sample, rows in (
            ("HG00099", HG00099), ("HG00342", HG00342), ("HG01596", HG01596),
        ):
            with self.subTest(sample=sample):
                (match,) = self.matches(*rows)
                self.assertEqual((match.db.raw, match.matched_by), (RHD_DELETION, LINE_11))
                self.assertEqual(match.variant, "1:25271073_loss_25331683")
                self.assertEqual(match.vcf.sample_value, "0/1:.")
                self.assertEqual(match.vcf.filter_value, "PASS")
                self.assertEqual(
                    [(row.pos, row.end) for row in match.vcf.pieces],
                    [(row[1], int(row[7].split("END=")[1].split(";")[0])) for row in rows],
                )
                self.assertEqual(match.distance, 0)

    def test_each_row_of_hg00099_alone_is_matched_to_nothing(self):
        for row in HG00099:
            self.assertEqual(self.matched(row), set())

    def test_without_the_lines_recorded_from_loss_rows_a_run_is_matched_to_nothing(self):
        typed_only = {
            key: tuple(f for f in forms if f.row_kind not in ("LOSS", "GAIN"))
            for key, forms in self.shipped.items()
        }
        self.assertEqual(self.matched(*HG00099, forms=typed_only), set())
        self.assertEqual(
            SvMatcher(forms={}, exons=self.exons).runs(events(*HG00099)), []
        )

    def test_hg00129_the_whole_shape_in_one_row_is_matched_as_before(self):
        (match,) = self.matches(HG00129)
        self.assertEqual((match.db.raw, match.matched_by), (RHD_DELETION, LINE_11))
        self.assertEqual(match.vcf.pieces, ())
        self.assertEqual(match.variant.split("_")[0], "1:25271073")

    def test_made_up_a_run_that_starts_where_the_second_rhd_shape_starts(self):
        # Line 12 records the shape that starts at 25,273,063.
        rows = (loss(25273063, 25283065), loss(25288042, 25331683))
        self.assertEqual(self.matched(*rows), {(RHD_DELETION, "form(sv_forms.tsv:12)")})

    def test_made_up_the_margin_at_each_edge_is_300_bp(self):
        for first_start, last_end, fits in (
            (25271073 - 300, 25331683, True),
            (25271073 - 301, 25331683, False),
            (25271073, 25331683 + 300, True),
            (25271073, 25331683 + 301, False),
        ):
            with self.subTest(first_start=first_start, last_end=last_end):
                rows = (loss(first_start, 25283065), loss(25288042, last_end))
                self.assertEqual(
                    self.matched(*rows), {(RHD_DELETION, LINE_11)} if fits else set()
                )

    def test_made_up_a_run_is_not_matched_by_its_exons(self):
        # With no line of any kind for the whole-gene RHD deletion it has
        # never been observed, and one row that holds its coding exons is
        # matched to it by them. A run is compared with recorded depth shapes
        # alone, so HG00099's two rows are then matched to nothing.
        unobserved = {
            key: forms for key, forms in self.shipped.items() if key[1] != RHD_DELETION
        }
        self.assertEqual(
            self.matched(HG00129, forms=unobserved),
            {(RHD_DELETION, "best_guess_exons(RHD:1-10)")},
        )
        self.assertEqual(self.matched(*HG00099, forms=unobserved), set())


class TestTheRowsCoverFourFifthsOfTheShape(Matched):
    def test_hg01596_covers_85_percent_and_fits(self):
        (match,) = self.matches(*HG01596)
        covered = sum(row.end - row.pos for row in match.vcf.pieces)
        self.assertEqual(covered, 51663)  # of 60,610

    def test_made_up_the_limit_is_inclusive(self):
        # 0.8 of 60,610 is 48,488: 11,992 in the first row and 36,496 more.
        at_the_limit = (loss(25271073, 25283065), loss(25295187, 25331683))
        one_base_short = (loss(25271073, 25283065), loss(25295188, 25331683))
        self.assertEqual(self.matched(*at_the_limit), {(RHD_DELETION, LINE_11)})
        self.assertEqual(self.matched(*one_base_short), set())

    def test_made_up_a_short_loss_at_each_end_of_the_shape_is_not_the_shape(self):
        # 25,271,073 to 25,283,065 is alone in one file measured and
        # 25,329,521 to 25,331,683 in three; no file has both and nothing else.
        rows = (loss(25271073, 25283065), loss(25329521, 25331683, filter_value="cnvLength"))
        self.assertEqual(self.matched(*rows), set())


class TestWhichRowsMakeARun(Matched):
    def runs(self, *rows):
        return [
            [(piece.pos, piece.end) for piece in run.pieces]
            for run in self.matcher.runs(events(*rows))
        ]

    def test_hg00173_its_first_two_rows_fit_the_shape_that_ends_after_exon_9(self):
        self.assertEqual(
            self.runs(*HG00173), [[(25271073, 25283065), (25288042, 25323028)]]
        )
        self.assertEqual(self.matched(*HG00173), {(RHD_DELETION, LINE_18)})

    def test_hg01883_hg03109_and_hg02283_fit_no_shape(self):
        for sample, rows in (
            ("HG01883", HG01883), ("HG03109", HG03109), ("HG02283", HG02283),
        ):
            with self.subTest(sample=sample):
                self.assertEqual(self.runs(*rows), [])
                self.assertEqual(self.matched(*rows), set())

    def test_hg01047_a_gain_between_the_two_losses_does_not_end_the_run(self):
        self.assertEqual(
            self.runs(*HG01047), [[(25271073, 25283065), (25288042, 25331683)]]
        )
        (match,) = self.matches(*HG01047)
        self.assertEqual((match.db.raw, match.matched_by), (RHD_DELETION, LINE_11))
        # The gain row is not one of the run's rows and gives it no FILTER.
        self.assertEqual(match.vcf.filter_value, "PASS")
        self.assertEqual(match.vcf.sample_value, "0/1:.")

    def test_made_up_a_loss_that_overlaps_the_one_before_ends_the_run(self):
        overlapping = (loss(25271073, 25289000), loss(25288042, 25331683))
        self.assertEqual(self.runs(*overlapping), [])

    def test_made_up_rows_of_other_samples_in_one_file_are_left_out(self):
        # A file of several samples has every sample's rows. This sample
        # calls no alternate allele on the rows between and around its own.
        others = (
            loss(25273063, 25331683, "./.:."),
            loss(25283065, 25288042, "0/0:2"),
            gain(25283065, 25288042, "./.:."),
        )
        (match,) = self.matches(*HG00099, *others)
        self.assertEqual((match.db.raw, match.matched_by), (RHD_DELETION, LINE_11))
        self.assertEqual(len(match.vcf.pieces), 2)

    def test_made_up_a_row_on_which_no_alternate_allele_is_called_is_in_no_run(self):
        uncalled_first = (loss(25271073, 25283065, "./.:."), HG00099[1])
        self.assertEqual(self.runs(*uncalled_first), [])

    def test_made_up_a_third_loss_after_the_shape_is_left_out_of_the_run(self):
        after = loss(25340000, 25345000)
        self.assertEqual(
            self.runs(*HG00099, after), [[(25271073, 25283065), (25288042, 25331683)]]
        )

    def test_made_up_gains_are_not_read_in_runs(self):
        # The gain shape of line 16 written in two pieces.
        pieces = (
            depth_row(143999879, 144050000, "<DUP>", "./1:3", chrom="chr4"),
            depth_row(144055000, 144119377, "<DUP>", "./1:3", chrom="chr4"),
        )
        self.assertEqual(self.runs(*pieces), [])
        self.assertEqual(self.matched(*pieces), set())


class TestARunIsReadWithTheFewestCopiesLost(Matched):
    def run_matches(self, *rows):
        return {
            match.db.raw: match for match in self.matches(*rows) if match.vcf.pieces
        }

    def test_hg03577_one_copy_though_exons_4_to_7_are_lost_on_both(self):
        (match,) = self.run_matches(*HG03577).values()
        self.assertEqual((match.db.raw, match.matched_by), (RHD_DELETION, LINE_11))
        self.assertEqual(match.vcf.sample_value, "0/1:.")
        self.assertEqual(len(match.vcf.pieces), 3)

    def test_hg02970_the_middle_row_gives_one_copy_to_each_of_two_shapes(self):
        found = self.run_matches(*HG02970)
        self.assertEqual(
            {token: match.matched_by for token, match in found.items()},
            {
                GYPB_05N_01: "form(sv_forms.tsv:13)",
                GYPB_05N_02: "form(sv_forms.tsv:14)",
            },
        )
        for match in found.values():
            self.assertEqual(match.vcf.sample_value, "0/1:.")
        self.assertEqual(found[GYPB_05N_01].variant, "4:143918160_loss_144022741")
        self.assertEqual(found[GYPB_05N_02].variant, "4:143992550_loss_144094798")
        self.assertEqual(runs_short_of_copies(found.values(), ()), [])

    def test_made_up_a_run_lost_on_both_copies_throughout_is_both_copies(self):
        rows = (loss(25271073, 25283065, "1/1:0"), loss(25288042, 25331683, "1/1:0"))
        (match,) = self.matches(*rows)
        self.assertEqual(match.vcf.sample_value, "1/1:.")

    def test_made_up_rows_with_different_numbers_of_alleles_make_no_run(self):
        rows = (loss(25271073, 25283065, "1:0"), loss(25288042, 25331683))
        self.assertEqual(self.matched(*rows), set())


class TestARowsCopiesAreNotReadTwice(Matched):
    def left_out(self, *rows):
        held = events(*rows)
        best = select_best_per_vcf(self.matcher.match(self.defs, held))
        pairs = losses_and_gains_of_file(
            pair_defs(self.defs, self.exons), held, self.exons
        )
        return best, pairs, runs_short_of_copies(best, pairs.matches)

    def test_hg03577_the_run_and_the_exchange_each_take_one_of_two_copies(self):
        best, pairs, short = self.left_out(*HG03577)
        self.assertEqual([m.pair.tokens for m in pairs.matches], [EXCHANGE_4_TO_7])
        self.assertEqual(pairs.matches[0].genotype, "0/1")
        self.assertEqual([m.db.raw for m in best], [RHD_DELETION])
        self.assertEqual(short, [])

    def test_made_up_one_copy_lost_is_asked_for_by_a_run_and_an_exchange(self):
        # HG03577's rows with one copy lost over exons 4 to 7: the run would
        # take it and the exchange would take it again. No file measured has
        # this, and it is not ruled; the run is left out and the exchange
        # stands as before.
        rows = (HG03577[0], loss(25294315, 25310557), HG03577[2], HG03577[3])
        best, pairs, short = self.left_out(*rows)
        self.assertEqual([m.pair.tokens for m in pairs.matches], [EXCHANGE_4_TO_7])
        self.assertEqual([m.db.raw for m in short], [RHD_DELETION])
        self.assertTrue(short[0].vcf.pieces)

    def test_made_up_one_copy_lost_is_asked_for_by_two_runs(self):
        # HG02970's rows with one copy lost on the middle row.
        rows = (HG02970[0], loss(143992550, 144022741, chrom="chr4"), HG02970[2])
        _, _, short = self.left_out(*rows)
        self.assertEqual(sorted(m.db.raw for m in short), sorted([GYPB_05N_01, GYPB_05N_02]))

    def test_a_row_matched_alone_is_never_left_out(self):
        _, _, short = self.left_out(HG00129)
        self.assertEqual(short, [])


class TestARunCarriesTheFilterOfItsRows(Matched):
    def test_the_named_runs_with_a_failing_row(self):
        for sample, rows in (
            ("HG01101", HG01101), ("HG01512", HG01512), ("HG02144", HG02144),
        ):
            with self.subTest(sample=sample):
                (match,) = [m for m in self.matches(*rows) if m.vcf.pieces]
                self.assertEqual(match.vcf.filter_value, "cnvLength")

    def test_made_up_every_other_value_once_in_order(self):
        rows = (
            loss(25271073, 25283065, filter_value="cnvQual;cnvLength"),
            loss(25288042, 25331683, filter_value="cnvLength"),
        )
        (match,) = self.matches(*rows)
        self.assertEqual(match.vcf.filter_value, "cnvLength;cnvQual")


class TestARunBesideATypedRow(Matched):
    def test_made_up_the_typed_row_is_the_evidence_and_the_run_agrees(self):
        (match,) = self.matches(TYPED_DELETION, *HG00099)
        self.assertEqual(match.vcf.svtype, "DEL")
        self.assertEqual(match.vcf.pieces, ())
        (run,) = match.agreeing
        self.assertEqual(len(run.pieces), 2)

    def test_made_up_the_sample_is_refused_where_the_two_give_different_genotypes(self):
        both_copies = (*TYPED_DELETION[:9], "1/1")
        with self.assertRaises(BeyondLogicError):
            self.matches(both_copies, *HG00099)


class TestThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the forms file as shipped.

    The table holds the structural rows alone. With no small variant written,
    the program names a copy of RHD that is not deleted ``RHD*10.00``; the
    sample's whole file gives ``RHD*01`` there.
    """

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, *rows, flags=()):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        table = pd.DataFrame([[str(cell) for cell in row] for row in rows], columns=COLUMNS)
        try:
            result = find_hits(
                self.db, (table, "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH", *flags]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, alphanumeric, _, _ = result
        written = [str(line).strip() for line in lines]
        return (
            genotypes,
            alphanumeric,
            [line for line in written if "Selected SV evidence" in line],
            [line for line in written if "run of loss rows not entered" in line],
        )

    def test_hg00099_one_copy_of_rhd_lost(self):
        genotypes, alphanumeric, selected, _ = self.run_rows(*HG00099)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(alphanumeric["RHD"], "D+partial(DAU0)")
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=1:25272547_DEL_59419 source=1:25271073_loss_25331683 "
                "POS=25271073 END=25331683 SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:11) claim=D "
                "rows=loss=1:25271073-25283065(GT=0/1,CN=1)"
                "+loss=1:25288042-25331683(GT=0/1,CN=1)"
            ],
        )

    def test_hg01596_the_widest_gap_measured(self):
        genotypes, _, selected, _ = self.run_rows(*HG01596)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertIn("+loss=1:25292012-25331683(GT=0/1,CN=1)", selected[0])

    def test_hg03577_the_deletion_on_one_copy_and_the_exchange_on_the_other(self):
        genotypes, _, selected, left_out = self.run_rows(*HG03577)
        self.assertEqual(left_out, [])
        self.assertEqual(len(selected), 2)
        self.assertIn("database=1:25272547_DEL_59419 ", selected[0])
        self.assertIn(" GT=0/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:11)", selected[0])
        self.assertIn(
            "database=1:25300945_DEL_5784+1:25385710_INS_6431 source=depth", selected[1]
        )
        self.assertIn("copies_lost=2 copies_gained=1 GT=0/1", selected[1])
        # The whole file gives RHD*01N.01/RHD*01N.07 and three more pairs of
        # the deletion with an allele of the exchange; these rows alone give
        # the deletion on one copy.
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_hg01101_and_hg01512_a_failing_row_that_is_not_about_correctness(self):
        for rows in (HG01101, HG01512):
            for flags in ((), ("--no_filter",)):
                with self.subTest(first=rows[0][1], second=rows[1][1], flags=flags):
                    genotypes, _, selected, _ = self.run_rows(*rows, flags=flags)
                    self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                    self.assertIn(" FILTER=cnvLength ", selected[0])

    def test_hg02144_the_exchange_keeps_its_own_filter(self):
        _, _, selected, _ = self.run_rows(*HG02144)
        self.assertIn(" FILTER=cnvLength matched_by=form(sv_forms.tsv:11)", selected[0])
        self.assertIn(" FILTER=PASS matched_by=exons_lost_and_gained", selected[1])

    def test_made_up_a_row_that_doubts_the_call_drops_the_run_unless_no_filter(self):
        rows = (HG00099[0], loss(25288042, 25331683, filter_value="cnvQual"))
        genotypes, _, selected, _ = self.run_rows(*rows)
        self.assertIn(" FILTER=cnvQual ", selected[0])
        self.assertEqual(genotypes["RHD"], "RHD*10.00/RHD*10.00")
        genotypes, _, _, _ = self.run_rows(*rows, flags=("--no_filter",))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_made_up_a_run_lost_on_both_copies_throughout(self):
        rows = (loss(25271073, 25283065, "1/1:0"), loss(25288042, 25331683, "1/1:0"))
        genotypes, alphanumeric, _, _ = self.run_rows(*rows)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        self.assertEqual(alphanumeric["RHD"], "D-")

    def test_hg02970_one_copy_of_each_of_two_deletions(self):
        genotypes, _, selected, left_out = self.run_rows(*HG02970)
        self.assertEqual(left_out, [])
        self.assertEqual(
            genotypes["GYPB"],
            "GYPB*05N.01/GYPB*05N.02,GYPB*04/GYPB*05N.01,GYPB*04/GYPB*05N.02",
        )
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=4:143914828_del_110kb source=4:143918160_loss_144022741 "
                "POS=143918160 END=144022741 SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:13) claim=D "
                "rows=loss=4:143918160-143990039(GT=0/1,CN=1)"
                "+loss=4:143992550-144022741(GT=1/1,CN=0)",
                "Selected SV evidence: sample=named_sample "
                "database=4:143991719_del_103kb source=4:143992550_loss_144094798 "
                "POS=143992550 END=144094798 SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:14) claim=D "
                "rows=loss=4:143992550-144022741(GT=1/1,CN=0)"
                "+loss=4:144028393-144094798(GT=0/1,CN=1)",
            ],
        )

    def test_hg01047_the_deletion_is_entered_beside_the_gain_in_the_gap(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, _, selected, left_out = self.run_rows(*HG01047, flags=flags)
                self.assertEqual(left_out, [])
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                (line,) = selected
                self.assertIn(
                    " GT=0/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:11) claim=D "
                    "rows=loss=1:25271073-25283065(GT=0/1,CN=1)"
                    "+loss=1:25288042-25331683(GT=0/1,CN=1)",
                    line,
                )

    def test_hg00173_the_deletion_is_entered_from_its_first_two_rows(self):
        genotypes, _, selected, left_out = self.run_rows(*HG00173)
        self.assertEqual(left_out, [])
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        (line,) = selected
        self.assertIn(
            " source=1:25271073_loss_25323028 POS=25271073 END=25323028 SVLEN=0 "
            "GT=0/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:18) claim=D "
            "rows=loss=1:25271073-25283065(GT=0/1,CN=1)"
            "+loss=1:25288042-25323028(GT=0/1,CN=1)",
            line,
        )

    def test_hg02283_the_exchange_is_entered_as_before_and_no_run(self):
        _, _, selected, left_out = self.run_rows(*HG02283)
        self.assertEqual(left_out, [])
        (line,) = selected
        self.assertIn("database=1:25300945_DEL_5784+1:25385710_INS_6431 source=depth", line)

    def test_made_up_a_run_left_out_for_want_of_copies_is_written_to_the_debug_record(self):
        rows = (HG03577[0], loss(25294315, 25310557), HG03577[2], HG03577[3])
        _, _, selected, left_out = self.run_rows(*rows)
        self.assertEqual(
            left_out,
            [
                "SV run of loss rows not entered, a row has fewer copies lost "
                "than is asked of it: sample=named_sample "
                "database=1:25272547_DEL_59419 "
                "rows=loss=1:25271073-25294011(GT=0/1,CN=1)"
                "+loss=1:25294315-25310557(GT=0/1,CN=1)"
                "+loss=1:25310558-25331683(GT=0/1,CN=1) "
                "matched_by=form(sv_forms.tsv:11)"
            ],
        )
        (line,) = selected
        self.assertIn("database=1:25300945_DEL_5784+1:25385710_INS_6431 source=depth", line)

    def test_made_up_a_run_that_agrees_with_a_typed_row_is_named_with_its_rows(self):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        table = pd.DataFrame(
            [[str(cell) for cell in row] for row in (TYPED_DELETION, *HG00099)],
            columns=COLUMNS,
        )
        try:
            find_hits(
                self.db, (table, "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH"]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        (agrees,) = [str(line).strip() for line in lines if "depth row agrees" in str(line)]
        self.assertTrue(
            agrees.endswith(
                "loss=1:25271073-25331683(GT=0/1,CN=.) FILTER=PASS "
                "rows=loss=1:25271073-25283065(GT=0/1,CN=1)"
                "+loss=1:25288042-25331683(GT=0/1,CN=1)"
            ),
            agrees,
        )


if __name__ == "__main__":
    unittest.main()
