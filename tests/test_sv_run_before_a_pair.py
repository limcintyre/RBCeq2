"""A loss row asked for by a run of loss rows and by a pair of definitions.

A loss row from depth alone can be asked for twice: as one of a run of loss
rows that fits a recorded depth shape, and, with a gain in the facing gene,
as the loss of a pair of definitions (a stretch of one gene replaced by a
stretch of another).

The run takes its copies from the row first. It accounts for every loss row
of it; the pair accounts for one of them and the gain, and a stretch replaced
on a copy leaves the rows beside it with that copy. The pair is entered with
the copies the run leaves the row where those are fewer than its genotype
calls, unphased, and is not entered where none is left.

A row of the run that fits a shape of the run's definition alone, and is
also the loss of a pair, gives the copies the run leaves it to the pair
before they are added to the run: the gain tells a stretch replaced from a
deletion.

Five files measured have a row in a run and in a pair (HG01107, HG02144,
HG02971, HG03198, HG03577), each with copies enough for both. No file has
the row short of copies, so the rows that show it are made up and said to
be. The other rows are those of named samples in their short-read files
(GRCh38), with INFO cut down to the fields the reader uses and the row ids
shortened. The table given to the program holds structural rows alone; with
no small variant written, a copy of RHD that is not deleted is written
``RHD*10.00`` and a copy of GYPB ``GYPB*04``, and two definitions read
unphased give every genotype they allow.
"""

import unittest
from dataclasses import replace
from unittest import mock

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
    pairs_beside_runs,
    runs_beside_pairs,
    runs_short_of_copies,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
EXONS_4_TO_7_PAIR = ("1:25300945_DEL_5784", "1:25385710_INS_6431")
EXONS_1_TO_9_PAIR = ("1:25272546_DEL_49415", "1:25370466_INS_50398")
GYPB_110_KB = "143914828_del_110kb"
GYPB_EXON_2_PAIR = ("4:144001241_del_18kb", "4:144120545_dup_20kb")
LINE_11 = "form(sv_forms.tsv:11)"
LINE_13 = "form(sv_forms.tsv:13)"
LINE_18 = "form(sv_forms.tsv:18)"
PAIR_LEFT_OUT = "SV loss and gain not entered, a run of loss rows"
RUN_LEFT_OUT = "SV run of loss rows not entered"


def depth_row(pos, end, alt, sample, fmt="GT:CN", filter_value="PASS", chrom="chr1"):
    sign = -1 if alt == "<DEL>" else 1
    return (
        chrom, pos, f"DEPTH.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={sign * (end - pos)};SVTYPE=CNV;END={end};SVCLAIM=D", fmt, sample,
    )


def loss(pos, end, sample="0/1:1", **more):
    return depth_row(pos, end, "<DEL>", sample, **more)


def gain(pos, end, sample="./1:3", **more):
    return depth_row(pos, end, "<DUP>", sample, **more)


# HG01107: all of RHD in three rows, the middle one (coding exons 4 to 7) on
# both copies, and one extra copy over RHCE. The three losses make a run over
# the full shape (line 11); the middle loss and the gain fit a pair.
HG01107_LOSSES = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
)
HG01107_GAIN = gain(25381890, 25416272)
HG01107 = (*HG01107_LOSSES, HG01107_GAIN)


def rhd_in_three(first="0/1:1", middle="0/1:1", last="0/1:1", extra="./1:3", **more):
    """Made up: HG01107's rows with the copies changed."""
    return (
        loss(25271073, 25294011, first, **more),
        loss(25294315, 25310557, middle),
        loss(25310558, 25331683, last),
        gain(25381890, 25416272, extra),
    )


def rhd_in_two(first="1/1:0", last="0/1:1"):
    """Made up: RHD in two rows, with a gain over RHCE coding exons 1 to 9.

    The first row holds coding exons 1 to 9: it fits the shape of line 18
    alone and, with the gain, a pair. The two rows make a run over the full
    shape of line 11.
    """
    return (
        loss(25271073, 25323028, first),
        loss(25323029, 25331683, last),
        gain(25366423, 25425000),
    )


def gypb_in_three(middle="0/1:1"):
    """Made up: the 110 kb shape in three rows, with a gain over GYPA exon 2.

    The middle row holds coding exon 2 of GYPB and no other; with the gain
    it fits a pair. The three losses make a run over the shape of line 13.
    """
    return (
        loss(143918160, 144000999, chrom="chr4"),
        loss(144001000, 144019000, middle, chrom="chr4"),
        loss(144019001, 144022741, chrom="chr4"),
        gain(144120545, 144140545, chrom="chr4"),
    )


def with_a_made_up_shape(forms, token, start, end):
    """Add a loss shape that is in no forms file, as line 99, for one test."""
    forms = dict(forms)
    (key,) = [k for k in forms if k[1] == token]
    forms[key] = (
        *forms[key],
        replace(
            forms[key][0], row_kind="LOSS", start_low=start, start_high=start,
            end_low=end, end_high=end, length_low=end - start,
            length_high=end - start, line=99,
        ),
    )
    return forms


class Read(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.exons = load_coding_exons("GRCh38")
        cls.matcher = SvMatcher(forms=load_forms(cls.defs, "GRCh38"), exons=cls.exons)

    def readings(self, *rows):
        events = list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())
        best = select_best_per_vcf(self.matcher.match(self.defs, events))
        pairs = losses_and_gains_of_file(
            pair_defs(self.defs, self.exons), events, self.exons
        ).matches
        return best, pairs

    @staticmethod
    def gt(event):
        return event.sample_value.split(":")[0]


class TestThePairBesideARun(Read):
    def test_hg01107_has_copies_enough_for_both(self):
        best, pairs = self.readings(*HG01107)
        (run,) = best
        self.assertEqual((run.db.raw, run.matched_by, self.gt(run.vcf)), (RHD_DELETION, LINE_11, "0/1"))
        (pair,) = pairs
        self.assertEqual((pair.pair.tokens, pair.genotype), (EXONS_4_TO_7_PAIR, "0/1"))
        self.assertEqual(pairs_beside_runs(best, pairs), [])
        self.assertEqual(runs_short_of_copies(best, pairs), [])

    def test_made_up_one_copy_on_every_row_leaves_the_pair_none(self):
        best, pairs = self.readings(*rhd_in_three())
        (found,) = pairs_beside_runs(best, pairs)
        self.assertIs(found.pair, pairs[0])
        self.assertEqual([run.matched_by for run in found.runs], [LINE_11])
        self.assertEqual(found.to_runs, 1)
        self.assertIsNone(found.left)
        # As matched, the two would ask more of the middle row than it has.
        self.assertEqual(len(runs_short_of_copies(best, pairs)), 1)
        self.assertEqual(runs_short_of_copies(best, []), [])

    def test_made_up_both_copies_on_every_row_leaves_the_pair_none(self):
        # The run is read with both copies and takes both from every row.
        best, pairs = self.readings(*rhd_in_three("1/1:0", "1/1:0", "1/1:0"))
        (run,) = best
        self.assertEqual(self.gt(run.vcf), "1/1")
        (found,) = pairs_beside_runs(best, pairs)
        self.assertIsNone(found.left)

    def test_made_up_a_pair_that_asks_two_copies_is_left_one(self):
        # The middle row has lost two copies and the gain states two extra:
        # the pair is matched on both copies. The run takes one.
        best, pairs = self.readings(*rhd_in_three(middle="1/1:0", extra="./1:4"))
        (pair,) = pairs
        self.assertEqual(pair.genotype, "1/1")
        (found,) = pairs_beside_runs(best, pairs)
        self.assertEqual(found.to_runs, 1)
        self.assertEqual((found.left.genotype, found.left.phase_set), ("0/1", "."))
        self.assertEqual(found.left.copies, (2, 2))
        self.assertIs(found.left.loss, pair.loss)
        self.assertEqual(runs_short_of_copies(best, [found.left]), [])

    def test_made_up_a_phased_pair_is_left_its_copy_unphased(self):
        rows = (
            loss(25271073, 25294011, "1|0:1:7", fmt="GT:CN:PS"),
            loss(25294315, 25310557, "1|1:0:7", fmt="GT:CN:PS"),
            loss(25310558, 25331683, "1|0:1:7", fmt="GT:CN:PS"),
            gain(25381890, 25416272, "1|1:4:7", fmt="GT:CN:PS"),
        )
        best, pairs = self.readings(*rows)
        (pair,) = pairs
        self.assertEqual((pair.genotype, pair.phase_set), ("1|1", "7"))
        (found,) = pairs_beside_runs(best, pairs)
        self.assertEqual((found.left.genotype, found.left.phase_set), ("0/1", "."))

    def test_made_up_a_run_left_out_takes_nothing_from_the_pair(self):
        best, pairs = self.readings(*rhd_in_three())
        self.assertEqual(pairs_beside_runs(best, pairs, best), [])

    def test_made_up_a_pair_whose_loss_is_in_no_run_is_not_given(self):
        # The exons 1 to 9 row alone, both copies, and the gain: no run.
        best, pairs = self.readings(*rhd_in_two()[::2])
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs_beside_runs(best, pairs), [])

    def test_made_up_a_glycophorin_run_before_a_pair_of_another_gene(self):
        best, pairs = self.readings(*gypb_in_three())
        (run,) = best
        self.assertEqual((run.db.raw, run.matched_by), (GYPB_110_KB, LINE_13))
        (pair,) = pairs
        self.assertEqual(pair.pair.tokens, GYPB_EXON_2_PAIR)
        (found,) = pairs_beside_runs(best, pairs)
        self.assertIsNone(found.left)
        best, pairs = self.readings(*gypb_in_three("1/1:0"))
        self.assertEqual(pairs_beside_runs(best, pairs), [])


class TestTheRowAloneOfARunBesideAPair(Read):
    def test_made_up_the_row_alone_gives_its_other_copy_to_the_pair(self):
        best, pairs = self.readings(*rhd_in_two())
        (run,) = best
        # As matched, the run holds the copy the exons 1 to 9 row adds.
        self.assertEqual((run.matched_by, self.gt(run.vcf)), (LINE_11, "1/1"))
        self.assertEqual([(m.matched_by, self.gt(m.vcf)) for m in run.alone], [(LINE_18, "1/1")])
        (pair,) = pairs
        self.assertEqual((pair.pair.tokens, pair.genotype), (EXONS_1_TO_9_PAIR, "0/1"))
        (found,) = runs_beside_pairs(best, pairs)
        self.assertIs(found.match, run)
        self.assertIs(found.pair, pair)
        self.assertEqual(found.to_pair, 1)
        self.assertEqual(self.gt(found.left.vcf), "0/1")
        self.assertIsNone(found.left.written)
        self.assertEqual(found.left.alone, run.alone)
        # The run then leaves the pair the copy it asks.
        self.assertEqual(pairs_beside_runs([found.left], pairs), [])
        self.assertEqual(runs_short_of_copies([found.left], pairs), [])

    def test_made_up_no_gain_and_the_copy_stays_with_the_run(self):
        best, pairs = self.readings(*rhd_in_two()[:2])
        self.assertEqual(pairs, ())
        self.assertEqual(runs_beside_pairs(best, pairs), [])
        self.assertEqual(self.gt(best[0].vcf), "1/1")

    def test_made_up_a_row_that_adds_no_copy_gives_none_up(self):
        # One copy on the exons 1 to 9 row: the run takes it, nothing is
        # added, and the pair is left none.
        best, pairs = self.readings(*rhd_in_two("0/1:1"))
        self.assertEqual(runs_beside_pairs(best, pairs), [])
        (found,) = pairs_beside_runs(best, pairs)
        self.assertIsNone(found.left)

    def test_made_up_both_copies_on_both_rows_are_the_run_s(self):
        # The run is read with both copies; the row alone adds none.
        best, pairs = self.readings(*rhd_in_two("1/1:0", "1/1:0"))
        self.assertEqual(runs_beside_pairs(best, pairs), [])
        (found,) = pairs_beside_runs(best, pairs)
        self.assertIsNone(found.left)


class TestThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the forms file as shipped."""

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
        _, genotypes, _, _, _, _ = result
        return genotypes, [str(line).strip() for line in lines]

    @staticmethod
    def starting(lines, start):
        return [line for line in lines if line.startswith(start)]

    def selected(self, lines):
        return self.starting(lines, "Selected SV evidence")

    def test_hg01107_is_read_as_before(self):
        genotypes, lines = self.run_rows(*HG01107)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(
            self.selected(lines),
            [
                "Selected SV evidence: sample=named_sample "
                "database=1:25272547_DEL_59419 "
                "source=1:25271073_loss_25331683 POS=25271073 END=25331683 "
                "SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:11) claim=D "
                "rows=loss=1:25271073-25294011(GT=0/1,CN=1)"
                "+loss=1:25294315-25310557(GT=1/1,CN=0)"
                "+loss=1:25310558-25331683(GT=0/1,CN=1)",
                "Selected SV evidence: sample=named_sample "
                "database=1:25300945_DEL_5784+1:25385710_INS_6431 "
                "source=depth loss=1:25294315-25310557(GT=1/1,CN=0) "
                "gain=1:25381890-25416272(GT=./1,CN=3) copies_lost=2 "
                "copies_gained=1 GT=0/1 PS=. FILTER=PASS "
                "matched_by=exons_lost_and_gained(RHD:4-7<RHCE:2-7)",
            ],
        )
        self.assertEqual(self.starting(lines, PAIR_LEFT_OUT), [])
        self.assertEqual(self.starting(lines, RUN_LEFT_OUT), [])

    def test_made_up_one_copy_on_every_row_is_the_deletion_and_no_pair(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, lines = self.run_rows(*rhd_in_three(), flags=flags)
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                (line,) = self.selected(lines)
                self.assertIn(f"database=1:{RHD_DELETION} ", line)
                self.assertIn(" GT=0/1 ", line)
                self.assertEqual(
                    self.starting(lines, PAIR_LEFT_OUT),
                    [
                        "SV loss and gain not entered, a run of loss rows "
                        "that fits a recorded shape takes every copy the "
                        "loss row has lost: sample=named_sample "
                        "database=1:25300945_DEL_5784+1:25385710_INS_6431 "
                        "source=depth loss=1:25294315-25310557(GT=0/1,CN=1) "
                        "gain=1:25381890-25416272(GT=./1,CN=3) "
                        "matched_by=exons_lost_and_gained(RHD:4-7<RHCE:2-7) "
                        "run=1:25272547_DEL_59419[form(sv_forms.tsv:11)]"
                    ],
                )
                self.assertEqual(self.starting(lines, RUN_LEFT_OUT), [])
                # The gain is named by the line above and by no other.
                self.assertEqual(self.starting(lines, "SV row matched to no"), [])

    def test_made_up_the_same_rows_with_no_gain_give_the_same_cell(self):
        genotypes, lines = self.run_rows(*rhd_in_three()[:3])
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(self.starting(lines, PAIR_LEFT_OUT), [])

    def test_made_up_both_copies_on_every_row_is_the_deletion_twice(self):
        genotypes, lines = self.run_rows(*rhd_in_three("1/1:0", "1/1:0", "1/1:0"))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        (line,) = self.selected(lines)
        self.assertIn(f"database=1:{RHD_DELETION} ", line)
        self.assertIn(" GT=1/1 ", line)
        self.assertEqual(len(self.starting(lines, PAIR_LEFT_OUT)), 1)

    def test_made_up_one_copy_on_the_middle_row_alone_is_the_run_s(self):
        # The outer rows have lost both copies and the middle row one. The
        # run is read with one and takes it; the pair is left none.
        genotypes, lines = self.run_rows(*rhd_in_three("1/1:0", "0/1:1", "1/1:0"))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(len(self.selected(lines)), 1)
        self.assertEqual(len(self.starting(lines, PAIR_LEFT_OUT)), 1)

    def test_made_up_a_pair_that_asks_two_copies_is_entered_with_one(self):
        genotypes, lines = self.run_rows(*rhd_in_three(middle="1/1:0", extra="./1:4"))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        run, pair = self.selected(lines)
        self.assertIn(f"database=1:{RHD_DELETION} ", run)
        self.assertEqual(
            pair,
            "Selected SV evidence: sample=named_sample "
            "database=1:25300945_DEL_5784+1:25385710_INS_6431 "
            "source=depth loss=1:25294315-25310557(GT=1/1,CN=0) "
            "gain=1:25381890-25416272(GT=./1,CN=4) copies_lost=2 "
            "copies_gained=2 copies_to_run=1 GT=0/1 PS=. FILTER=PASS "
            "matched_by=exons_lost_and_gained(RHD:4-7<RHCE:2-7)",
        )
        self.assertEqual(self.starting(lines, PAIR_LEFT_OUT), [])
        self.assertEqual(self.starting(lines, RUN_LEFT_OUT), [])

    def test_made_up_not_ruled_a_gain_that_fails_filter_changes_nothing(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                rows = (*rhd_in_three()[:3], gain(25381890, 25416272, filter_value="cnvQual"))
                genotypes, lines = self.run_rows(*rows, flags=flags)
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                self.assertEqual(len(self.starting(lines, PAIR_LEFT_OUT)), 1)

    def test_made_up_not_ruled_a_run_that_fails_filter_still_takes_its_copies(self):
        # The first row fails FILTER for the call itself. The run carries the
        # value and takes its copies all the same, so by default neither the
        # deletion nor the pair is called. Whether a run that is to be
        # excluded should give way to the pair is not ruled; this is what is
        # built.
        rows = rhd_in_three(filter_value="cnvQual")
        for flags, cell in (((), "RHD*10.00/RHD*10.00"), (("--no_filter",), "RHD*01N.01/RHD*10.00")):
            with self.subTest(flags=flags):
                genotypes, lines = self.run_rows(*rows, flags=flags)
                self.assertEqual(genotypes["RHD"], cell)
                (line,) = self.selected(lines)
                self.assertIn(" FILTER=cnvQual ", line)
                self.assertEqual(len(self.starting(lines, PAIR_LEFT_OUT)), 1)

    def test_made_up_a_run_left_out_gives_the_pair_its_copy_back(self):
        # A shape that is in no forms file, added for this test alone: a loss
        # from the start of the last row of RHD to 25,340,000, recorded for
        # another definition. With a loss row after RHD, that last row is in
        # two runs with one copy lost; both are left out, and the pair is
        # entered with the copy the middle row has lost.
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        forms = with_a_made_up_shape(
            load_forms(defs, "GRCh38"), "25300945_DEL_5784", 25310558, 25340000
        )
        with mock.patch("rbceq2.main.load_forms", return_value=forms):
            _, lines = self.run_rows(*rhd_in_three(), loss(25331684, 25340000))
        self.assertEqual(len(self.starting(lines, RUN_LEFT_OUT)), 2)
        self.assertEqual(self.starting(lines, PAIR_LEFT_OUT), [])
        (line,) = self.selected(lines)
        self.assertIn(
            "database=1:25300945_DEL_5784+1:25385710_INS_6431 source=depth "
            "loss=1:25294315-25310557(GT=0/1,CN=1) "
            "gain=1:25381890-25416272(GT=./1,CN=3) copies_lost=1 "
            "copies_gained=1 GT=0/1 ",
            line,
        )

    def test_made_up_the_row_alone_of_a_run_gives_its_other_copy_to_the_pair(self):
        genotypes, lines = self.run_rows(*rhd_in_two())
        self.assertEqual(
            genotypes["RHD"],
            "RHD*01N.01/RHD*01N.02,RHD*01N.01/RHD*10.00,RHD*01N.02/RHD*10.00",
        )
        self.assertEqual(
            self.selected(lines),
            [
                "Selected SV evidence: sample=named_sample "
                "database=1:25272547_DEL_59419 "
                "source=1:25271073_loss_25331683 POS=25271073 END=25331683 "
                "SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:11) claim=D "
                "also_alone=loss=1:25271073-25323028(GT=1/1,CN=0)"
                "[form(sv_forms.tsv:18)] copies_to_pair=1 "
                "rows=loss=1:25271073-25323028(GT=1/1,CN=0)"
                "+loss=1:25323029-25331683(GT=0/1,CN=1)",
                "Selected SV evidence: sample=named_sample "
                "database=1:25272546_DEL_49415+1:25370466_INS_50398 "
                "source=depth loss=1:25271073-25323028(GT=1/1,CN=0) "
                "gain=1:25366423-25425000(GT=./1,CN=3) copies_lost=2 "
                "copies_gained=1 GT=0/1 PS=. FILTER=PASS "
                "matched_by=exons_lost_and_gained(RHD:1-9<RHCE:1-9)",
            ],
        )
        self.assertEqual(self.starting(lines, RUN_LEFT_OUT), [])

    def test_made_up_the_same_rows_with_no_gain_are_the_deletion_twice(self):
        genotypes, lines = self.run_rows(*rhd_in_two()[:2])
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        (line,) = self.selected(lines)
        self.assertIn(" GT_of_run=0/1 copies_added=1 ", line)
        self.assertNotIn("copies_to_pair", line)

    def test_made_up_the_row_alone_of_a_run_with_one_copy_leaves_the_pair_none(self):
        genotypes, lines = self.run_rows(*rhd_in_two("0/1:1"))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        (line,) = self.selected(lines)
        self.assertNotIn("copies_to_pair", line)
        (left_out,) = self.starting(lines, PAIR_LEFT_OUT)
        self.assertIn("database=1:25272546_DEL_49415+1:25370466_INS_50398 ", left_out)

    def test_made_up_both_copies_on_both_rows_are_the_deletion_twice(self):
        genotypes, lines = self.run_rows(*rhd_in_two("1/1:0", "1/1:0"))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        self.assertEqual(len(self.selected(lines)), 1)
        self.assertEqual(len(self.starting(lines, PAIR_LEFT_OUT)), 1)

    def test_made_up_a_glycophorin_run_before_a_pair_of_another_gene(self):
        genotypes, lines = self.run_rows(*gypb_in_three())
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.01")
        (line,) = self.selected(lines)
        self.assertIn(f"database=4:{GYPB_110_KB} ", line)
        (left_out,) = self.starting(lines, PAIR_LEFT_OUT)
        self.assertTrue(
            left_out.endswith(
                "matched_by=exons_lost_and_gained(GYPB:2<GYPA:2) "
                "run=4:143914828_del_110kb[form(sv_forms.tsv:13)]"
            ),
            left_out,
        )
        # Both copies on the middle row: the run and the pair, one each.
        _, lines = self.run_rows(*gypb_in_three("1/1:0"))
        self.assertEqual(len(self.selected(lines)), 2)
        self.assertEqual(self.starting(lines, PAIR_LEFT_OUT), [])


if __name__ == "__main__":
    unittest.main()
