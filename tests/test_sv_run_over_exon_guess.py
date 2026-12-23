"""A run of loss rows that fits a recorded shape is entered over an exon guess.

A loss row can be asked for twice: as one of a run of loss rows matched
through a recorded depth shape, and alone, matched by its exons to a
definition never observed. Where the row has fewer copies lost than the two
ask for, the match by exons is left out and the run is entered: the run fits
a shape recorded from carriers and accounts for every row of it, and the
match by exons is a best guess that accounts for one. Where the row has
lost more copies than the run is read with, the match by exons is entered
with the copies the run leaves.

No file measured has such rows, so every row here is made up (GRCh38): the
whole-gene RHD deletion in a recorded shape, written as loss rows of which
one holds exactly the coding exons of a deletion the database gives as a
size and no file has shown.
"""

import unittest

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    SvMatcher,
    SvReader,
    guesses_given_up_for_runs,
    load_coding_exons,
    load_db_defs,
    load_forms,
    losses_and_gains_of_file,
    pair_defs,
    rows_alone_inside_runs,
    runs_short_of_copies,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
EXONS_7_TO_10 = "25306595_DEL_25371"  # given as a size, never observed
EXON_9 = "25321886_DEL_74"  # given as a size, never observed
GIVEN_UP = "SV row matched by exons not entered, it is one of a run of loss rows"
RUN_LEFT_OUT = "SV run of loss rows not entered"


def copy_number_row(pos, end, alt, sample, filter_value="PASS"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        "chr1", pos, f"ROW.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


def loss(pos, end, sample="0/1:1", **more):
    return copy_number_row(pos, end, "<DEL>", sample, **more)


def gain(pos, end, sample="./1:3"):
    return copy_number_row(pos, end, "<DUP>", sample)


# Made up. The first recorded shape of the deletion, 25,271,073 to
# 25,331,683, as two rows: RHD coding exons 1 to 3, and exons 7 to 10.
EXONS_1_TO_3_ROW = loss(25271073, 25298347)
EXONS_7_TO_10_ROW = loss(25304408, 25331683)


def table_of(rows):
    return pd.DataFrame([[str(cell) for cell in row] for row in rows], columns=COLUMNS)


class Made(unittest.TestCase):
    """Rows through the matcher and through find_hits, the forms as shipped."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        cls.defs = load_db_defs(cls.db.df, svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"), exons=load_coding_exons("GRCh38")
        )
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def readings(self, *rows):
        table = table_of(rows)
        table["variant"] = [f"1:{row[1]}_{row[3]}_{row[4]}" for row in rows]
        events = list(SvReader(df=table, min_size=10).events())
        best = select_best_per_vcf(self.matcher.match(self.defs, events))
        pairs = losses_and_gains_of_file(
            pair_defs(self.defs, self.matcher.exons), events, self.matcher.exons
        ).matches
        return best, pairs

    def program(self, *rows):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        try:
            result = find_hits(
                self.db, (table_of(rows), "made_up"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH"]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, _, _, _ = result
        written = [str(line).strip() for line in lines]
        entered = {
            (word.split("=", 1)[1], line.split("matched_by=")[1].split(" ")[0])
            for line in written
            if line.startswith("Selected SV evidence")
            for word in line.split(" ")
            if word.startswith("database=")
        }
        return genotypes, entered, written


class TestTheGuessIsGivenUpForTheRun(Made):
    def test_made_up_both_readings_are_found_and_one_copy_is_lost(self):
        best, pairs = self.readings(EXONS_1_TO_3_ROW, EXONS_7_TO_10_ROW)
        self.assertEqual(
            sorted((m.db.raw, m.matched_by) for m in best),
            [
                (RHD_DELETION, "form(sv_forms.tsv:11)"),
                (EXONS_7_TO_10, "best_guess_exons(RHD:7-10)"),
            ],
        )
        self.assertEqual(len(pairs), 0)
        # Left as they are, the two readings ask the second row for two copies.
        self.assertEqual(
            [m.db.raw for m in runs_short_of_copies(best, pairs)], [RHD_DELETION]
        )

    def test_made_up_the_match_by_exons_is_the_one_given_up(self):
        best, pairs = self.readings(EXONS_1_TO_3_ROW, EXONS_7_TO_10_ROW)
        given_up = guesses_given_up_for_runs(best, pairs)
        self.assertEqual([m.db.raw for m in given_up], [EXONS_7_TO_10])
        kept = [m for m in best if not any(m is guess for guess in given_up)]
        self.assertEqual(runs_short_of_copies(kept, pairs), [])

    def test_made_up_through_the_program_the_deletion_is_entered(self):
        genotypes, entered, written = self.program(EXONS_1_TO_3_ROW, EXONS_7_TO_10_ROW)
        self.assertEqual(entered, {(f"1:{RHD_DELETION}", "form(sv_forms.tsv:11)")})
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        given_up = [line for line in written if line.startswith(GIVEN_UP)]
        self.assertEqual(len(given_up), 1)
        self.assertIn(
            f"database=1:{EXONS_7_TO_10} loss=1:25304408-25331683(GT=0/1,CN=1) "
            "matched_by=best_guess_exons(RHD:7-10)",
            given_up[0],
        )
        self.assertFalse([line for line in written if line.startswith(RUN_LEFT_OUT)])

    def test_made_up_the_second_recorded_shape_is_entered_the_same_way(self):
        _, entered, _ = self.program(loss(25273063, 25298347), EXONS_7_TO_10_ROW)
        self.assertEqual(entered, {(f"1:{RHD_DELETION}", "form(sv_forms.tsv:12)")})

    def test_made_up_a_piece_that_holds_one_exon_is_given_up_too(self):
        # Three rows; the middle one, 80 bp, holds coding exon 9 alone.
        genotypes, entered, written = self.program(
            loss(25271073, 25321880), loss(25321885, 25321965), loss(25321970, 25331683)
        )
        self.assertEqual(entered, {(f"1:{RHD_DELETION}", "form(sv_forms.tsv:11)")})
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertIn(f"database=1:{EXON_9} ", "".join(
            line for line in written if line.startswith(GIVEN_UP)
        ))

    def test_made_up_the_run_carries_the_filter_of_the_row_given_up(self):
        _, _, written = self.program(
            EXONS_1_TO_3_ROW, loss(25304408, 25331683, filter_value="cnvLength")
        )
        selected = [line for line in written if line.startswith("Selected SV evidence")]
        self.assertEqual(len(selected), 1)
        self.assertIn("FILTER=cnvLength matched_by=form(sv_forms.tsv:11)", selected[0])


class TestWhereNothingIsGivenUp(Made):
    def test_made_up_the_row_alone_is_still_matched_by_its_exons(self):
        best, pairs = self.readings(EXONS_7_TO_10_ROW)
        self.assertEqual(guesses_given_up_for_runs(best, pairs), [])
        _, entered, written = self.program(EXONS_7_TO_10_ROW)
        self.assertEqual(entered, {(f"1:{EXONS_7_TO_10}", "best_guess_exons(RHD:7-10)")})
        self.assertFalse([line for line in written if line.startswith(GIVEN_UP)])

    def test_made_up_a_run_no_row_of_which_is_matched_alone(self):
        # The second row starts before coding exon 6 and is matched to nothing
        # alone.
        best, pairs = self.readings(EXONS_1_TO_3_ROW, loss(25302000, 25331683))
        self.assertEqual([m.db.raw for m in best], [RHD_DELETION])
        self.assertEqual(guesses_given_up_for_runs(best, pairs), [])

    def test_made_up_a_run_short_for_another_reason_keeps_the_guess(self):
        # A gain over RHCE coding exons 1 to 3 faces the first row, and the
        # two are matched to a pair of definitions. Given the pair as it was
        # matched, the run is short of copies on its first row whether or not
        # the guess is left out, and nothing is given up.
        rows = (EXONS_1_TO_3_ROW, EXONS_7_TO_10_ROW, gain(25400000, 25423000))
        best, pairs = self.readings(*rows)
        self.assertEqual(len(pairs), 1)
        self.assertEqual(guesses_given_up_for_runs(best, pairs), [])
        # The program gives the pairs as they are entered. The run takes its
        # copies before the pair, which is then not entered, and the guess is
        # given up for the run.
        (guess,) = guesses_given_up_for_runs(best, [])
        self.assertEqual(guess.db.raw, EXONS_7_TO_10)
        _, entered, written = self.program(*rows)
        self.assertEqual(entered, {(f"1:{RHD_DELETION}", "form(sv_forms.tsv:11)")})
        self.assertEqual([line for line in written if line.startswith(RUN_LEFT_OUT)], [])
        self.assertEqual(len([line for line in written if line.startswith(GIVEN_UP)]), 1)
        self.assertEqual(
            len([line for line in written if line.startswith("SV loss and gain not entered")]),
            1,
        )



class TestTheGuessIsEnteredWithTheCopyLeft(Made):
    """A row that has lost more copies than the run is read with."""

    BOTH_COPIES = loss(25304408, 25331683, sample="1/1:0")

    def test_made_up_the_run_leaves_the_row_one_copy(self):
        best, pairs = self.readings(EXONS_1_TO_3_ROW, self.BOTH_COPIES)
        (found,) = rows_alone_inside_runs(best)
        self.assertEqual(found.match.matched_by, "best_guess_exons(RHD:7-10)")
        self.assertEqual([run.matched_by for run in found.runs], ["form(sv_forms.tsv:11)"])
        self.assertEqual(found.left.vcf.sample_value, "0/1:0")
        self.assertEqual(found.left.written.sample_value, "1/1:0")
        self.assertEqual(found.left.to_runs, 1)
        entered = [found.left if match is found.match else match for match in best]
        self.assertEqual(runs_short_of_copies(entered, pairs), [])
        self.assertEqual(guesses_given_up_for_runs(entered, pairs), [])

    def test_made_up_a_row_left_no_copy_is_not_given(self):
        # One copy on each row, and both copies on each row: the run takes
        # every copy the second row has lost, and the match by exons is left
        # to be given up.
        for first, second in (("0/1:1", "0/1:1"), ("1/1:0", "1/1:0")):
            with self.subTest(first=first, second=second):
                best, pairs = self.readings(
                    loss(25271073, 25298347, sample=first),
                    loss(25304408, 25331683, sample=second),
                )
                self.assertEqual(rows_alone_inside_runs(best), [])
                (guess,) = guesses_given_up_for_runs(best, pairs)
                self.assertEqual(guess.db.raw, EXONS_7_TO_10)

    def test_made_up_a_run_left_out_takes_nothing_from_the_row(self):
        best, _ = self.readings(EXONS_1_TO_3_ROW, self.BOTH_COPIES)
        runs = [match for match in best if match.vcf.pieces]
        self.assertEqual(rows_alone_inside_runs(best, runs), [])

    def test_made_up_through_the_program_both_are_entered(self):
        genotypes, entered, written = self.program(EXONS_1_TO_3_ROW, self.BOTH_COPIES)
        self.assertEqual(
            entered,
            {
                (f"1:{RHD_DELETION}", "form(sv_forms.tsv:11)"),
                (f"1:{EXONS_7_TO_10}", "best_guess_exons(RHD:7-10)"),
            },
        )
        # The definition matched by exons is one of several its allele
        # needs, so alone it names no allele here.
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(
            [line for line in written if f"database=1:{EXONS_7_TO_10} " in line],
            [
                "Selected SV evidence: sample=made_up "
                "database=1:25306595_DEL_25371 source=1:25304408_cnv_27kb "
                "POS=25304408 END=25331683 SVLEN=-27275 GT=0/1 PS=. FILTER=PASS "
                "matched_by=best_guess_exons(RHD:7-10) claim=D "
                "GT_written=1/1 copies_to_run=1"
            ],
        )
        self.assertEqual([line for line in written if line.startswith(GIVEN_UP)], [])
        self.assertEqual([line for line in written if line.startswith(RUN_LEFT_OUT)], [])

    def test_made_up_both_copies_on_both_rows_are_the_run_s(self):
        genotypes, entered, written = self.program(
            loss(25271073, 25298347, sample="1/1:0"), self.BOTH_COPIES
        )
        self.assertEqual(entered, {(f"1:{RHD_DELETION}", "form(sv_forms.tsv:11)")})
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        self.assertEqual(len([line for line in written if line.startswith(GIVEN_UP)]), 1)

    def test_made_up_a_piece_that_holds_one_exon_is_entered_with_its_copy_left(self):
        # Three rows; the middle one, 80 bp, holds coding exon 9 alone and
        # has lost both copies.
        _, entered, written = self.program(
            loss(25271073, 25321880),
            loss(25321885, 25321965, sample="1/1:0"),
            loss(25321970, 25331683),
        )
        self.assertEqual(
            entered,
            {
                (f"1:{RHD_DELETION}", "form(sv_forms.tsv:11)"),
                (f"1:{EXON_9}", "best_guess_exons(RHD:9)"),
            },
        )
        (line,) = [line for line in written if f"database=1:{EXON_9} " in line]
        self.assertTrue(line.endswith(" GT=0/1 PS=. FILTER=PASS "
                                      "matched_by=best_guess_exons(RHD:9) claim=D "
                                      "GT_written=1/1 copies_to_run=1"), line)

    def test_made_up_not_ruled_each_is_entered_with_its_own_filter(self):
        # The second row fails FILTER for the call itself. The run carries
        # the value of every row of it and the match by exons that of its
        # own row; what FILTER should do here is not ruled.
        _, _, written = self.program(
            EXONS_1_TO_3_ROW, loss(25304408, 25331683, sample="1/1:0", filter_value="cnvQual")
        )
        selected = [line for line in written if line.startswith("Selected SV evidence")]
        self.assertEqual(len(selected), 2)
        for line in selected:
            self.assertIn(" FILTER=cnvQual ", line)


if __name__ == "__main__":
    unittest.main()
