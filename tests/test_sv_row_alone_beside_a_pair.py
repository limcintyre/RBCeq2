"""A loss row matched alone that is also the loss of a pair of definitions.

One loss row from depth alone can be asked for twice: alone, through a
recorded depth shape of a single definition, and with a gain in the facing
gene, as a pair of definitions that states a stretch replaced. The database
allows it in one place: the shape of the whole-gene RHD deletion that ends
after coding exon 9 (line 18 of the forms file) holds exactly RHD exons 1 to
9, the stretch ``RHD*01N.02`` replaces with RHCE exons 1 to 9.

The pair takes its copies from the row first: a deletion writes no gain, and
a loss and a gain over the same exons state a stretch replaced. The copies
the row has lost beyond those are read as the single definition, unphased.

No file measured has the layout, so the rows that show it are made up and
said to be. The other rows are those of named samples in their short-read
files (GRCh38), with INFO cut down to the fields the reader uses and the row
ids shortened. The table given to the program holds structural rows alone;
with no small variant written, a copy of RHD that is not deleted is written
``RHD*10.00``, and a pair read alone and unphased gives two genotypes.
"""

import unittest
from dataclasses import replace

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    SvMatcher,
    SvReader,
    copies_lost,
    load_coding_exons,
    load_db_defs,
    load_forms,
    losses_and_gains_of_file,
    pair_defs,
    rows_alone_beside_pairs,
    runs_short_of_copies,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
PAIR = ("1:25272546_DEL_49415", "1:25370466_INS_50398")
LINE_18 = "form(sv_forms.tsv:18)"
AS_A_PAIR = "exons_lost_and_gained(RHD:1-9<RHCE:1-9)"


def depth_row(pos, end, alt, sample, fmt="GT:CN", filter_value="PASS"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        "chr1", pos, f"DEPTH.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D", fmt, sample,
    )


def loss(pos, end, sample="0/1:1", fmt="GT:CN"):
    return depth_row(pos, end, "<DEL>", sample, fmt)


def gain(pos, end, sample="./1:3"):
    return depth_row(pos, end, "<DUP>", sample)


# HG01990, and the same row in HG03470: RHD exons 1 to 9 on one copy, and no
# other row near RHD or RHCE.
HG01990 = (loss(25271073, 25323028),)
# Made up: one more copy of RHCE exons 1 to 9.
GAIN_OF_ONE = gain(25366000, 25421000)
GAIN_OF_TWO = gain(25366000, 25421000, "1/1:4")
# Made up: HG01990's row with both copies lost.
BOTH_LOST = loss(25271073, 25323028, "1/1:0")
# Made up: a loss of RHD exons 1 to 9 that starts 500 bp into the shape of
# line 18 and so fits no recorded shape.
FITS_NO_SHAPE = loss(25271573, 25323028)
# HG01107, and the same rows in HG02971, HG03198 and HG03577: one copy lost
# over all of RHD in three rows, both copies over exons 4 to 7, and one more
# copy of RHCE exons 2 to 7.
HG01107 = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
    gain(25381890, 25416272),
)
# HG04039: one copy lost over RHD exons 3 to 9 and one more copy of RHCE
# exons 3 to 9. The rows of its file that hold no coding exon are left out.
HG04039 = (loss(25288042, 25325028), gain(25366423, 25405351))


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Read(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.exons = load_coding_exons("GRCh38")
        cls.matcher = SvMatcher(forms=load_forms(cls.defs, "GRCh38"), exons=cls.exons)
        cls.pairs = pair_defs(cls.defs, cls.exons)

    def read(self, *rows):
        """Give the matches, the pairs and the rows alone beside a pair."""
        held = events(*rows)
        best = select_best_per_vcf(self.matcher.match(self.defs, held))
        pairs = list(losses_and_gains_of_file(self.pairs, held, self.exons).matches)
        return best, pairs, rows_alone_beside_pairs(best, pairs)


class TestTheRowAndThePair(Read):
    def test_hg01990_has_no_gain_and_is_left_as_it_is(self):
        best, pairs, beside = self.read(*HG01990)
        self.assertEqual([(m.db.raw, m.matched_by) for m in best], [(RHD_DELETION, LINE_18)])
        self.assertEqual(pairs, [])
        self.assertEqual(beside, [])

    def test_made_up_one_copy_lost_and_one_gained_is_the_pair_alone(self):
        best, pairs, beside = self.read(*HG01990, GAIN_OF_ONE)
        (found,) = beside
        self.assertIs(found.match, best[0])
        self.assertEqual(found.pair.pair.tokens, PAIR)
        self.assertEqual(found.pair.genotype, "0/1")
        self.assertIsNone(found.left)

    def test_made_up_both_copies_lost_and_one_gained_leaves_one_copy(self):
        best, pairs, beside = self.read(BOTH_LOST, GAIN_OF_ONE)
        (found,) = beside
        self.assertEqual(found.pair.genotype, "0/1")
        left = found.left
        self.assertEqual((left.db.raw, left.matched_by), (RHD_DELETION, LINE_18))
        # The row is read with the copy left; what the file writes is kept.
        self.assertEqual(left.vcf.sample_value, "0/1:0")
        self.assertEqual(left.written.sample_value, "1/1:0")
        self.assertEqual((copies_lost(left.written), copies_lost(left.vcf)), (2, 1))
        self.assertEqual(
            (left.vcf.pos, left.vcf.end, left.vcf.id, left.vcf.filter_value),
            (left.written.pos, left.written.end, left.written.id, "PASS"),
        )

    def test_made_up_both_copies_lost_and_two_gained_is_the_pair_alone(self):
        best, pairs, beside = self.read(BOTH_LOST, GAIN_OF_TWO)
        (found,) = beside
        self.assertEqual(found.pair.genotype, "1/1")
        self.assertIsNone(found.left)

    def test_made_up_a_phased_row_is_left_one_copy_unphased(self):
        # No row says which chromosome the pair is on, so the copy left is on
        # neither in particular.
        phased = loss(25271073, 25323028, "1|1:0:77", fmt="GT:CN:PS")
        best, pairs, beside = self.read(phased, GAIN_OF_ONE)
        (found,) = beside
        self.assertEqual(found.left.vcf.sample_value, "0/1:0:.")
        self.assertEqual(found.left.written.sample_value, "1|1:0:77")

    def test_made_up_the_same_holds_for_a_row_matched_by_its_exons(self):
        # No definition is matched by exons to a row that a pair also takes.
        # The match of line 18 is rewritten here as one by exons to show that
        # the way the row was matched alone is not asked.
        best, pairs, _ = self.read(BOTH_LOST, GAIN_OF_ONE)
        by_exons = replace(
            best[0],
            form=None,
            exons=self.exons.touched("1", 25271074, 25323028),
        )
        self.assertEqual(by_exons.matched_by, "best_guess_exons(RHD:1-9)")
        (found,) = rows_alone_beside_pairs([by_exons], pairs)
        self.assertEqual(found.left.vcf.sample_value, "0/1:0")

    def test_made_up_a_loss_that_fits_no_shape_is_in_the_pair_alone(self):
        best, pairs, beside = self.read(FITS_NO_SHAPE, GAIN_OF_ONE)
        self.assertEqual(best, [])
        self.assertEqual([pair.pair.tokens for pair in pairs], [PAIR])
        self.assertEqual(beside, [])

    def test_made_up_a_gain_over_fewer_exons_makes_no_pair(self):
        # RHCE exons 2 to 9: the pair's insertion holds exon 1 too.
        best, pairs, beside = self.read(*HG01990, gain(25375000, 25421000))
        self.assertEqual(pairs, [])
        self.assertEqual(beside, [])
        self.assertEqual([m.matched_by for m in best], [LINE_18])

    def test_made_up_a_gain_the_sample_does_not_call_makes_no_pair(self):
        best, pairs, beside = self.read(*HG01990, gain(25366000, 25421000, "./.:2"))
        self.assertEqual(pairs, [])
        self.assertEqual(beside, [])


class TestRowsLeftAsTheyAre(Read):
    def test_hg01107_a_run_and_a_pair_share_a_row_with_two_copies_lost(self):
        # The middle row gives one copy to the run and one to the pair. A run
        # is not a row matched alone.
        best, pairs, beside = self.read(*HG01107)
        self.assertEqual(
            [(m.db.raw, m.matched_by, len(m.vcf.pieces)) for m in best],
            [(RHD_DELETION, "form(sv_forms.tsv:11)", 3)],
        )
        self.assertEqual(
            [(pair.loss.pos, pair.genotype) for pair in pairs], [(25294315, "0/1")]
        )
        self.assertEqual(beside, [])
        self.assertEqual(runs_short_of_copies(best, pairs), [])

    def test_hg04039_a_pair_alone(self):
        best, pairs, beside = self.read(*HG04039)
        self.assertEqual(best, [])
        self.assertEqual(len(pairs), 1)
        self.assertEqual(beside, [])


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
        return genotypes["RHD"], [str(line).strip() for line in lines]

    @staticmethod
    def matched_by(lines):
        return [
            line.split(" matched_by=")[1].split(" ")[0]
            for line in lines
            if line.startswith("Selected SV evidence")
        ]

    @staticmethod
    def starting(lines, start):
        return [line for line in lines if line.startswith(start)]

    def test_hg01990_one_copy_of_rhd_lost(self):
        genotype, lines = self.run_rows(*HG01990)
        self.assertEqual(genotype, "RHD*01N.01/RHD*10.00")
        self.assertEqual(self.matched_by(lines), [LINE_18])
        self.assertEqual(self.starting(lines, "SV row matched alone not entered"), [])

    def test_made_up_one_copy_lost_and_one_gained_reads_as_the_pair_alone(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotype, lines = self.run_rows(*HG01990, GAIN_OF_ONE, flags=flags)
                alone, _ = self.run_rows(FITS_NO_SHAPE, GAIN_OF_ONE, flags=flags)
                self.assertEqual(genotype, "RHD*10.00/RHD*10.00,RHD*01N.02/RHD*10.00")
                self.assertEqual(genotype, alone)
                self.assertEqual(self.matched_by(lines), [AS_A_PAIR])
                self.assertEqual(
                    self.starting(lines, "SV row matched alone not entered"),
                    [
                        "SV row matched alone not entered, a loss and a gain "
                        "matched to a pair of definitions take every copy it has "
                        "lost: sample=named_sample database=1:25272547_DEL_59419 "
                        "loss=1:25271073-25323028(GT=0/1,CN=1) "
                        "matched_by=form(sv_forms.tsv:18) "
                        "pair=1:25272546_DEL_49415+1:25370466_INS_50398"
                    ],
                )
                # The row is in the pair, so it is not a row matched to nothing.
                self.assertEqual(self.starting(lines, "SV row matched to no definition"), [])

    def test_made_up_both_copies_lost_and_one_gained_reads_as_both(self):
        genotype, lines = self.run_rows(BOTH_LOST, GAIN_OF_ONE)
        self.assertEqual(
            genotype,
            "RHD*01N.01/RHD*01N.02,RHD*01N.01/RHD*10.00,RHD*01N.02/RHD*10.00",
        )
        self.assertEqual(self.matched_by(lines), [LINE_18, AS_A_PAIR])
        self.assertEqual(
            self.starting(lines, "Selected SV evidence")[0],
            "Selected SV evidence: sample=named_sample "
            "database=1:25272547_DEL_59419 source=1:25271073_cnv_51kb "
            "POS=25271073 END=25323028 SVLEN=-51955 GT=0/1 PS=. FILTER=PASS "
            "matched_by=form(sv_forms.tsv:18) claim=D GT_written=1/1 "
            "copies_to_pair=1",
        )
        self.assertEqual(self.starting(lines, "SV row matched alone not entered"), [])

    def test_made_up_both_copies_lost_and_two_gained_reads_as_the_pair_twice(self):
        genotype, lines = self.run_rows(BOTH_LOST, GAIN_OF_TWO)
        self.assertEqual(genotype, "RHD*01N.02/RHD*01N.02")
        self.assertEqual(self.matched_by(lines), [AS_A_PAIR])
        self.assertEqual(len(self.starting(lines, "SV row matched alone not entered")), 1)

    def test_made_up_both_copies_lost_and_no_gain_reads_as_the_deletion_twice(self):
        genotype, lines = self.run_rows(BOTH_LOST)
        self.assertEqual(genotype, "RHD*01N.01/RHD*01N.01")
        self.assertEqual(self.matched_by(lines), [LINE_18])
        self.assertNotIn("GT_written", self.starting(lines, "Selected SV evidence")[0])

    def test_hg01107_the_run_and_the_pair_are_entered_as_before(self):
        genotype, lines = self.run_rows(*HG01107)
        self.assertEqual(
            self.matched_by(lines),
            ["form(sv_forms.tsv:11)", "exons_lost_and_gained(RHD:4-7<RHCE:2-7)"],
        )
        self.assertEqual(self.starting(lines, "SV row matched alone not entered"), [])
        self.assertEqual(genotype, "RHD*01N.01/RHD*10.00")


if __name__ == "__main__":
    unittest.main()
