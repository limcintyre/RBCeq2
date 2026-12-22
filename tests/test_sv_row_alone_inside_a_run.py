"""A loss row that fits a recorded shape alone and is one row of a run.

One loss row from depth alone can be asked for twice: alone, through a
recorded depth shape, and as one of a run of loss rows that fits a longer
recorded shape. The forms file allows it in two places:

    the whole-gene RHD deletion: the shapes that end after coding exon 9
    (line 18) and after coding exon 7 (line 19) lie inside the full shape
    (line 11), and line 19 inside line 18. The row alone and the run name one
    definition.

    the glycophorins: the shape of the 110 kb deletion of GYPB (line 13)
    lies inside the shape of the 224 kb deletion of GYPB and GYPE (line 15).
    The row alone and the run name two definitions.

The run takes its copies from the row first: a deletion that ends at the
row's edges writes no loss beside it. The copies the row has lost beyond
those are read as the row alone, unphased, and are added to the run's where
both name one definition.

No file measured has the layout, so the rows that show it are made up and
said to be. The other rows are those of named samples in their short-read
files (GRCh38), with INFO cut down to the fields the reader uses and the row
ids shortened. The table given to the program holds structural rows alone;
with no small variant written, a copy of RHD that is not deleted is written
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
    copies_lost,
    load_coding_exons,
    load_db_defs,
    load_forms,
    rows_alone_inside_runs,
    runs_short_of_copies,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
RHD_DELETION = "25272547_DEL_59419"
GYPB_110_KB = "143914828_del_110kb"
GYPB_103_KB = "143991719_del_103kb"
GYPB_GYPE_224_KB = "143858891_del_224kb"
LINE_11 = "form(sv_forms.tsv:11)"
LINE_13 = "form(sv_forms.tsv:13)"
LINE_14 = "form(sv_forms.tsv:14)"
LINE_15 = "form(sv_forms.tsv:15)"
LINE_18 = "form(sv_forms.tsv:18)"
LINE_19 = "form(sv_forms.tsv:19)"


def loss(pos, end, sample="0/1:1", fmt="GT:CN", filter_value="PASS", chrom="chr1"):
    return (
        chrom, pos, f"DEPTH.{pos}", "N", "<DEL>", "50", filter_value,
        f"SVLEN={pos - end};SVTYPE=CNV;END={end};SVCLAIM=D", fmt, sample,
    )


def gyp(pos, end, sample="0/1:1"):
    return loss(pos, end, sample, chrom="chr4")


# HG01990, and the same row in HG03470: RHD exons 1 to 9 on one copy, the
# shape of line 18, and no other row near RHD.
HG01990 = loss(25271073, 25323028)
# Made up: the rest of the gene, to the end of the full shape (line 11).
REST_AFTER_EXON_9 = loss(25323029, 25331683)
# HG00096's row at RHD: exons 1 to 7 on one copy, the shape of line 19.
HG00096_AT_RHD = loss(25271073, 25316538)
# Made up: exons 8 and 9, to the end of line 18; and exons 8 to 10, to the
# end of line 11.
EXONS_8_AND_9 = loss(25316539, 25323028)
REST_AFTER_EXON_7 = loss(25316539, 25331683)
# HG01107, and the same rows in three more files: all of RHD in three rows,
# none of which fits a shape alone.
HG01107 = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
)
# HG01242, and the same row in 17 more files: one copy of GYPB lost, the
# shape of line 13.
HG01242 = gyp(143918160, 144022741)
# Made up: the stretches either side of it, out to the edges of line 15.
BEFORE_IT = gyp(143857904, 143918159)
AFTER_IT = gyp(144022742, 144082684)
# HG02970: three losses, the middle one on both copies. No row fits a shape
# alone; two runs share the middle row (lines 13 and 14).
HG02970 = (
    gyp(143918160, 143990039),
    gyp(143992550, 144022741, "1/1:0"),
    gyp(144028393, 144094798),
)


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Read(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"), exons=load_coding_exons("GRCh38")
        )

    def best(self, *rows):
        return select_best_per_vcf(self.matcher.match(self.defs, events(*rows)))

    def at(self, token, *rows):
        return [match for match in self.best(*rows) if match.db.raw == token]


class TestOneDefinition(Read):
    """The row alone and the run are both the whole-gene RHD deletion."""

    def test_hg01990_alone_is_left_as_it_is(self):
        (match,) = self.at(RHD_DELETION, HG01990)
        self.assertEqual((match.matched_by, match.vcf.sample_value), (LINE_18, "0/1:1"))
        self.assertEqual((match.alone, match.written), ((), None))

    def test_hg01107_a_run_with_no_row_that_fits_alone_is_left_as_it_is(self):
        (match,) = self.at(RHD_DELETION, *HG01107)
        self.assertEqual((match.matched_by, match.vcf.sample_value), (LINE_11, "0/1:."))
        self.assertEqual((match.alone, match.written), ((), None))

    def test_made_up_one_copy_on_both_rows_is_the_run_once(self):
        (match,) = self.at(RHD_DELETION, HG01990, REST_AFTER_EXON_9)
        self.assertEqual(match.matched_by, LINE_11)
        self.assertEqual(len(match.vcf.pieces), 2)
        self.assertEqual(match.vcf.sample_value, "0/1:.")
        self.assertIsNone(match.written)
        # The row that fits line 18 alone is named, and not matched apart.
        (alone,) = match.alone
        self.assertEqual(
            (alone.matched_by, alone.vcf.pos, alone.vcf.end),
            (LINE_18, 25271073, 25323028),
        )
        self.assertEqual(len(self.best(HG01990, REST_AFTER_EXON_9)), 1)

    def test_made_up_both_copies_on_the_row_alone_adds_a_copy_to_the_run(self):
        (match,) = self.at(
            RHD_DELETION, loss(25271073, 25323028, "1/1:0"), REST_AFTER_EXON_9
        )
        self.assertEqual(match.matched_by, LINE_11)
        # The run as its rows give it, and as it is entered.
        self.assertEqual(match.written.sample_value, "0/1:.")
        self.assertEqual(match.vcf.sample_value, "1/1:.")
        self.assertEqual((copies_lost(match.written), copies_lost(match.vcf)), (1, 2))
        self.assertEqual([m.matched_by for m in match.alone], [LINE_18])
        self.assertEqual(
            (match.vcf.pos, match.vcf.end, match.vcf.variant, len(match.vcf.pieces)),
            (25271073, 25331683, "1:25271073_loss_25331683", 2),
        )

    def test_made_up_both_copies_on_every_row_adds_nothing(self):
        (match,) = self.at(
            RHD_DELETION,
            loss(25271073, 25323028, "1/1:0"),
            loss(25323029, 25331683, "1/1:0"),
        )
        self.assertEqual((match.matched_by, match.vcf.sample_value), (LINE_11, "1/1:."))
        self.assertIsNone(match.written)
        self.assertEqual(len(match.alone), 1)

    def test_made_up_both_copies_on_the_other_row_adds_nothing(self):
        (match,) = self.at(
            RHD_DELETION, HG01990, loss(25323029, 25331683, "1/1:0")
        )
        self.assertEqual((match.matched_by, match.vcf.sample_value), (LINE_11, "0/1:."))
        self.assertIsNone(match.written)

    def test_made_up_the_shape_that_ends_after_exon_7_inside_the_full_shape(self):
        (match,) = self.at(RHD_DELETION, HG00096_AT_RHD, REST_AFTER_EXON_7)
        self.assertEqual((match.matched_by, match.vcf.sample_value), (LINE_11, "0/1:."))
        self.assertEqual([m.matched_by for m in match.alone], [LINE_19])

    def test_made_up_the_shape_that_ends_after_exon_7_inside_the_one_after_exon_9(self):
        (match,) = self.at(RHD_DELETION, HG00096_AT_RHD, EXONS_8_AND_9)
        self.assertEqual((match.matched_by, match.vcf.sample_value), (LINE_18, "0/1:."))
        self.assertEqual([m.matched_by for m in match.alone], [LINE_19])

    def test_made_up_the_run_carries_the_filter_of_every_row(self):
        (match,) = self.at(
            RHD_DELETION,
            loss(25271073, 25323028, "1/1:0"),
            loss(25323029, 25331683, filter_value="cnvLength"),
        )
        self.assertEqual(match.vcf.sample_value, "1/1:.")
        self.assertEqual(match.vcf.filter_value, "cnvLength")

    def test_made_up_phased_rows_with_a_copy_added_are_left_unphased(self):
        fmt = "GT:CN:PS"
        one_copy = self.at(
            RHD_DELETION,
            loss(25271073, 25323028, "0|1:1:77", fmt),
            loss(25323029, 25331683, "0|1:1:77", fmt),
        )[0]
        self.assertEqual(one_copy.vcf.sample_value, "0|1:77")
        added = self.at(
            RHD_DELETION,
            loss(25271073, 25323028, "1|1:0:77", fmt),
            loss(25323029, 25331683, "0|1:1:77", fmt),
        )[0]
        self.assertEqual(added.written.sample_value, "0|1:77")
        self.assertEqual(added.vcf.sample_value, "1/1:.")

    def test_made_up_the_run_is_taken_where_the_row_alone_is_the_closer(self):
        # Both start 100 bp into the shapes; the second row ends 50 bp short
        # of line 11. The row alone is then 200 bp from line 18 and the run
        # 250 bp from line 11.
        (match,) = self.at(
            RHD_DELETION,
            loss(25271173, 25323028, "1/1:0"),
            loss(25323029, 25331633),
        )
        self.assertEqual((match.matched_by, match.distance), (LINE_11, 250))
        self.assertEqual([(m.matched_by, m.distance) for m in match.alone], [(LINE_18, 200)])
        self.assertEqual(match.vcf.sample_value, "1/1:.")

    def test_made_up_three_rows_that_make_two_runs_are_the_longer_run(self):
        # The row alone (line 19), the first two rows (line 18) and all three
        # (line 11): the longest run is taken. A run inside a longer run has
        # its own tests (test_sv_run_inside_a_longer_run).
        (match,) = self.at(
            RHD_DELETION, HG00096_AT_RHD, EXONS_8_AND_9, loss(25323029, 25331683)
        )
        self.assertEqual((match.matched_by, len(match.vcf.pieces)), (LINE_11, 3))
        self.assertEqual([m.matched_by for m in match.alone], [LINE_19, LINE_18])


class TestTwoDefinitions(Read):
    """The row alone is the 110 kb deletion; the run is the 224 kb one."""

    def inside(self, *rows, left_out=()):
        best = self.best(*rows)
        return best, rows_alone_inside_runs(best, left_out)

    def test_hg01242_alone_is_left_as_it_is(self):
        best, found = self.inside(HG01242)
        self.assertEqual([(m.db.raw, m.matched_by) for m in best], [(GYPB_110_KB, LINE_13)])
        self.assertEqual(found, [])

    def test_hg02970_two_runs_and_no_row_alone_are_left_as_they_are(self):
        best, found = self.inside(*HG02970)
        self.assertEqual(
            sorted((m.db.raw, m.matched_by) for m in best),
            [(GYPB_110_KB, LINE_13), (GYPB_103_KB, LINE_14)],
        )
        self.assertEqual(found, [])
        self.assertEqual(runs_short_of_copies(best, []), [])

    def test_made_up_one_copy_on_every_row_is_the_run_alone(self):
        best, found = self.inside(BEFORE_IT, HG01242, AFTER_IT)
        self.assertEqual(
            sorted((m.db.raw, m.matched_by, len(m.vcf.pieces)) for m in best),
            [(GYPB_GYPE_224_KB, LINE_15, 3), (GYPB_110_KB, LINE_13, 0)],
        )
        (row,) = found
        self.assertEqual((row.match.db.raw, row.match.matched_by), (GYPB_110_KB, LINE_13))
        self.assertEqual([run.db.raw for run in row.runs], [GYPB_GYPE_224_KB])
        self.assertIsNone(row.left)

    def test_made_up_both_copies_on_the_row_alone_leave_it_one(self):
        best, found = self.inside(BEFORE_IT, gyp(143918160, 144022741, "1/1:0"), AFTER_IT)
        (row,) = found
        left = row.left
        self.assertEqual((left.db.raw, left.matched_by), (GYPB_110_KB, LINE_13))
        self.assertEqual(left.vcf.sample_value, "0/1:0")
        self.assertEqual(left.written.sample_value, "1/1:0")
        self.assertEqual(left.to_runs, 1)
        # With the row entered so, no reading asks for more than is lost.
        entered = [left if match is row.match else match for match in best]
        self.assertEqual(runs_short_of_copies(entered, []), [])

    def test_made_up_a_run_that_is_not_entered_takes_nothing(self):
        best, _ = self.inside(BEFORE_IT, HG01242, AFTER_IT)
        runs = [match for match in best if match.vcf.pieces]
        self.assertEqual(rows_alone_inside_runs(best, runs), [])

    def test_made_up_a_row_matched_by_its_exons_is_not_read_so(self):
        best, _ = self.inside(BEFORE_IT, HG01242, AFTER_IT)
        by_exons = [
            match
            if match.vcf.pieces
            else replace(match, form=None, exons=self.matcher._exons_of(match.db))
            for match in best
        ]
        self.assertEqual(rows_alone_inside_runs(by_exons), [])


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
    def matched_by(lines):
        return [
            line.split(" matched_by=")[1].split(" ")[0]
            for line in lines
            if line.startswith("Selected SV evidence")
        ]

    @staticmethod
    def starting(lines, start):
        return [line for line in lines if line.startswith(start)]

    def test_made_up_one_copy_on_both_rows_of_rhd_is_one_deletion(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, lines = self.run_rows(HG01990, REST_AFTER_EXON_9, flags=flags)
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                self.assertEqual(
                    self.starting(lines, "Selected SV evidence"),
                    [
                        "Selected SV evidence: sample=named_sample "
                        "database=1:25272547_DEL_59419 "
                        "source=1:25271073_loss_25331683 POS=25271073 "
                        "END=25331683 SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                        "matched_by=form(sv_forms.tsv:11) claim=D "
                        "also_alone=loss=1:25271073-25323028(GT=0/1,CN=1)"
                        "[form(sv_forms.tsv:18)] "
                        "rows=loss=1:25271073-25323028(GT=0/1,CN=1)"
                        "+loss=1:25323029-25331683(GT=0/1,CN=1)"
                    ],
                )
                self.assertEqual(self.starting(lines, "SV row matched to no definition"), [])

    def test_made_up_both_copies_on_the_row_alone_of_rhd_is_the_deletion_twice(self):
        genotypes, lines = self.run_rows(
            loss(25271073, 25323028, "1/1:0"), REST_AFTER_EXON_9
        )
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        (line,) = self.starting(lines, "Selected SV evidence")
        self.assertIn(
            " GT=1/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:11) claim=D "
            "also_alone=loss=1:25271073-25323028(GT=1/1,CN=0)[form(sv_forms.tsv:18)] "
            "GT_of_run=0/1 copies_added=1 rows=",
            line,
        )

    def test_hg01990_and_hg01107_read_as_before(self):
        genotypes, lines = self.run_rows(HG01990)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(self.matched_by(lines), [LINE_18])
        genotypes, lines = self.run_rows(*HG01107)
        self.assertEqual(self.matched_by(lines), [LINE_11])
        self.assertEqual([line for line in lines if "also_alone=" in line], [])

    def test_made_up_one_copy_on_every_row_at_gyp_is_the_longer_deletion(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, lines = self.run_rows(BEFORE_IT, HG01242, AFTER_IT, flags=flags)
                longer, _ = self.run_rows(gyp(143857904, 144082684), flags=flags)
                self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.05")
                self.assertEqual(genotypes["GYPB"], longer["GYPB"])
                self.assertEqual(self.matched_by(lines), [LINE_15])
                self.assertEqual(
                    self.starting(lines, "SV row matched alone not entered"),
                    [
                        "SV row matched alone not entered, a run of loss rows "
                        "that fits a recorded shape takes every copy it has "
                        "lost: sample=named_sample "
                        "database=4:143914828_del_110kb "
                        "loss=4:143918160-144022741(GT=0/1,CN=1) "
                        "matched_by=form(sv_forms.tsv:13) "
                        "run=4:143858891_del_224kb[form(sv_forms.tsv:15)]"
                    ],
                )
                self.assertEqual(self.starting(lines, "SV run of loss rows not entered"), [])
                self.assertEqual(self.starting(lines, "SV row matched to no definition"), [])

    def test_made_up_both_copies_on_the_row_alone_at_gyp_reads_as_both(self):
        genotypes, lines = self.run_rows(
            BEFORE_IT, gyp(143918160, 144022741, "1/1:0"), AFTER_IT
        )
        self.assertEqual(
            genotypes["GYPB"],
            "GYPB*05N.01/GYPB*05N.05,GYPB*04/GYPB*05N.01,GYPB*04/GYPB*05N.05",
        )
        self.assertEqual(self.matched_by(lines), [LINE_15, LINE_13])
        self.assertEqual(
            self.starting(lines, "Selected SV evidence")[1],
            "Selected SV evidence: sample=named_sample "
            "database=4:143914828_del_110kb source=4:143918160_cnv_104kb "
            "POS=143918160 END=144022741 SVLEN=-104581 GT=0/1 PS=. FILTER=PASS "
            "matched_by=form(sv_forms.tsv:13) claim=D GT_written=1/1 "
            "copies_to_run=1",
        )
        self.assertEqual(self.starting(lines, "SV row matched alone not entered"), [])

    def test_hg01242_and_hg02970_read_as_before(self):
        genotypes, lines = self.run_rows(HG01242)
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.01")
        self.assertEqual(self.matched_by(lines), [LINE_13])
        genotypes, lines = self.run_rows(*HG02970)
        self.assertEqual(sorted(self.matched_by(lines)), [LINE_13, LINE_14])
        self.assertEqual([line for line in lines if "GT_written=" in line], [])

    def test_made_up_a_run_left_out_gives_the_row_alone_its_copies_back(self):
        # A shape that is in no forms file, added for this test alone: a loss
        # from the start of the last row to 144,100,000, recorded for the
        # 103 kb deletion. The last row is then in two runs with one copy
        # lost, both are left out, and the row alone keeps both its copies.
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        forms = dict(load_forms(defs, "GRCh38"))
        (key,) = [k for k in forms if k[1] == GYPB_103_KB]
        forms[key] = (
            *forms[key],
            replace(
                forms[key][0], row_kind="LOSS", start_low=144022742,
                start_high=144022742, end_low=144100000, end_high=144100000,
                length_low=77258, length_high=77258, line=99,
            ),
        )
        with mock.patch("rbceq2.main.load_forms", return_value=forms):
            genotypes, lines = self.run_rows(
                BEFORE_IT,
                gyp(143918160, 144022741, "1/1:0"),
                AFTER_IT,
                gyp(144082685, 144100000),
            )
        self.assertEqual(genotypes["GYPB"], "GYPB*05N.01/GYPB*05N.01")
        self.assertEqual(self.matched_by(lines), [LINE_13])
        self.assertEqual(len(self.starting(lines, "SV run of loss rows not entered")), 2)
        self.assertEqual([line for line in lines if "GT_written=" in line], [])


if __name__ == "__main__":
    unittest.main()
