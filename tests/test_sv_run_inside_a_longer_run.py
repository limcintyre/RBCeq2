"""A run of loss rows whose rows are all rows of a longer run.

Loss rows from depth alone that follow one another can be asked for twice:
as a run that fits a recorded depth shape, and as part of a longer run that
fits a longer recorded shape. The forms file allows it in two places:

    the whole-gene RHD deletion: the shapes that end after coding exon 9
    (line 18) and after coding exon 7 (line 19) lie inside the full shape
    (line 11). The two runs name one definition.

    the glycophorins: the shape of the 110 kb deletion of GYPB (line 13)
    lies inside the shape of the 224 kb deletion of GYPB and GYPE (line 15).
    The two runs name two definitions.

The longer run takes its copies first, as it does from one row that fits a
shape alone: a row alone is a run of one row, and how a file cuts a loss into
rows does not change what it states. The copies the shorter run has lost
beyond those, counted as the fewest lost on any of its rows, are read as the
shorter run, unphased, and are added to the longer run's where both name one
definition.

Two runs that overlap, neither inside the other, are not read so. Where a
row they share has lost too few copies for both, both are left out: together
their rows state one loss that fits neither shape.

No file measured has one run inside another or a shared row short of copies,
so the rows that show them are made up and said to be. The other rows are
those of named samples in their short-read files (GRCh38), with INFO cut down
to the fields the reader uses and the row ids shortened. The table given to
the program holds structural rows alone; with no small variant written, a
copy of RHD that is not deleted is written ``RHD*10.00`` and a copy of GYPB
``GYPB*04``, and two definitions read unphased give every genotype they
allow.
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
MADE_UP_LINE = "form(sv_forms.tsv:99)"


def loss(pos, end, sample="0/1:1", fmt="GT:CN", filter_value="PASS", chrom="chr1"):
    return (
        chrom, pos, f"DEPTH.{pos}", "N", "<DEL>", "50", filter_value,
        f"SVLEN={pos - end};SVTYPE=CNV;END={end};SVCLAIM=D", fmt, sample,
    )


def gyp(pos, end, sample="0/1:1"):
    return loss(pos, end, sample, chrom="chr4")


def rhd_in_three(first="0/1:1", second="0/1:1", third="0/1:1", end=25331683, **more):
    """Made up: all of RHD in three rows, the first two ending after exon 7.

    No row fits a shape alone. The first two make a run over the shape of
    line 19, all three a run over the full shape of line 11.
    """
    return (
        loss(25271073, 25300000, first),
        loss(25300001, 25316538, second),
        loss(25316539, end, third, **more),
    )


# HG00096's row at RHD: exons 1 to 7 on one copy, the shape of line 19.
HG00096_AT_RHD = loss(25271073, 25316538)
# Made up: exons 8 and 9, to the end of line 18; exon 10, to the end of
# line 11.
EXONS_8_AND_9 = loss(25316539, 25323028)
EXON_10 = loss(25323029, 25331683)
# HG01107, and the same rows in three more files: all of RHD in three rows
# that make one run and no other.
HG01107 = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
)
# HG02970: three losses, the middle one on both copies. Two runs share the
# middle row (lines 13 and 14); neither lies inside the other.
HG02970 = (
    gyp(143918160, 143990039),
    gyp(143992550, 144022741, "1/1:0"),
    gyp(144028393, 144094798),
)
# Made up: HG02970's rows with one copy lost on the middle row.
HG02970_MIDDLE_ROW_ONE_COPY = (HG02970[0], gyp(143992550, 144022741), HG02970[2])
# Made up: the stretches either side of HG02970's first two rows, out to the
# edges of line 15.
BEFORE_THEM = gyp(143857904, 143918159)
AFTER_THEM = gyp(144022742, 144082684)


def gyp_in_four(second="0/1:1", third="0/1:1"):
    """Made up: the 224 kb shape in four rows, the middle two the 110 kb shape.

    The middle two are HG02970's first two rows, which make a run over the
    shape of line 13; all four make a run over the shape of line 15.
    """
    return (
        BEFORE_THEM,
        gyp(143918160, 143990039, second),
        gyp(143992550, 144022741, third),
        AFTER_THEM,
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


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Read(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.forms = load_forms(cls.defs, "GRCh38")
        cls.exons = load_coding_exons("GRCh38")
        cls.matcher = SvMatcher(forms=cls.forms, exons=cls.exons)

    def best(self, *rows, matcher=None):
        matcher = matcher or self.matcher
        return select_best_per_vcf(matcher.match(self.defs, events(*rows)))

    def at(self, token, *rows):
        return [match for match in self.best(*rows) if match.db.raw == token]

    @staticmethod
    def of(matches, token):
        (match,) = [match for match in matches if match.db.raw == token]
        return match


class TestOneDefinition(Read):
    """Both runs are the whole-gene RHD deletion."""

    def test_hg01107_one_run_and_no_other_is_left_as_it_is(self):
        (match,) = self.at(RHD_DELETION, *HG01107)
        self.assertEqual((match.matched_by, len(match.vcf.pieces)), (LINE_11, 3))
        self.assertEqual((match.alone, match.written), ((), None))

    def test_made_up_one_copy_on_every_row_is_the_longer_run_once(self):
        # Refused before: both runs fit their shapes exactly.
        (match,) = self.at(RHD_DELETION, *rhd_in_three())
        self.assertEqual((match.matched_by, len(match.vcf.pieces)), (LINE_11, 3))
        self.assertEqual(
            [(m.matched_by, len(m.vcf.pieces)) for m in match.alone], [(LINE_19, 2)]
        )
        self.assertEqual((match.vcf.sample_value, match.written), ("0/1:.", None))

    def test_made_up_the_longer_run_is_taken_where_the_shorter_is_the_closer(self):
        # The last row ends 100 bp short of line 11. The shorter run was
        # entered before, being the closer, and the last row read as nothing.
        (match,) = self.at(RHD_DELETION, *rhd_in_three(end=25331583))
        self.assertEqual((match.matched_by, match.distance), (LINE_11, 100))
        self.assertEqual([(m.matched_by, m.distance) for m in match.alone], [(LINE_19, 0)])

    def test_made_up_both_copies_on_the_shorter_run_add_a_copy_to_the_longer(self):
        (match,) = self.at(RHD_DELETION, *rhd_in_three("1/1:0", "1/1:0"))
        self.assertEqual(match.matched_by, LINE_11)
        self.assertEqual(match.vcf.sample_value, "1/1:.")
        self.assertEqual(match.written.sample_value, "0/1:.")

    def test_made_up_both_copies_on_one_row_of_the_shorter_run_add_nothing(self):
        # A run is read with the fewest copies lost on any of its rows, so
        # the shorter run has lost one copy and the longer one takes it.
        for first, second in (("1/1:0", "0/1:1"), ("0/1:1", "1/1:0")):
            with self.subTest(first=first, second=second):
                (match,) = self.at(RHD_DELETION, *rhd_in_three(first, second))
                self.assertEqual((match.vcf.sample_value, match.written), ("0/1:.", None))
                self.assertEqual([m.matched_by for m in match.alone], [LINE_19])

    def test_made_up_both_copies_on_every_row_add_nothing(self):
        (match,) = self.at(RHD_DELETION, *rhd_in_three("1/1:0", "1/1:0", "1/1:0"))
        self.assertEqual((match.vcf.sample_value, match.written), ("1/1:.", None))

    def test_made_up_the_longer_run_carries_the_filter_of_the_row_beside(self):
        (match,) = self.at(RHD_DELETION, *rhd_in_three(filter_value="cnvLength"))
        self.assertEqual(match.matched_by, LINE_11)
        self.assertEqual(match.vcf.filter_value, "cnvLength")

    def test_made_up_a_row_alone_inside_a_run_inside_a_run_is_one_deletion(self):
        # The row alone (line 19), the first two rows (line 18) and all three
        # (line 11). Refused before.
        (match,) = self.at(RHD_DELETION, HG00096_AT_RHD, EXONS_8_AND_9, EXON_10)
        self.assertEqual((match.matched_by, len(match.vcf.pieces)), (LINE_11, 3))
        self.assertEqual(
            [(m.matched_by, len(m.vcf.pieces)) for m in match.alone],
            [(LINE_19, 0), (LINE_18, 2)],
        )
        self.assertEqual((match.vcf.sample_value, match.written), ("0/1:.", None))

    def test_made_up_the_copies_added_are_those_of_the_innermost(self):
        # Both copies on the row alone, one on each row beside it: the longer
        # runs take one and the row alone has one left, added once.
        (match,) = self.at(
            RHD_DELETION, loss(25271073, 25316538, "1/1:0"), EXONS_8_AND_9, EXON_10
        )
        self.assertEqual(match.matched_by, LINE_11)
        self.assertEqual(match.vcf.sample_value, "1/1:.")
        self.assertEqual(match.written.sample_value, "0/1:.")


class TestTwoDefinitions(Read):
    """The shorter run is the 110 kb deletion, the longer the 224 kb deletion."""

    def inside(self, *rows, left_out=()):
        best = self.best(*rows)
        return best, rows_alone_inside_runs(best, left_out)

    def test_hg02970_runs_that_overlap_are_not_read_so(self):
        best, found = self.inside(*HG02970)
        self.assertEqual(sorted(m.matched_by for m in best), [LINE_13, LINE_14])
        self.assertEqual(found, [])
        self.assertEqual(runs_short_of_copies(best, []), [])

    def test_made_up_runs_that_overlap_with_one_copy_on_the_shared_row(self):
        best, found = self.inside(*HG02970_MIDDLE_ROW_ONE_COPY)
        self.assertEqual(found, [])
        self.assertEqual(
            sorted(m.matched_by for m in runs_short_of_copies(best, [])),
            [LINE_13, LINE_14],
        )

    def test_made_up_one_copy_on_every_row_is_the_longer_run_alone(self):
        best, (found,) = self.inside(*gyp_in_four())
        self.assertEqual(
            (found.match.db.raw, found.match.matched_by, len(found.match.vcf.pieces)),
            (GYPB_110_KB, LINE_13, 2),
        )
        self.assertEqual([run.db.raw for run in found.runs], [GYPB_GYPE_224_KB])
        self.assertIsNone(found.left)

    def test_made_up_both_copies_on_the_shorter_run_leave_it_one(self):
        best, (found,) = self.inside(*gyp_in_four("1/1:0", "1/1:0"))
        self.assertEqual(found.left.vcf.sample_value, "0/1:.")
        self.assertEqual(found.left.written.sample_value, "1/1:.")
        self.assertEqual(found.left.to_runs, 1)
        entered = [found.left if match is found.match else match for match in best]
        self.assertEqual(runs_short_of_copies(entered, []), [])

    def test_made_up_both_copies_on_one_row_of_the_shorter_run_leave_it_none(self):
        for second, third in (("1/1:0", "0/1:1"), ("0/1:1", "1/1:0")):
            with self.subTest(second=second, third=third):
                _, (found,) = self.inside(*gyp_in_four(second, third))
                self.assertEqual(found.match.db.raw, GYPB_110_KB)
                self.assertIsNone(found.left)

    def test_made_up_a_longer_run_that_is_not_entered_takes_nothing(self):
        best = self.best(*gyp_in_four())
        longer = self.of(best, GYPB_GYPE_224_KB)
        self.assertEqual(rows_alone_inside_runs(best, [longer]), [])

    def test_made_up_the_longest_run_is_worked_out_first(self):
        # A shape that is in no forms file, added for this test alone: a loss
        # from 143,900,000 to 144,050,000, recorded for the 103 kb deletion.
        # HG01242's row (the shape of line 13) then lies inside a run over
        # that shape, which lies inside a run over the shape of line 15. One
        # copy is lost on every row but HG01242's, which has lost both. The
        # longest run takes one copy from every row; the run inside it has
        # none left and takes nothing; the row alone keeps one.
        matcher = SvMatcher(
            forms=with_a_made_up_shape(self.forms, GYPB_103_KB, 143900000, 144050000),
            exons=self.exons,
        )
        best = self.best(
            gyp(143857904, 143899999),
            gyp(143900000, 143918159),
            gyp(143918160, 144022741, "1/1:0"),
            gyp(144022742, 144050000),
            gyp(144050001, 144082684),
            matcher=matcher,
        )
        found = {f.match.matched_by: f for f in rows_alone_inside_runs(best)}
        self.assertEqual(sorted(found), [LINE_13, MADE_UP_LINE])
        self.assertIsNone(found[MADE_UP_LINE].left)
        self.assertEqual(found[LINE_13].left.vcf.sample_value, "0/1:0")
        self.assertEqual(found[LINE_13].left.to_runs, 1)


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

    def test_made_up_one_copy_on_every_row_of_rhd_is_one_deletion(self):
        for flags in ((), ("--no_filter",)):
            with self.subTest(flags=flags):
                genotypes, lines = self.run_rows(*rhd_in_three(), flags=flags)
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                self.assertEqual(
                    self.starting(lines, "Selected SV evidence"),
                    [
                        "Selected SV evidence: sample=named_sample "
                        "database=1:25272547_DEL_59419 "
                        "source=1:25271073_loss_25331683 POS=25271073 END=25331683 "
                        "SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                        "matched_by=form(sv_forms.tsv:11) claim=D "
                        "also_alone=run(loss=1:25271073-25300000(GT=0/1,CN=1)"
                        "+loss=1:25300001-25316538(GT=0/1,CN=1))"
                        "[form(sv_forms.tsv:19)] "
                        "rows=loss=1:25271073-25300000(GT=0/1,CN=1)"
                        "+loss=1:25300001-25316538(GT=0/1,CN=1)"
                        "+loss=1:25316539-25331683(GT=0/1,CN=1)"
                    ],
                )
                self.assertEqual(self.starting(lines, "SV row matched to no"), [])

    def test_made_up_both_copies_on_the_shorter_run_of_rhd_is_the_deletion_twice(self):
        genotypes, lines = self.run_rows(*rhd_in_three("1/1:0", "1/1:0"))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")
        (line,) = self.starting(lines, "Selected SV evidence")
        self.assertIn(" GT=1/1 PS=. ", line)
        self.assertIn("[form(sv_forms.tsv:19)] GT_of_run=0/1 copies_added=1 rows=", line)

    def test_made_up_a_row_alone_inside_a_run_inside_a_run_at_rhd(self):
        genotypes, lines = self.run_rows(HG00096_AT_RHD, EXONS_8_AND_9, EXON_10)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        (line,) = self.starting(lines, "Selected SV evidence")
        self.assertIn(
            " also_alone=loss=1:25271073-25316538(GT=0/1,CN=1)[form(sv_forms.tsv:19)]"
            "+run(loss=1:25271073-25316538(GT=0/1,CN=1)"
            "+loss=1:25316539-25323028(GT=0/1,CN=1))[form(sv_forms.tsv:18)] rows=",
            line,
        )

    def test_made_up_a_failing_row_beside_the_shorter_run_of_rhd(self):
        # The longer run carries the FILTER of every row, so the deletion is
        # left out by default and entered where FILTER is not looked at.
        rows = rhd_in_three(filter_value="cnvQual")
        genotypes, _ = self.run_rows(*rows)
        self.assertEqual(genotypes["RHD"], "RHD*10.00/RHD*10.00")
        genotypes, _ = self.run_rows(*rows, flags=("--no_filter",))
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_made_up_one_copy_on_every_row_at_gyp_is_the_longer_deletion(self):
        genotypes, lines = self.run_rows(*gyp_in_four())
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*05N.05")
        self.assertEqual(self.matched_by(lines), [LINE_15])
        self.assertEqual(
            self.starting(lines, "SV run of loss rows not entered"),
            [
                "SV run of loss rows not entered, a longer run of loss rows that "
                "fits a recorded shape takes every copy it has lost: "
                "sample=named_sample database=4:143914828_del_110kb "
                "rows=loss=4:143918160-143990039(GT=0/1,CN=1)"
                "+loss=4:143992550-144022741(GT=0/1,CN=1) "
                "matched_by=form(sv_forms.tsv:13) "
                "run=4:143858891_del_224kb[form(sv_forms.tsv:15)]"
            ],
        )
        # The same cell as the 224 kb shape written as one row.
        alone, _ = self.run_rows(gyp(143857904, 144082684))
        self.assertEqual(alone["GYPB"], genotypes["GYPB"])

    def test_made_up_both_copies_on_the_shorter_run_at_gyp_reads_as_both(self):
        genotypes, lines = self.run_rows(*gyp_in_four("1/1:0", "1/1:0"))
        self.assertEqual(
            genotypes["GYPB"],
            "GYPB*05N.01/GYPB*05N.05,GYPB*04/GYPB*05N.01,GYPB*04/GYPB*05N.05",
        )
        self.assertEqual(sorted(self.matched_by(lines)), [LINE_13, LINE_15])
        (shorter,) = [
            line
            for line in self.starting(lines, "Selected SV evidence")
            if LINE_13 in line
        ]
        self.assertIn(" GT=0/1 PS=. ", shorter)
        self.assertIn(
            " claim=D GT_written=1/1 copies_to_run=1 "
            "rows=loss=4:143918160-143990039(GT=1/1,CN=0)"
            "+loss=4:143992550-144022741(GT=1/1,CN=0)",
            shorter,
        )
        self.assertEqual(self.starting(lines, "SV run of loss rows not entered"), [])

    def test_hg02970_reads_as_before(self):
        genotypes, lines = self.run_rows(*HG02970)
        self.assertEqual(
            genotypes["GYPB"],
            "GYPB*05N.01/GYPB*05N.02,GYPB*04/GYPB*05N.01,GYPB*04/GYPB*05N.02",
        )
        self.assertEqual(sorted(self.matched_by(lines)), [LINE_13, LINE_14])
        self.assertEqual([line for line in lines if "GT_written=" in line], [])

    def test_made_up_runs_that_overlap_short_of_copies_are_both_left_out(self):
        genotypes, lines = self.run_rows(*HG02970_MIDDLE_ROW_ONE_COPY)
        self.assertEqual(genotypes["GYPB"], "GYPB*04/GYPB*04")
        self.assertEqual(self.matched_by(lines), [])
        self.assertEqual(
            self.starting(lines, "SV run of loss rows not entered"),
            [
                "SV run of loss rows not entered, a row has fewer copies lost than "
                "is asked of it: sample=named_sample "
                "database=4:143914828_del_110kb "
                "rows=loss=4:143918160-143990039(GT=0/1,CN=1)"
                "+loss=4:143992550-144022741(GT=0/1,CN=1) "
                "matched_by=form(sv_forms.tsv:13)",
                "SV run of loss rows not entered, a row has fewer copies lost than "
                "is asked of it: sample=named_sample "
                "database=4:143991719_del_103kb "
                "rows=loss=4:143992550-144022741(GT=0/1,CN=1)"
                "+loss=4:144028393-144094798(GT=0/1,CN=1) "
                "matched_by=form(sv_forms.tsv:14)",
            ],
        )

    def test_made_up_a_longer_run_left_out_gives_the_shorter_its_copies_back(self):
        # A shape that is in no forms file, added for this test alone: a loss
        # from the start of the last row but one to 144,100,000, recorded for
        # the 103 kb deletion. That row is then in two runs with one copy
        # lost, both are left out, and the shorter run keeps both its copies.
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        forms = with_a_made_up_shape(
            load_forms(defs, "GRCh38"), GYPB_103_KB, 144022742, 144100000
        )
        with mock.patch("rbceq2.main.load_forms", return_value=forms):
            genotypes, lines = self.run_rows(
                *gyp_in_four("1/1:0", "1/1:0"), gyp(144082685, 144100000)
            )
        self.assertEqual(genotypes["GYPB"], "GYPB*05N.01/GYPB*05N.01")
        self.assertEqual(self.matched_by(lines), [LINE_13])
        self.assertEqual(len(self.starting(lines, "SV run of loss rows not entered")), 2)
        self.assertEqual([line for line in lines if "GT_written=" in line], [])


if __name__ == "__main__":
    unittest.main()
