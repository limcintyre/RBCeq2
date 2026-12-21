"""A depth-alone row at a definition the database spells out base for base.

A row that states a loss from depth alone cannot state bases. It is matched by
its coding exons to a deletion of 30 bp or more that has no line in the forms
file, whether the database writes that deletion as a size or as bases: the row
holds exactly the coding exons the definition holds, and its length is within
0.2 x the definition's size. A typed row is still matched to such a definition
from its position and length alone.

Some of those definitions hold the same coding exons at nearly the same size.
The row is kept for the nearest in length, at the same difference the first by
allele name, and the debug record names the others after ``also_fits=``.

No file measured holds a depth-alone row at any of these definitions, so the
depth-alone rows here are made up. The typed rows of HG01257 and HG02585 are
those of their short-read files (GRCh38), with INFO cut down to the fields the
reader uses and the row ids shortened.
"""

import unittest

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    EXACT_BELOW_BP,
    SvMatcher,
    SvReader,
    describe_exons,
    load_coding_exons,
    load_db_defs,
    load_forms,
    select_best_per_vcf,
    written_as_a_size,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
SELECTED = "Selected SV evidence: sample=named_sample "
NAMES_A_ROW = "SV row matched to no definition: sample=named_sample "
AGREES = "SV depth row agrees with the row entered: sample=named_sample "


def loss(chrom, pos, end, sample="0/1:1"):
    """A loss stated from depth alone."""
    return (
        chrom, pos, f"LOSS.{pos}", "N", "<DEL>", "50", "PASS",
        f"SVLEN={pos - end};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


def gain(chrom, pos, end, sample="./1:3"):
    """A gain stated from depth alone."""
    return (
        chrom, pos, f"GAIN.{pos}", "N", "<DUP>", "50", "PASS",
        f"SVLEN={end - pos};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


def typed(chrom, pos, end, claim="", sample="0/1"):
    """A deletion row with breakpoints."""
    claimed = f";SVCLAIM={claim}" if claim else ""
    return (
        chrom, pos, f"DEL.{pos}", "N", "<DEL>", "150", "PASS",
        f"SVLEN={pos - end};SVTYPE=DEL;END={end}{claimed}", "GT", sample,
    )


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


# The rows of two carriers in their short-read files.
HG01257_GE = typed("chr2", 126690214, 126693845, claim="DJ")  # GE*01.-02.01
HG02585_ABCG2 = typed("chr4", 88131047, 88132828, claim="J")  # ABCG2*01N.27

# The definitions that hold the same coding exons at sizes one row fits alike.
GYPC_EXON_2 = ("GE*01.-02.01", "GE*01.-02.02", "GE*01.-02.03", "GE*01.-02.04")
GYPC_EXON_3 = ("GE*01.-03.01", "GE*01.-03.02", "GE*01.-03.03")
EMP3_EXONS_1_TO_4 = ("MAM*01N.04", "MAM*01N.05")

# Made up. GYPC coding exon 2 is 126,690,255 to 126,690,311 and exon 3 starts
# at 126,693,864: each of these rows holds exon 2 and no other.
EXON_2_OF_3600 = loss("chr2", 126688700, 126692300)
EXON_2_OF_3611 = loss("chr2", 126688700, 126692311)
EXON_2_OF_6000 = loss("chr2", 126687500, 126693500)
# Made up. Exon 3 alone: exon 2 ends at 126,690,311, exon 4 starts at 126,695,946.
EXON_3_OF_3650 = loss("chr2", 126691300, 126694950)
# Made up. EMP3 coding exons 1 to 4, 48,326,845 to 48,330,470.
EMP3_OF_8500 = loss("chr19", 48323300, 48331800)


class Matched(unittest.TestCase):
    """Rows through the matcher, with the shipped database, forms and exons."""

    BUILD = "GRCh38"

    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col=cls.BUILD)
        cls.exons = load_coding_exons(cls.BUILD)
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, cls.BUILD), exons=cls.exons
        )
        cls.alleles_of = {}
        for definition in cls.defs:
            cls.alleles_of.setdefault(definition.raw, set()).add(definition.id)

    def kept(self, *rows):
        """Each row's match: the alleles of its definition, how, and the others."""
        selected = select_best_per_vcf(self.matcher.match(self.defs, events(*rows)))
        return [
            (
                match.vcf.id,
                tuple(sorted(self.alleles_of[match.db.raw])),
                match.matched_by,
                match.alike,
            )
            for match in selected
        ]

    def spelled_out(self, kinds=("DEL",), at_least=EXACT_BELOW_BP, below=None):
        """One definition per token written as bases, of the kinds and sizes asked."""
        found = {}
        for definition in self.defs:
            if written_as_a_size(definition.raw) or definition.svtype not in kinds:
                continue
            if definition.length < at_least:
                continue
            if below is not None and definition.length >= below:
                continue
            found.setdefault((definition.chrom, definition.raw), definition)
        return list(found.values())


class TestEveryDeletionSpelledOut(Matched):
    """A made-up loss over each definition's own stretch, on both builds."""

    GROUPS = (GYPC_EXON_2, GYPC_EXON_3, EMP3_EXONS_1_TO_4)

    def check_build(self):
        definitions = self.spelled_out()
        self.assertEqual(len(definitions), 31)
        for definition in definitions:
            alleles = tuple(sorted(self.alleles_of[definition.raw]))
            with self.subTest(alleles=alleles):
                self.assertFalse(self.matcher.forms.get((definition.chrom, definition.raw)))
                held = self.exons.touched(
                    definition.chrom, definition.pos + 1, definition.pos + definition.length
                )
                self.assertTrue(held, "the definition holds no coding exon")
                row = loss(
                    f"chr{definition.chrom}",
                    definition.pos,
                    definition.pos + definition.length,
                )
                group = next((g for g in self.GROUPS if alleles[0] in g), None)
                others = tuple(a for a in group if a not in alleles) if group else ()
                self.assertEqual(
                    self.kept(row),
                    [(row[2], alleles, f"best_guess_exons({describe_exons(held)})", others)],
                )

    def test_each_is_matched_by_its_coding_exons(self):
        self.check_build()

    def test_the_groups_are_the_only_ones_a_row_fits_alike(self):
        named = 0
        for definition in self.spelled_out():
            row = loss(
                f"chr{definition.chrom}", definition.pos, definition.pos + definition.length
            )
            ((_, _, _, others),) = self.kept(row)
            named += bool(others)
        self.assertEqual(named, sum(len(group) for group in self.GROUPS))


class TestEveryDeletionSpelledOutGRCh37(TestEveryDeletionSpelledOut):
    BUILD = "GRCh37"


class TestWhatIsAsked(Matched):
    def test_the_same_stretch_as_a_typed_row_is_matched_to_nothing(self):
        # Made up: 383 bp and more from the start of each of the four
        # definitions that hold GYPC exon 2. A typed row is compared with a
        # definition's position; a depth-alone row is not.
        self.assertEqual(self.kept(typed("chr2", 126689000, 126692600)), [])
        ((_, alleles, matched_by, _),) = self.kept(loss("chr2", 126689000, 126692600))
        self.assertIn(alleles[0], GYPC_EXON_2)
        self.assertEqual(matched_by, "best_guess_exons(GYPC:2)")

    def test_the_length_must_be_within_a_fifth_of_the_definitions_size(self):
        # ABCG2*01N.27 is 1,781 bp and holds ABCG2 coding exons 2 to 4
        # (88,131,061 to 88,132,635): 356 bp either way fits, 357 does not.
        for length, fits in ((1425, True), (1424, False), (2137, True), (2138, False)):
            with self.subTest(length=length):
                start = 88131200 if length < 1781 else 88130900
                found = self.kept(loss("chr4", start, start + length))
                self.assertEqual(
                    [(alleles, matched_by) for _, alleles, matched_by, _ in found],
                    [(("ABCG2*01N.27",), "best_guess_exons(ABCG2:2-4)")] if fits else [],
                )

    def test_a_loss_of_gypc_exon_2_twice_the_size_is_matched_to_nothing(self):
        self.assertEqual(self.kept(EXON_2_OF_6000), [])

    def test_the_row_must_hold_exactly_the_definitions_exons(self):
        # Made up: 3,600 bp that hold GYPC exons 2 and 3.
        self.assertEqual(self.kept(loss("chr2", 126690300, 126693900)), [])

    def test_a_gain_is_not_matched_to_a_deletion(self):
        self.assertEqual(self.kept(gain("chr2", 126688700, 126692300)), [])

    def test_a_deletion_under_30_bp_is_not_matched_by_exons(self):
        # A definition under 30 bp is matched exactly, by any row.
        small = self.spelled_out(at_least=1, below=EXACT_BELOW_BP)
        self.assertTrue(small)
        for definition in small:
            with self.subTest(alleles=sorted(self.alleles_of[definition.raw])):
                row = loss(
                    f"chr{definition.chrom}", definition.pos, definition.pos + definition.length
                )
                self.assertNotIn(
                    definition.raw,
                    [m.db.raw for m in self.matcher.match(self.defs, events(row))],
                )

    def test_an_insertion_spelled_out_is_not_matched_by_exons(self):
        inserted = self.spelled_out(kinds=("INS",))
        self.assertEqual(len(inserted), 7)
        for definition in inserted:
            with self.subTest(alleles=sorted(self.alleles_of[definition.raw])):
                row = gain(
                    f"chr{definition.chrom}", definition.pos, definition.pos + definition.length
                )
                self.assertNotIn(
                    definition.raw,
                    [m.db.raw for m in self.matcher.match(self.defs, events(row))],
                )


class TestSeveralDefinitionsAlike(Matched):
    def test_gypc_exon_2_of_3600_bp_is_kept_for_the_nearest_in_length(self):
        # The four are 3,609, 3,610, 3,612 and 3,607 bp: the last is nearest.
        self.assertEqual(
            self.kept(EXON_2_OF_3600),
            [(EXON_2_OF_3600[2], ("GE*01.-02.04",), "best_guess_exons(GYPC:2)",
              ("GE*01.-02.01", "GE*01.-02.02", "GE*01.-02.03"))],
        )

    def test_eleven_bp_more_names_another_of_the_four(self):
        # 3,611 bp is 1 bp from GE*01.-02.02 and from GE*01.-02.03: the first
        # by allele name is kept.
        self.assertEqual(
            self.kept(EXON_2_OF_3611),
            [(EXON_2_OF_3611[2], ("GE*01.-02.02",), "best_guess_exons(GYPC:2)",
              ("GE*01.-02.01", "GE*01.-02.03", "GE*01.-02.04"))],
        )

    def test_gypc_exon_3(self):
        self.assertEqual(
            self.kept(EXON_3_OF_3650),
            [(EXON_3_OF_3650[2], ("GE*01.-03.03",), "best_guess_exons(GYPC:3)",
              ("GE*01.-03.01", "GE*01.-03.02"))],
        )

    def test_emp3_exons_1_to_4(self):
        self.assertEqual(
            self.kept(EMP3_OF_8500),
            [(EMP3_OF_8500[2], ("MAM*01N.04",), "best_guess_exons(EMP3:1-4)",
              ("MAM*01N.05",))],
        )

    def test_three_definitions_hold_xk_exon_1_and_no_row_fits_two(self):
        # 3,463, 391 and 245 bp: no length is within a fifth of two of them.
        for allele in ("XK*N.02", "XK*N.03", "XK*N.06"):
            with self.subTest(allele=allele):
                (definition,) = [
                    d for d in self.spelled_out() if allele in self.alleles_of[d.raw]
                ]
                row = loss("chrX", definition.pos, definition.pos + definition.length)
                self.assertEqual(
                    self.kept(row), [(row[2], (allele,), "best_guess_exons(XK:1)", ())]
                )

    def test_hg01257_its_own_row_is_matched_from_the_token(self):
        self.assertEqual(
            self.kept(HG01257_GE), [(HG01257_GE[2], ("GE*01.-02.01",), "token", ())]
        )

    def test_made_up_hg01257s_row_as_depth_alone_names_another_of_the_four(self):
        # Its 3,631 bp are nearest GE*01.-02.03 (3,612 bp). From depth alone
        # the row supports the four together, not the one its breakpoints name.
        row = (*HG01257_GE[:7], "SVLEN=-3631;SVTYPE=CNV;END=126693845;SVCLAIM=D",
               "GT:CN", "0/1:1")
        self.assertEqual(
            self.kept(row),
            [(row[2], ("GE*01.-02.03",), "best_guess_exons(GYPC:2)",
              ("GE*01.-02.01", "GE*01.-02.02", "GE*01.-02.04"))],
        )


class TestATypedRowBesideIt(Matched):
    def test_made_up_a_depth_row_of_hg01257s_deletion_is_not_entered_twice(self):
        # The depth row agrees with the typed row for GE*01.-02.01 and is its
        # event. It is not also kept for another of the four by its exons.
        depth = loss("chr2", 126690230, 126693800)
        self.assertEqual(
            self.kept(HG01257_GE, depth),
            [(HG01257_GE[2], ("GE*01.-02.01",), "token", ())],
        )
        (match,) = select_best_per_vcf(
            self.matcher.match(self.defs, events(HG01257_GE, depth))
        )
        self.assertEqual([row.id for row in match.agreeing], [depth[2]])

    def test_made_up_a_depth_row_of_hg02585s_deletion_agrees_with_it(self):
        depth = loss("chr4", 88130900, 88132900)
        (match,) = select_best_per_vcf(
            self.matcher.match(self.defs, events(HG02585_ABCG2, depth))
        )
        self.assertEqual((match.vcf.id, match.matched_by), (HG02585_ABCG2[2], "token"))
        self.assertEqual([row.id for row in match.agreeing], [depth[2]])

    def test_made_up_a_depth_row_of_another_exon_is_still_entered(self):
        # HG01257's typed row, and a loss of GYPC exon 3 that it does not hold.
        # The typed row also meets the criteria of GE*01.-03.03 from its
        # token (237 bp and 19 bp away) though it is kept for GE*01.-02.01,
        # and a definition with a typed row is compared with typed rows
        # only. So the loss is kept for another of the three, where alone it
        # is kept for GE*01.-03.03 (TestSeveralDefinitionsAlike).
        self.assertEqual(
            [(alleles, matched_by, others) for _, alleles, matched_by, others in
             self.kept(HG01257_GE, EXON_3_OF_3650)],
            [(("GE*01.-02.01",), "token", ()),
             (("GE*01.-03.02",), "best_guess_exons(GYPC:3)", ("GE*01.-03.01",))],
        )


class ThroughTheProgram(unittest.TestCase):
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
                args=parse_args(["--reference_genome", "GRCh38", *flags]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, alphanumeric, _, _ = result
        written = [str(line).strip() for line in lines]
        return genotypes, alphanumeric, written

    @staticmethod
    def after(lines, start):
        """The lines that begin as given, from ``matched_by=`` or whole."""
        return [
            line.split(" matched_by=")[1] if " matched_by=" in line
            else line.removeprefix(start)
            for line in lines
            if line.startswith(start)
        ]


class TestCells(ThroughTheProgram):
    def test_made_up_one_copy_of_gypc_exon_2_lost(self):
        genotypes, phenotypes, lines = self.run_rows(EXON_2_OF_3600)
        self.assertEqual(
            self.after(lines, SELECTED),
            ["best_guess_exons(GYPC:2) "
             "also_fits=GE*01.-02.01,GE*01.-02.02,GE*01.-02.03 claim=D"],
        )
        self.assertEqual(genotypes["GE"], "GE*01/GE*01.-02.04")
        self.assertEqual(phenotypes["GE"], "Ge2+,Ge3+,Ge4+")

    def test_made_up_both_copies_of_gypc_exon_2_lost(self):
        row = loss("chr2", 126688700, 126692300, "1/1:0")
        genotypes, phenotypes, _ = self.run_rows(row)
        self.assertEqual(genotypes["GE"], "GE*01.-02.04/GE*01.-02.04")
        self.assertEqual(phenotypes["GE"], "Ge2-,Ge3+,Ge4+")

    def test_made_up_eleven_bp_more_change_the_allele_and_not_the_phenotype(self):
        row = loss("chr2", 126688700, 126692311, "1/1:0")
        genotypes, phenotypes, _ = self.run_rows(row)
        self.assertEqual(genotypes["GE"], "GE*01.-02.02/GE*01.-02.02")
        self.assertEqual(phenotypes["GE"], "Ge2-,Ge3+,Ge4+")

    def test_made_up_a_loss_twice_the_size_gets_its_line_and_no_cell_moves(self):
        genotypes, _, lines = self.run_rows(EXON_2_OF_6000)
        self.assertEqual(self.after(lines, SELECTED), [])
        self.assertEqual(
            self.after(lines, NAMES_A_ROW),
            ["loss=2:126687500-126693500(GYPC:2,GT=0/1,CN=1) SVLEN=-6000 "
             "FILTER=PASS claim=D"],
        )
        self.assertEqual(genotypes["GE"], "GE*01/GE*01")

    def test_made_up_one_definition_alone_names_no_other(self):
        genotypes, _, lines = self.run_rows(loss("chr4", 88130900, 88132900))
        self.assertEqual(
            self.after(lines, SELECTED), ["best_guess_exons(ABCG2:2-4) claim=D"]
        )
        self.assertEqual(genotypes["ABCG2"], "ABCG2*01/ABCG2*01N.27")

    def test_hg01257_and_a_made_up_depth_row_of_its_deletion(self):
        depth = loss("chr2", 126690230, 126693800)
        alone, _, _ = self.run_rows(HG01257_GE)
        genotypes, _, lines = self.run_rows(HG01257_GE, depth)
        self.assertEqual(alone["GE"], "GE*01/GE*01.-02.01")
        self.assertEqual(genotypes["GE"], "GE*01/GE*01.-02.01")
        self.assertEqual(self.after(lines, SELECTED), ["token claim=DJ"])
        self.assertEqual(len(self.after(lines, AGREES)), 1)

    def test_the_same_with_no_filter(self):
        genotypes, _, lines = self.run_rows(EXON_2_OF_3600, flags=("--no_filter",))
        self.assertEqual(len(self.after(lines, SELECTED)), 1)
        self.assertEqual(genotypes["GE"], "GE*01/GE*01.-02.04")


if __name__ == "__main__":
    unittest.main()
