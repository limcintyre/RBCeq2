"""A depth-alone row matched to a single definition by its coding exons.

A row that states a loss or a gain from depth alone has no breakpoints: its
edges are where the depth changes. Where a definition has been observed, the
shape such a row has for it is recorded in the forms file. Where it has not,
the row is matched by the coding exons it holds, as a typed row is: a loss to
a deletion, a gain to a duplication, the definition written as a size, the
same exons exactly, and the row's length within 0.2 x the definition's size.
Its position is not compared with the token's.

A token that belongs to a pair is not matched this way: half of a pair is not
entered from a depth row alone.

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
    pair_defs,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import BeyondLogicError, sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
XG_01N_03 = "2776608_del_114kb"  # XG exons 4 to 10 and GYG2 exons 1 to 10
ABO_O_16 = "133252413_del_6kb"  # ABO exons 5 to 7
GYP_401_02 = "143999961_dup_119kb"  # GYPB exons 1 and 2, GYPA exons 4 to 7
RHD_DELETION = "25272547_DEL_59419"  # RHD exons 1 to 10
RHD_01N_02_DELETION = "25272546_DEL_49415"  # RHD exons 1 to 9, half of a pair
RHD_01N_04_DELETION = "25290638_DEL_31322"  # RHD exons 3 to 9, half of a pair


def depth_row(chrom, pos, end, alt, sample, info=None):
    signed = pos - end if alt == "<DEL>" else end - pos
    written = info or f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM=D"
    return (
        chrom, pos, f"DEPTH.{pos}", "N", alt, "50", "PASS", written, "GT:CN", sample,
    )


def typed_row(chrom, pos, end, kind, sample):
    signed = pos - end if kind == "DEL" else end - pos
    return (
        chrom, pos, f"TYPED.{pos}", "N", f"<{kind}>", "50", "PASS",
        f"SVLEN={signed};SVTYPE={kind};END={end}", "GT", sample,
    )


# HG01597: one copy of XG exons 4 to 10 and of GYG2 lost, as one loss row.
HG01597 = depth_row("chrX", 2777366, 2890040, "<DEL>", "0/1:1")
# The ordinary row HG01597 has in XG, called on one copy.
HG01597_ORDINARY_ROW = ("chrX", 2748343, ".", "G", "C", "57", "PASS", ".", "GT", "0/1")
# HG00651: the duplication from GYPB to GYPA as depth alone writes it.
HG00651 = depth_row("chr4", 143999879, 144119377, "<DUP>", "./1:3")
# HG01990, and the same row in HG03470: a loss of RHD exons 1 to 9, with no
# gain in RHCE facing it. The third depth shape recorded for the whole-gene
# RHD deletion.
HG01990 = depth_row("chr1", 25271073, 25323028, "<DEL>", "0/1:1")
# The ordinary row HG01990 has at 25,317,062, called on both copies.
HG01990_ORDINARY_ROW = ("chr1", 25317062, ".", "T", "C", "50", "PASS", ".", "GT", "1/1")
# HG00173 and HG04039: a loss of RHD exons 3 to 9.
HG00173 = depth_row("chr1", 25288042, 25323028, "<DEL>", "0/1:1")
HG04039 = depth_row("chr1", 25288042, 25325028, "<DEL>", "0/1:1")
# HG01566's deletion in ABO claims a junction too. Made up: the same stretch
# as a row that claims depth alone.
ABO_AS_DEPTH = depth_row("chr9", 133252413, 133258230, "<DEL>", "0/1:1")


def events(*rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Matched(unittest.TestCase):
    """The shipped database, forms file and coding exons of GRCh38."""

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

    def without_lines_of(self, token):
        """The forms file with no line for one token: that definition unobserved."""
        return {key: forms for key, forms in self.shipped.items() if key[1] != token}

    def definition(self, token):
        return next(d for d in self.defs if d.raw == token)


class TestALossIsMatchedToADeletionByItsExons(Matched):
    def test_hg01597_is_matched_to_the_deletion_of_xg_and_gyg2(self):
        self.assertEqual(
            self.matched(HG01597),
            {(XG_01N_03, "best_guess_exons(XG:4-10,GYG2:1-10)")},
        )

    def test_its_position_is_not_compared_with_the_tokens(self):
        # The row starts 758 bp after the token; a typed row may start no more
        # than 300 bp from it. The distance is the difference in length alone.
        (match,) = self.matcher.match(self.defs, events(HG01597))
        self.assertEqual((match.pos_delta, match.len_delta, match.distance), (0, 1326, 1326))

    def test_made_up_a_row_with_one_exon_more_or_one_fewer_is_matched_to_nothing(self):
        with_xg_exon_3 = depth_row("chrX", 2774000, 2890040, "<DEL>", "0/1:1")
        without_xg_exon_4 = depth_row("chrX", 2783000, 2890040, "<DEL>", "0/1:1")
        self.assertEqual(self.matched(with_xg_exon_3), set())
        self.assertEqual(self.matched(without_xg_exon_4), set())

    def test_made_up_the_length_is_within_a_fifth_of_the_definitions_size(self):
        # The definition is 6,000 bp, so the row may differ by 1,200 bp. Both
        # rows hold ABO exons 5 to 7 and nothing else.
        at_the_limit = depth_row("chr9", 133251030, 133258230, "<DEL>", "0/1:1")
        one_base_over = depth_row("chr9", 133251029, 133258230, "<DEL>", "0/1:1")
        self.assertEqual(
            self.matched(at_the_limit), {(ABO_O_16, "best_guess_exons(ABO:5-7)")}
        )
        self.assertEqual(self.matched(one_base_over), set())

    def test_made_up_a_gain_over_the_same_stretch_is_matched_to_nothing(self):
        gain = depth_row("chrX", 2777366, 2890040, "<DUP>", "./1:3")
        self.assertEqual(self.matched(gain), set())

    def test_made_up_a_copy_number_row_that_names_no_direction(self):
        unnamed = depth_row("chrX", 2777366, 2890040, "<CNV>", "0/1:1")
        self.assertEqual(self.matched(unnamed), set())

    def test_made_up_typed_as_a_copy_number_row_with_no_claim_written(self):
        unclaimed = depth_row(
            "chrX", 2777366, 2890040, "<DEL>", "0/1:1",
            info="SVLEN=-112674;SVTYPE=CNV;END=2890040",
        )
        self.assertEqual(
            self.matched(unclaimed),
            {(XG_01N_03, "best_guess_exons(XG:4-10,GYG2:1-10)")},
        )


class TestAGainIsMatchedToADuplicationByItsExons(Matched):
    def test_hg00651_is_matched_through_the_gain_line_not_by_its_exons(self):
        # The duplication has been observed, so the row is matched through the
        # line recorded from depth rows.
        self.assertEqual(
            self.matched(HG00651), {(GYP_401_02, "form(sv_forms.tsv:16)")}
        )

    def test_made_up_forms_file_with_the_typed_line_only_hg00651_matches_nothing(self):
        # A depth row does not fit a line recorded from typed rows, and a
        # definition with a line is not matched by exons.
        typed_only = {
            key: tuple(f for f in forms if f.row_kind == "DUP") if key[1] == GYP_401_02
            else forms
            for key, forms in self.shipped.items()
        }
        self.assertEqual(len(typed_only[("4", GYP_401_02)]), 1)
        self.assertEqual(self.matched(HG00651, forms=typed_only), set())

    def test_made_up_forms_file_without_that_line_hg00651_is_matched_by_exons(self):
        self.assertEqual(
            self.matched(HG00651, forms=self.without_lines_of(GYP_401_02)),
            {(GYP_401_02, "best_guess_exons(GYPB:1-2,GYPA:4-7)")},
        )

    def test_made_up_a_loss_over_the_same_stretch_is_matched_to_nothing(self):
        loss = depth_row("chr4", 143999879, 144119377, "<DEL>", "0/1:1")
        self.assertEqual(
            self.matched(loss, forms=self.without_lines_of(GYP_401_02)), set()
        )


class TestADefinitionWithALineIsNotMatchedByExons(Matched):
    # Made up: the whole-gene RHD deletion as a loss that starts 400 bp before
    # its first recorded shape, outside the margin of every shape. It holds RHD
    # exons 1 to 10 and is 1,591 bp longer than the definition.
    OUTSIDE_EVERY_SHAPE = depth_row("chr1", 25270673, 25331683, "<DEL>", "0/1:1")

    def test_made_up_a_loss_outside_every_shape_is_matched_to_nothing(self):
        self.assertEqual(self.matched(self.OUTSIDE_EVERY_SHAPE), set())

    def test_made_up_forms_file_without_its_lines_the_same_row_is_matched(self):
        self.assertEqual(
            self.matched(
                self.OUTSIDE_EVERY_SHAPE, forms=self.without_lines_of(RHD_DELETION)
            ),
            {(RHD_DELETION, "best_guess_exons(RHD:1-10)")},
        )

    def test_made_up_the_abo_deletion_has_no_line_and_is_matched(self):
        self.assertEqual(
            self.matched(ABO_AS_DEPTH), {(ABO_O_16, "best_guess_exons(ABO:5-7)")}
        )


class TestHalfOfAPairIsNotEnteredFromADepthRowAlone(Matched):
    def test_the_two_deletion_tokens_belong_to_pairs(self):
        in_a_pair = {
            pair.replaced.raw: pair.alleles for pair in pair_defs(self.defs, self.exons)
        }
        self.assertEqual(in_a_pair[RHD_01N_02_DELETION], ("RHD*01N.02",))
        self.assertEqual(in_a_pair[RHD_01N_04_DELETION], ("RHD*01N.04",))

    def test_hg01990_a_loss_of_exons_1_to_9_is_matched_by_its_recorded_shape_alone(self):
        # The whole-gene deletion by the line recorded for this shape; the
        # deletion token of RHD*01N.02, whose exons it holds, is not entered.
        self.assertEqual(
            self.matched(HG01990), {(RHD_DELETION, "form(sv_forms.tsv:18)")}
        )

    def test_hg00173_and_hg04039_a_loss_of_exons_3_to_9_is_matched_to_nothing(self):
        self.assertEqual(self.matched(HG00173), set())
        self.assertEqual(self.matched(HG04039), set())

    def test_the_rows_hold_exactly_the_exons_of_those_tokens(self):
        # One row against one definition, told that the token is in no pair:
        # the exons are the same. ``match`` is what knows the pairs.
        (row,) = events(HG01990)
        deletion = self.definition(RHD_01N_02_DELETION)
        self.assertEqual(
            self.matcher.fit(deletion, row).matched_by, "best_guess_exons(RHD:1-9)"
        )
        self.assertIsNone(self.matcher.fit(deletion, row, in_a_pair=True))

    def test_made_up_a_typed_row_over_hg01990s_stretch_is_matched_as_before(self):
        typed = typed_row("chr1", 25271073, 25323028, "DEL", "0/1")
        self.assertEqual(
            self.matched(typed),
            {(RHD_01N_02_DELETION, "best_guess_exons(RHD:1-9)")},
        )


class TestBesideATypedRowAndInAFileOfSeveralSamples(Matched):
    # Made up: a typed row written at the token of the deletion of XG and GYG2.
    def typed(self, genotype):
        return typed_row("chrX", 2776608, 2890608, "DEL", genotype)

    def test_made_up_the_typed_row_is_entered_and_the_depth_row_agrees(self):
        (match,) = self.matcher.match(self.defs, events(self.typed("0/1"), HG01597))
        self.assertEqual(match.matched_by, "token")
        self.assertEqual([row.id for row in match.agreeing], ["DEPTH.2777366"])

    def test_made_up_the_sample_is_refused_where_the_two_rows_disagree(self):
        with self.assertRaises(BeyondLogicError) as raised:
            self.matcher.match(self.defs, events(self.typed("1/1"), HG01597))
        self.assertEqual(
            raised.exception.raised_by,
            "SvMatcher.match/typed_row_and_depth_row_for_one_definition",
        )

    def test_made_up_a_sample_that_calls_no_alternate_allele_on_the_row(self):
        # A file of several samples has the row for every one of them. The
        # definition is entered as not called.
        uncalled = depth_row("chrX", 2777366, 2890040, "<DEL>", "./.:.")
        (match,) = self.matcher.match(self.defs, events(uncalled))
        self.assertEqual(match.db.raw, XG_01N_03)
        self.assertFalse(calls_an_alternate(match.vcf))


class TestTwoDefinitionsThatHoldTheSameExons(unittest.TestCase):
    """GRCh37, where the forms file has no line: exons cannot tell two apart."""

    def test_made_up_a_loss_of_gypb_exons_1_to_5_goes_to_the_nearer_in_length(self):
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh37")
        matcher = SvMatcher(
            forms=load_forms(defs, "GRCh37"), exons=load_coding_exons("GRCh37")
        )
        # 105,000 bp: 2,000 from the 103 kb definition, 5,000 from the 110 kb.
        loss = depth_row("4", 144916500, 145021500, "<DEL>", "0/1:1")
        matches = matcher.match(defs, events(loss))
        self.assertEqual(
            {(m.db.raw, m.matched_by) for m in matches},
            {
                ("144916340_del_103kb", "best_guess_exons(GYPB:1-5)"),
                ("144916340_del_110kb", "best_guess_exons(GYPB:1-5)"),
            },
        )
        (kept,) = select_best_per_vcf(matches)
        self.assertEqual(kept.db.raw, "144916340_del_103kb")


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

    def test_hg01597_the_deletion_is_entered_beside_its_ordinary_row(self):
        genotypes, alphanumeric, selected = self.run_rows(HG01597, HG01597_ORDINARY_ROW)
        self.assertEqual(
            genotypes["XG"], "XG*01N.01/XG*01N.03,XG*01/XG*01N.01,XG*01/XG*01N.03"
        )
        self.assertEqual(alphanumeric["XG"], "Xga+ | Xga-")
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=X:2776608_del_114kb source=X:2777366_cnv_112kb "
                "POS=2777366 END=2890040 SVLEN=-112674 GT=0/1 PS=. FILTER=PASS "
                "matched_by=best_guess_exons(XG:4-10,GYG2:1-10) claim=D"
            ],
        )

    def test_made_up_hg01597s_loss_with_no_other_row(self):
        genotypes, _, _ = self.run_rows(HG01597)
        self.assertEqual(genotypes["XG"], "XG*01/XG*01N.03")

    def test_hg01990_the_whole_gene_deletion_is_entered_by_its_recorded_shape(self):
        genotypes, _, selected = self.run_rows(HG01990, HG01990_ORDINARY_ROW)
        self.assertEqual(
            selected,
            [
                "Selected SV evidence: sample=named_sample "
                "database=1:25272547_DEL_59419 source=1:25271073_cnv_51kb "
                "POS=25271073 END=25323028 SVLEN=-51955 GT=0/1 PS=. FILTER=PASS "
                "matched_by=form(sv_forms.tsv:18) claim=D"
            ],
        )
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.01")


if __name__ == "__main__":
    unittest.main()
