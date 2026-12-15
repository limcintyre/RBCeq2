"""A loss and a gain measured from depth, matched to a pair of definitions.

Where a stretch of one gene is replaced by the matching stretch of another, a
file written from depth has two rows and no junction: the replaced stretch
with a copy fewer, the stretch that replaced it with a copy more. The two are
matched to a pair of definitions by the coding exons each holds: the loss
exactly those of the pair's deletion, the gain at least those of the pair's
insertion or duplication.

The rows are those of named samples in their short-read files (GRCh38), with
INFO cut down to the fields the reader uses and the row ids shortened. Rows
said to be made up are in no file measured.
"""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    SvReader,
    copies_gained,
    copies_lost,
    depth_direction,
    exchange_defs,
    facing_genes,
    genotype_of_loss_and_gain,
    load_coding_exons,
    load_db_defs,
    losses_and_gains_of_file,
    pair_defs,
)
from rbceq2.db.db import prepare_db

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]

# RHD exons 4 to 7 replaced by RHCE exons 4 to 7.
SIXTEEN_KB_PAIR = ("1:25300945_DEL_5784", "1:25385710_INS_6431")
# RHD exons 4 to 9 replaced by RHCE exons 4 to 9.
EXONS_4_TO_9_PAIR = ("1:25300943_DEL_21017", "1:25370466_INS_21675")
# RHD exons 3 to 9 replaced by RHCE exons 3 to 9.
EXONS_3_TO_9_PAIR = ("1:25290638_DEL_31322", "1:25370466_INS_32280")
# RHD exons 1 to 3 replaced by RHCE exons 1 to 3.
EXONS_1_TO_3_PAIR = ("1:25272547_DEL_18244", "1:25402595_INS_18269")
# GYPB exon 2 replaced by GYPA exon 2.
GYP_505_PAIR = ("4:144001241_del_18kb", "4:144120545_dup_20kb")


def loss(chrom, pos, end, sample="0/1:1", filter_value="PASS", name="LOSS"):
    return (
        chrom, pos, f"{name}.{pos}", "N", "<DEL>", "50", filter_value,
        f"SVLEN=-{end - pos};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


def gain(chrom, pos, end, sample="./1:3", filter_value="PASS", name="GAIN"):
    return (
        chrom, pos, f"{name}.{pos}", "N", "<DUP>", "50", filter_value,
        f"SVLEN={end - pos};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    )


# The loss every carrier of the 16 kb pair has, and the gains beside it.
RHD_4_TO_7 = loss("chr1", 25294315, 25310557)
# HG02283, and the same two rows in HG03132 and NA19315.
HG02283 = [RHD_4_TO_7, gain("chr1", 25381890, 25399049)]
# NA19137 and NA20294: the gain runs on to RHCE exon 3.
NA19137 = [RHD_4_TO_7, gain("chr1", 25381890, 25405351)]
# NA19019: the gain runs on to RHCE exon 2.
NA19019 = [RHD_4_TO_7, gain("chr1", 25381890, 25416272)]
# HG02971, and the same two rows in HG03198: no copy of RHD exons 4 to 7 is
# left, since the other chromosome has the whole gene deleted.
HG02971 = [
    loss("chr1", 25294315, 25310557, "1/1:0"),
    gain("chr1", 25381890, 25399049),
]
# HG01107: as HG02971, with the first piece of the deletion of the whole gene
# as a row of its own.
HG01107 = [
    loss("chr1", 25271073, 25294011),
    loss("chr1", 25294315, 25310557, "1/1:0"),
    gain("chr1", 25381890, 25416272),
]
# HG02144: exons 4 to 9.
HG02144 = [
    loss("chr1", 25294315, 25325028, "1/1:0"),
    gain("chr1", 25366423, 25399049),
]
# HG04039: exons 3 to 9.
HG04039 = [loss("chr1", 25288042, 25325028), gain("chr1", 25366423, 25405351)]
# HG01883: its loss holds exons 3 to 7, which no pair's deletion does.
HG01883 = [
    loss("chr1", 25288042, 25310557),
    loss("chr1", 25318537, 25325028, filter_value="cnvLength"),
    gain("chr1", 25366423, 25416272),
]
# HG00173: a loss that holds exactly the exons of a pair's deletion (3 to 9),
# and no gain in the file.
HG00173 = [loss("chr1", 25288042, 25323028)]
# Made up: GYPB exon 2 with a copy fewer and GYPA exon 2 with a copy more.
GYP_505 = [loss("chr4", 144000500, 144015000), gain("chr4", 144119900, 144135000)]


def events(rows):
    return list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())


class Loaded(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frame = prepare_db()
        cls.exons = load_coding_exons("GRCh38")
        cls.defs = load_db_defs(cls.frame, svtoken_col="GRCh38")
        cls.pairs = pair_defs(cls.defs, cls.exons)

    def found(self, rows):
        return losses_and_gains_of_file(self.pairs, events(rows), self.exons)

    def tokens(self, rows):
        return [match.pair.tokens for match in self.found(rows).matches]


class TestThePairsOfTheDatabase(Loaded):
    def test_sixteen_pairs_in_each_build(self):
        self.assertEqual(len(self.pairs), 16)
        other = pair_defs(
            load_db_defs(self.frame, svtoken_col="GRCh37"), load_coding_exons("GRCh37")
        )
        self.assertEqual(
            [pair.alleles for pair in other], [pair.alleles for pair in self.pairs]
        )

    def test_between_rhd_and_rhce_they_are_the_pairs_junctions_are_matched_to(self):
        between = facing_genes(self.exons, "RHD", "RHCE")
        from_junctions = exchange_defs(self.defs, between, self.exons)
        self.assertEqual(
            [pair for pair in self.pairs if pair.replaced.chrom == "1"], from_junctions
        )

    def test_one_pair_lies_outside_them(self):
        (pair,) = [pair for pair in self.pairs if pair.replaced.chrom != "1"]
        self.assertEqual(pair.tokens, GYP_505_PAIR)
        self.assertEqual((pair.receives, pair.gives), ("GYPB", "GYPA"))
        self.assertEqual(pair.alleles, ("GYP*505",))

    def test_an_allele_of_more_tokens_or_of_one_gives_no_pair(self):
        # RHD*01N.42 holds two deletions and two insertions; GYP*401.02 one
        # duplication alone.
        paired = {allele for pair in self.pairs for allele in pair.alleles}
        for allele in ("RHD*01N.42", "GYP*401.02"):
            with self.subTest(allele=allele):
                self.assertNotIn(allele, paired)


class TestWhichRowsAreALossOrAGain(unittest.TestCase):
    def test_a_row_that_claims_depth_alone_goes_by_its_alt(self):
        self.assertEqual([depth_direction(e) for e in events(HG02283)], ["loss", "gain"])

    def test_a_row_that_claims_a_junction_is_neither(self):
        for claim in ("J", "DJ"):
            rows = [
                (*row[:7], row[7].replace("SVCLAIM=D", f"SVCLAIM={claim}"), *row[8:])
                for row in HG02283
            ]
            with self.subTest(claim=claim):
                self.assertEqual([depth_direction(e) for e in events(rows)], ["", ""])

    def test_a_copy_number_row_with_no_claim_goes_by_its_alt(self):
        rows = [
            (*row[:7], row[7].replace(";SVCLAIM=D", ""), *row[8:]) for row in HG02283
        ]
        self.assertEqual([depth_direction(e) for e in events(rows)], ["loss", "gain"])

    def test_copies_lost_are_the_alternate_alleles_called(self):
        for sample, copies in (("0/1:1", 1), ("1/1:0", 2), ("1:0", 1), ("./.:2", 0)):
            (event,) = events([loss("chr1", 25294315, 25310557, sample)])
            with self.subTest(sample=sample):
                self.assertEqual(copies_lost(event), copies)

    def test_copies_gained_are_the_copy_number_less_the_alleles(self):
        for sample, copies in (("./1:3", 1), ("./1:4", 2), ("1:2", 1), ("./.:2", 0)):
            (event,) = events([gain("chr1", 25381890, 25399049, sample)])
            with self.subTest(sample=sample):
                self.assertEqual(copies_gained(event), copies)


class TestALossAndAGainAreMatchedByTheirExons(Loaded):
    def test_hg02283_both_rows_hold_exons_4_to_7(self):
        (match,) = self.found(HG02283).matches
        self.assertEqual(match.pair.tokens, SIXTEEN_KB_PAIR)
        self.assertEqual(match.matched_by, "exons_lost_and_gained(RHD:4-7<RHCE:4-7)")
        self.assertEqual(
            match.variants, ("1:25294315_loss_25310557", "1:25381890_gain_25399049")
        )
        self.assertEqual(
            match.source,
            "loss=1:25294315-25310557(GT=0/1,CN=1) gain=1:25381890-25399049(GT=./1,CN=3)",
        )

    def test_the_gain_need_only_hold_at_least_the_exons_given(self):
        for name, rows, held in (
            ("NA19137", NA19137, "RHCE:3-7"),
            ("NA19019", NA19019, "RHCE:2-7"),
        ):
            with self.subTest(sample=name):
                (match,) = self.found(rows).matches
                self.assertEqual(match.pair.tokens, SIXTEEN_KB_PAIR)
                self.assertEqual(
                    match.matched_by, f"exons_lost_and_gained(RHD:4-7<{held})"
                )

    def test_hg02144_and_hg04039_are_matched_to_the_pairs_of_their_exons(self):
        self.assertEqual(self.tokens(HG02144), [EXONS_4_TO_9_PAIR])
        self.assertEqual(self.tokens(HG04039), [EXONS_3_TO_9_PAIR])

    def test_hg01883_a_loss_of_exons_no_pair_holds_matches_nothing(self):
        found = self.found(HG01883)
        self.assertEqual(found.matches, ())
        self.assertEqual(found.set_aside, ())
        # Each of its two losses with its gain is given as matching nothing.
        self.assertEqual(
            [(lost.pos, gained.pos) for lost, gained in found.unmatched],
            [(25288042, 25366423), (25318537, 25366423)],
        )

    def test_hg00173_a_loss_with_no_gain_matches_nothing(self):
        found = self.found(HG00173)
        self.assertEqual((found.matches, found.set_aside, found.unmatched), ((), (), ()))

    def test_hg01107_the_piece_of_a_whole_gene_deletion_is_not_half_a_pair(self):
        # Its first loss holds RHD exons 1 to 3, the deletion of a pair, but its
        # gain does not hold RHCE exon 1.
        found = self.found(HG01107)
        self.assertEqual([m.pair.tokens for m in found.matches], [SIXTEEN_KB_PAIR])
        self.assertEqual(
            [(lost.pos, gained.pos) for lost, gained in found.unmatched],
            [(25271073, 25381890)],
        )

    def test_a_gain_that_also_holds_exons_of_the_receiving_gene_is_not_matched(self):
        # Made up: one gain from RHD exon 8 to RHCE exon 4.
        rows = [RHD_4_TO_7, gain("chr1", 25316000, 25399049)]
        self.assertEqual(self.found(rows).matches, ())

    def test_rows_that_call_no_alternate_allele_are_neither(self):
        # As a file of several samples gives a sample that does not carry them.
        rows = [
            loss("chr1", 25294315, 25310557, "./.:2"),
            gain("chr1", 25381890, 25399049, "./.:2"),
        ]
        found = self.found(rows)
        self.assertEqual((found.matches, found.set_aside, found.unmatched), ((), (), ()))

    def test_made_up_gypb_exon_2_and_gypa_exon_2(self):
        (match,) = self.found(GYP_505).matches
        self.assertEqual(match.pair.tokens, GYP_505_PAIR)
        self.assertEqual(match.matched_by, "exons_lost_and_gained(GYPB:2<GYPA:2)")
        self.assertEqual(match.genotype, "0/1")

    def test_made_up_the_same_two_rows_the_other_way_round_match_nothing(self):
        # GYPA exon 2 lost and GYPB exon 2 gained: no allele is written so.
        rows = [loss("chr4", 144119900, 144135000), gain("chr4", 144000500, 144015000)]
        found = self.found(rows)
        self.assertEqual((found.matches, found.unmatched), ((), ()))


class TestARowInTwoMatches(Loaded):
    def test_made_up_an_unrelated_loss_does_not_stop_the_pair(self):
        # NA19019's rows and a loss over RHD exon 2, which no pair holds alone.
        rows = [loss("chr1", 25284000, 25285000), *NA19019]
        found = self.found(rows)
        self.assertEqual([m.pair.tokens for m in found.matches], [SIXTEEN_KB_PAIR])
        self.assertEqual(found.set_aside, ())
        self.assertEqual(
            [(lost.pos, gained.pos) for lost, gained in found.unmatched],
            [(25284000, 25381890)],
        )

    def test_made_up_one_gain_matched_with_two_losses_enters_neither(self):
        # A gain over RHCE exons 1 to 7 with a loss over RHD exons 1 to 3 and a
        # loss over RHD exons 4 to 7: each loss matches a different pair.
        rows = [
            loss("chr1", 25271073, 25294011),
            RHD_4_TO_7,
            gain("chr1", 25381890, 25421000),
        ]
        found = self.found(rows)
        self.assertEqual(found.matches, ())
        self.assertEqual(
            [match.pair.tokens for match in found.set_aside],
            [EXONS_1_TO_3_PAIR, SIXTEEN_KB_PAIR],
        )
        self.assertEqual(found.unmatched, ())


class TestTheGenotypePhaseAndFilter(Loaded):
    def test_one_copy_lost_and_one_gained_is_one_copy(self):
        (match,) = self.found(HG02283).matches
        self.assertEqual((match.copies, match.genotype), ((1, 1), "0/1"))
        self.assertEqual((match.phase_set, match.filter_value), (".", "PASS"))

    def test_hg02971_two_copies_lost_and_one_gained_is_one_copy(self):
        for name, rows in (("HG02971", HG02971), ("HG01107", HG01107), ("HG02144", HG02144)):
            with self.subTest(sample=name):
                (match,) = self.found(rows).matches
                self.assertEqual((match.copies, match.genotype), ((2, 1), "0/1"))

    def test_made_up_two_copies_lost_and_two_gained_is_two_copies(self):
        rows = [
            loss("chr1", 25294315, 25310557, "1/1:0"),
            gain("chr1", 25381890, 25399049, "./1:4"),
        ]
        (match,) = self.found(rows).matches
        self.assertEqual((match.copies, match.genotype), ((2, 2), "1/1"))

    def test_made_up_one_copy_lost_and_two_gained_is_one_copy(self):
        rows = [RHD_4_TO_7, gain("chr1", 25381890, 25399049, "./1:4")]
        (match,) = self.found(rows).matches
        self.assertEqual((match.copies, match.genotype), ((1, 2), "0/1"))

    def test_made_up_phase_is_carried_only_where_both_rows_are_phased_alike(self):
        def phased(lost, gained, sets=("7", "7")):
            (a, b) = events([
                (*RHD_4_TO_7[:8], "GT:CN:PS", f"{lost}:1:{sets[0]}"),
                (*HG02283[1][:8], "GT:CN:PS", f"{gained}:3:{sets[1]}"),
            ])
            return genotype_of_loss_and_gain(a, b)

        self.assertEqual(phased("0|1", ".|1"), ("0|1", "7"))
        self.assertEqual(phased("1|0", "1|."), ("1|0", "7"))
        self.assertEqual(phased("1|0", ".|1"), ("0/1", "."))
        self.assertEqual(phased("0|1", ".|1", sets=("7", "9")), ("0/1", "."))
        self.assertEqual(phased("0|1", "./1"), ("0/1", "."))
        self.assertEqual(phased("0/1", "./1", sets=(".", ".")), ("0/1", "."))

    def test_made_up_the_filter_is_every_value_the_two_rows_carry(self):
        rows = [RHD_4_TO_7, gain("chr1", 25381890, 25399049, filter_value="cnvLength")]
        (match,) = self.found(rows).matches
        self.assertEqual(match.filter_value, "cnvLength")


if __name__ == "__main__":
    unittest.main()
