"""A matched loss and gain entered as the sample's variants, through the program.

Both tokens of the pair are entered with one genotype, as for an exchange
assembled from junctions. Depth rows and junctions are each read on their own;
where both name one pair it is entered once, from the junctions.

The rows are those of named samples in their short-read files (GRCh38), with
INFO cut down to the fields the reader uses and the row ids shortened. Rows
said to be made up are in no file measured.
"""

import unittest

import pandas as pd
from loguru import logger

from rbceq2.core_logic.utils import (
    BeyondLogicError,
    Zygosity,
    sub_alleles_relationships,
)
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
SIXTEEN_KB_PAIR = ("1:25300945_DEL_5784", "1:25385710_INS_6431")
EXONS_3_TO_9_PAIR = ("1:25290638_DEL_31322", "1:25370466_INS_32280")
GYP_505_PAIR = ("4:144001241_del_18kb", "4:144120545_dup_20kb")


def loss(chrom, pos, end, sample="0/1:1", filter_value="PASS"):
    return [
        chrom, str(pos), f"LOSS.{pos}", "N", "<DEL>", "50", filter_value,
        f"SVLEN=-{end - pos};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    ]


def gain(chrom, pos, end, sample="./1:3", filter_value="PASS"):
    return [
        chrom, str(pos), f"GAIN.{pos}", "N", "<DUP>", "50", filter_value,
        f"SVLEN={end - pos};SVTYPE=CNV;END={end};SVCLAIM=D", "GT:CN", sample,
    ]


def small(pos, ref, alt, genotype="1/1"):
    return ["chr1", str(pos), ".", ref, alt, "50", "PASS", ".", "GT", genotype]


# The one ordinary row every RHD allele here requires.
REQUIRED = small(25317062, "T", "C")
# HG02283, and the same two rows in HG03132 and NA19315.
HG02283 = [loss("chr1", 25294315, 25310557), gain("chr1", 25381890, 25399049)]
# HG02971, and the same two rows in HG03198: the other chromosome has the whole
# gene deleted, so no copy of RHD exons 4 to 7 is left and its ordinary rows in
# RHD are called homozygous.
HG02971 = [
    loss("chr1", 25294315, 25310557, "1/1:0"),
    gain("chr1", 25381890, 25399049),
]
HG02971_ORDINARY = [
    small(25284610, "G", "T"), small(25290715, "C", "T"), small(25290760, "A", "C"),
]
# HG04039: exons 3 to 9.
HG04039 = [loss("chr1", 25288042, 25325028), gain("chr1", 25366423, 25405351)]
# HG01883: its loss holds exons 3 to 7, which no pair's deletion does.
HG01883 = [
    loss("chr1", 25288042, 25310557),
    loss("chr1", 25318537, 25325028, filter_value="cnvLength"),
    gain("chr1", 25366423, 25416272),
]
# HG02283's four breakend rows in its long-read file: the same exchange as
# junctions.
HG02283_JUNCTIONS = [
    ["chr1", str(pos), row_id, "N", alt, "30", "PASS",
     f"SVTYPE=BND;MATEID={mate};EVENT=EVENT_4", "GT", "0/1"]
    for pos, row_id, alt, mate in (
        (25293924, "b35", "N]chr1:25399441]", "b38"),
        (25309851, "b36", "[chr1:25382590[N", "b37"),
        (25382590, "b37", "[chr1:25309851[N", "b36"),
        (25399441, "b38", "N]chr1:25293924]", "b35"),
    )
]


class ThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, rows, *flags):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        try:
            result = find_hits(
                self.db, (pd.DataFrame(rows, columns=COLUMNS), "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH", *flags]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, _, groups, _ = result
        return genotypes, groups, [str(line).strip() for line in lines]


class TestALossAndGainThroughTheProgram(ThroughTheProgram):
    def test_hg02283_both_tokens_enter_and_the_allele_is_built(self):
        genotypes, groups, lines = self.run_rows([*HG02283, REQUIRED])
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.07")
        self.assertEqual(genotypes["RHCE"], "RHCE*01.01/RHCE*01.01")
        for token in SIXTEEN_KB_PAIR:
            with self.subTest(token=token):
                self.assertEqual(groups["RHD"].variant_pool[token], Zygosity.HET)
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertEqual(
            selected,
            "Selected SV evidence: sample=named_sample "
            "database=1:25300945_DEL_5784+1:25385710_INS_6431 source=depth "
            "loss=1:25294315-25310557(GT=0/1,CN=1) "
            "gain=1:25381890-25399049(GT=./1,CN=3) copies_lost=1 copies_gained=1 "
            "GT=0/1 PS=. FILTER=PASS "
            "matched_by=exons_lost_and_gained(RHD:4-7<RHCE:4-7)",
        )

    def test_hg02971_two_copies_lost_and_one_gained_enter_as_one_copy(self):
        genotypes, groups, lines = self.run_rows([*HG02971, REQUIRED])
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.07")
        for token in SIXTEEN_KB_PAIR:
            with self.subTest(token=token):
                self.assertEqual(groups["RHD"].variant_pool[token], Zygosity.HET)
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertIn("copies_lost=2 copies_gained=1 GT=0/1", selected)

    def test_hg02971_with_its_homozygous_rows_is_paired_and_not_stopped(self):
        # The state in which the pairing step has one chunk of several alleles.
        genotypes, _, _ = self.run_rows([*HG02971, REQUIRED, *HG02971_ORDINARY])
        self.assertEqual(genotypes["RHD"], "RHD*01N.07/RHD*03.04")

    def test_hg04039_is_named_by_the_pair_of_exons_3_to_9(self):
        genotypes, groups, _ = self.run_rows([*HG04039, REQUIRED])
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.04")
        for token in EXONS_3_TO_9_PAIR:
            with self.subTest(token=token):
                self.assertEqual(groups["RHD"].variant_pool[token], Zygosity.HET)

    def test_hg01883_nothing_is_entered_and_each_combination_is_written(self):
        genotypes, groups, lines = self.run_rows([*HG01883, REQUIRED])
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        self.assertFalse(any("_DEL_" in token for token in groups["RHD"].variant_pool))
        self.assertEqual(
            [line for line in lines if line.startswith("SV loss and gain")],
            [
                "SV loss and gain matched to no definition: sample=named_sample "
                "loss=1:25288042-25310557(RHD:3-7,GT=0/1,CN=1) "
                "gain=1:25366423-25416272(RHCE:2-9,GT=./1,CN=3) FILTER=PASS",
                "SV loss and gain matched to no definition: sample=named_sample "
                "loss=1:25318537-25325028(RHD:9,GT=0/1,CN=1) "
                "gain=1:25366423-25416272(RHCE:2-9,GT=./1,CN=3) FILTER=cnvLength",
            ],
        )

    def test_a_gain_row_whose_call_is_doubted_sets_the_allele_aside(self):
        # Made up: HG02283's rows with its gain carrying a FILTER value that
        # doubts the call (filter_values.tsv).
        rows = [
            HG02283[0],
            gain("chr1", 25381890, 25399049, filter_value="cnvQual"),
            REQUIRED,
        ]
        genotypes, _, _ = self.run_rows(rows)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        genotypes, _, _ = self.run_rows(rows, "--no_filter")
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.07")

    def test_made_up_gypb_exon_2_lost_and_gypa_exon_2_gained_is_gyp_505(self):
        rows = [
            loss("chr4", 144000500, 144015000), gain("chr4", 144119900, 144135000),
        ]
        genotypes, groups, lines = self.run_rows(rows)
        self.assertEqual(genotypes["GYP"], "GYP*00/GYP*505")
        for token in GYP_505_PAIR:
            with self.subTest(token=token):
                self.assertEqual(groups["GYP"].variant_pool[token], Zygosity.HET)
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertIn("matched_by=exons_lost_and_gained(GYPB:2<GYPA:2)", selected)

    def test_made_up_a_gain_in_two_matches_enters_neither_and_says_so(self):
        # A gain over RHCE exons 1 to 7 with a loss over RHD exons 1 to 3 and a
        # loss over RHD exons 4 to 7.
        rows = [
            loss("chr1", 25271073, 25294011), HG02283[0],
            gain("chr1", 25381890, 25421000), REQUIRED,
        ]
        genotypes, _, lines = self.run_rows(rows)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        self.assertEqual(
            [line.split(" source=")[0] for line in lines if "SV loss and gain" in line],
            [
                "SV loss and gain not entered, a row is in more than one match: "
                "sample=named_sample "
                "database=1:25272547_DEL_18244+1:25402595_INS_18269",
                "SV loss and gain not entered, a row is in more than one match: "
                "sample=named_sample "
                "database=1:25300945_DEL_5784+1:25385710_INS_6431",
            ],
        )

    def test_rows_of_a_sample_that_does_not_carry_them_enter_nothing(self):
        # As a file of several samples gives a sample with no alternate allele.
        rows = [
            loss("chr1", 25294315, 25310557, "./.:2"),
            gain("chr1", 25381890, 25399049, "./.:2"),
            REQUIRED,
        ]
        genotypes, _, lines = self.run_rows(rows)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        self.assertEqual([line for line in lines if "SV loss and gain" in line], [])


class TestOnePairNamedFromJunctionsAndFromDepth(ThroughTheProgram):
    """Made up: HG02283's long-read rows and short-read rows in one file."""

    def test_the_same_genotype_is_entered_once_from_the_junctions(self):
        genotypes, _, lines = self.run_rows(
            [*HG02283_JUNCTIONS, *HG02283, REQUIRED]
        )
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.07")
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertIn("source=junctions", selected)
        (agreeing,) = [line for line in lines if "SV loss and gain" in line]
        self.assertTrue(
            agreeing.startswith(
                "SV loss and gain agree with the exchange entered from junctions: "
                "sample=named_sample "
                "database=1:25300945_DEL_5784+1:25385710_INS_6431 source=depth "
            )
        )

    def test_different_genotypes_stop_the_sample(self):
        rows = [
            *HG02283_JUNCTIONS,
            loss("chr1", 25294315, 25310557, "1/1:0"),
            gain("chr1", 25381890, 25399049, "./1:4"),
            REQUIRED,
        ]
        with self.assertRaises(BeyondLogicError) as caught:
            self.run_rows(rows)
        said = str(caught.exception)
        self.assertIn("junctions_and_depth_for_one_pair", said)
        self.assertIn("GT=0/1", said)
        self.assertIn("GT=1/1", said)


if __name__ == "__main__":
    unittest.main()
