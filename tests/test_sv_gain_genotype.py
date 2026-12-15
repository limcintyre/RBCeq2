"""The genotype of a gain row that leaves its other allele uncalled.

A gain written from depth states a copy number and one alternate allele; what
the other chromosome carries is left missing. With exactly one extra copy the
missing allele is the reference. With more, the row is left as written.

The rows are those of named samples in their short-read files (GRCh38), with
INFO cut down to the fields the reader uses and the row ids shortened.
"""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    SvReader,
    genotype_of_gain,
    is_copy_number_gain,
)
from rbceq2.core_logic.utils import Zygosity, sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
GYP_401_02 = "4:143999961_dup_119kb"

# The duplication from GYPB to GYPA, claimed from depth and a junction.
HG00622 = (
    "chr4", 143999708, "GAIN.1", "N", "<DUP>", "150", "PASS",
    "SVLEN=119303;SVTYPE=CNV;END=144119011;SVCLAIM=DJ", "GT:CN", "./1:3",
)
# The same duplication claimed from depth alone: HG00651, and the same row in
# HG00692, HG00717, HG02064, HG02250, NA18552 and NA18605.
HG00651 = (
    "chr4", 143999879, "GAIN.2", "N", "<DUP>", "150", "PASS",
    "SVLEN=119498;SVTYPE=CNV;END=144119377;SVCLAIM=D", "GT:CN", "./1:3",
)
# A loss, for contrast: the RHD deletion as depth alone writes it.
HG02012 = (
    "chr1", 25273063, "LOSS.3", "N", "<DEL>", "49", "PASS",
    "SVLEN=-58620;SVTYPE=CNV;END=25331683;SVCLAIM=D", "GT:CN", "0/1:1",
)


def event(row, sample=None, info=None, alt=None, fmt=None):
    row = list(row)
    if alt is not None:
        row[4] = alt
    if info is not None:
        row[7] = info
    if fmt is not None:
        row[8] = fmt
    if sample is not None:
        row[9] = sample
    return next(iter(SvReader(pd.DataFrame([row], columns=COLUMNS))._typed_rows()))


class TestIsCopyNumberGain(unittest.TestCase):
    def test_a_duplication_typed_as_a_copy_number_row_or_claiming_depth(self):
        for info in ({"SVTYPE": "CNV", "SVCLAIM": "D"}, {"SVTYPE": "CNV", "SVCLAIM": "DJ"},
                     {"SVTYPE": "CNV"}, {"SVTYPE": "DUP", "SVCLAIM": "D"},
                     {"SVTYPE": "DUP", "SVCLAIM": "DJ"}, {"SVCLAIM": "D"}):
            with self.subTest(info=info):
                self.assertTrue(is_copy_number_gain(info, "<DUP>"))
                self.assertTrue(is_copy_number_gain(info, "<DUP:TANDEM>"))

    def test_a_duplication_that_claims_a_junction_only_or_nothing(self):
        for info in ({"SVTYPE": "DUP", "SVCLAIM": "J"}, {"SVTYPE": "DUP"}, {}):
            with self.subTest(info=info):
                self.assertFalse(is_copy_number_gain(info, "<DUP>"))

    def test_any_other_alt(self):
        for alt in ("<DEL>", "<CNV>", "<INS>", "A", "N]chr4:144119377]"):
            with self.subTest(alt=alt):
                self.assertFalse(is_copy_number_gain({"SVTYPE": "CNV", "SVCLAIM": "D"}, alt))


class TestGenotypeOfGain(unittest.TestCase):
    def test_hg00622_one_extra_copy_is_one_copy_of_the_duplication(self):
        self.assertEqual(genotype_of_gain(event(HG00622)), "0/1")

    def test_hg00651_depth_alone_reads_the_same(self):
        self.assertEqual(genotype_of_gain(event(HG00651)), "0/1")

    def test_the_missing_allele_may_be_written_on_either_side(self):
        self.assertEqual(genotype_of_gain(event(HG00622, sample="1/.:3")), "1/0")

    def test_a_phased_genotype_keeps_its_separator(self):
        self.assertEqual(genotype_of_gain(event(HG00622, sample=".|1:3")), "0|1")
        self.assertEqual(genotype_of_gain(event(HG00622, sample="1|.:3")), "1|0")

    def test_two_or_more_extra_copies_are_left_as_written(self):
        for copies in ("4", "5", "6"):
            with self.subTest(copies=copies):
                self.assertIsNone(genotype_of_gain(event(HG00622, sample=f"./1:{copies}")))

    def test_no_extra_copy_is_left_as_written(self):
        for copies in ("2", "1", "0"):
            with self.subTest(copies=copies):
                self.assertIsNone(genotype_of_gain(event(HG00622, sample=f"./1:{copies}")))

    def test_a_genotype_with_one_allele_is_left_as_written(self):
        """The X of a male: one allele, two copies. Nothing is missing."""
        self.assertIsNone(genotype_of_gain(event(HG00622, sample="1:2")))

    def test_a_genotype_with_nothing_missing_is_left_as_written(self):
        for genotype in ("0/1", "1/1", "0|1"):
            with self.subTest(genotype=genotype):
                self.assertIsNone(genotype_of_gain(event(HG00622, sample=f"{genotype}:3")))

    def test_a_genotype_with_nothing_called_is_left_as_written(self):
        for genotype in ("./.", ".", "./0"):
            with self.subTest(genotype=genotype):
                self.assertIsNone(genotype_of_gain(event(HG00622, sample=f"{genotype}:3")))

    def test_no_copy_number_written(self):
        self.assertIsNone(genotype_of_gain(event(HG00622, fmt="GT", sample="./1")))
        self.assertIsNone(genotype_of_gain(event(HG00622, sample="./1:.")))

    def test_a_copy_number_that_is_not_whole(self):
        self.assertIsNone(genotype_of_gain(event(HG00622, sample="./1:2.6")))
        self.assertEqual(genotype_of_gain(event(HG00622, sample="./1:3.0")), "0/1")

    def test_a_duplication_row_that_claims_a_junction_only(self):
        typed = event(HG00622, info="SVLEN=119303;SVTYPE=DUP;END=144119011;SVCLAIM=J")
        self.assertIsNone(genotype_of_gain(typed))

    def test_hg02012_a_loss_is_left_as_written(self):
        self.assertIsNone(genotype_of_gain(event(HG02012)))
        self.assertIsNone(genotype_of_gain(event(HG02012, sample="./1:3")))


class TestTheProgramReadsTheGain(unittest.TestCase):
    """HG00622's row alone, through matching and inference."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_row(self, sample):
        row = list(HG00622)
        row[9] = sample
        frame = pd.DataFrame([[str(cell) for cell in row]], columns=COLUMNS)
        _, genotypes, numeric, _, groups, _ = find_hits(
            self.db, (frame, "HG00622"),
            args=parse_args(["--reference_genome", "GRCh38"]),
            allele_relationships=self.relationships,
            excluded=["RHD", "RHCE"], ant_mapping=self.ant_mapping,
        )
        return genotypes["GYP"], numeric["GYP"], groups["GYP"]

    def test_one_extra_copy_is_a_heterozygous_duplication(self):
        genotype, numeric, group = self.run_row("./1:3")
        self.assertCountEqual(genotype.split("/"), ["GYP*00", "GYP*401.02"])
        self.assertIn("15", numeric.split(":")[1].split(","))
        self.assertEqual(group.variant_pool[GYP_401_02], Zygosity.HET)

    def test_two_extra_copies_stay_no_data(self):
        genotype, numeric, _ = self.run_row("./1:4")
        self.assertEqual(genotype, "GYP*00/GYP*00")
        self.assertNotIn("15", numeric.split(":")[1].split(","))


if __name__ == "__main__":
    unittest.main()
