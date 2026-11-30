"""Strict mode warns where reference rests on low-evidence blocks.

A reference block is a measured reference call whatever its depth or genotype
quality, and stays one. Under --strict a warning says, once per sample and blood
group, how many database loci were taken as reference from a block with depth
under 5 or genotype quality under 5. It names no locus; those go to the debug
log. No result changes. These synthetic rows are not caller output.
"""

import tempfile
import unittest
from pathlib import Path

import pandas as pd
from loguru import logger

from rbceq2.core_logic.constants import WEAK_REFERENCE_DEPTH, WEAK_REFERENCE_GQ
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.IO.vcf import VCF, block_depth_and_quality, block_is_weak_reference
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
           "FORMAT", "SAMPLE"]
HEADER = "##fileformat=VCFv4.2\n#" + "\t".join(COLUMNS) + "\n"
# The curated A4GALT P1/P2 position, and a stretch holding several A4GALT loci.
POSITION = 42717787
LOCUS = f"22:{POSITION}"
STRETCH = (42692900, 42693842)
WARNING = "rests on reference blocks"


def block(start, end, fmt="GT:GQ:MIN_DP", value="0/0:30:20", filter_value="."):
    return ["chr22", str(start), ".", "N", "<NON_REF>", "0", filter_value,
            f"END={end}", fmt, value]


class TestBlockEvidence(unittest.TestCase):
    def test_minimum_depth_is_preferred_to_depth(self):
        self.assertEqual(
            block_depth_and_quality("GT:GQ:MIN_DP:DP", "0/0:6:2:40"), (2, 6)
        )

    def test_depth_is_used_where_no_minimum_is_stated(self):
        self.assertEqual(block_depth_and_quality("GT:DP:GQ", "0/0:3:9"), (3, 9))

    def test_a_value_not_stated_is_none(self):
        self.assertEqual(block_depth_and_quality("GT", "0/0"), (None, None))
        self.assertEqual(
            block_depth_and_quality("GT:GQ:MIN_DP", "0/0:.:."), (None, None)
        )
        self.assertEqual(block_depth_and_quality("GT:GQ", "0/0"), (None, None))

    def test_weak_is_strictly_under_five_in_either_value(self):
        self.assertEqual((WEAK_REFERENCE_DEPTH, WEAK_REFERENCE_GQ), (5, 5))
        self.assertTrue(block_is_weak_reference(4, 30))
        self.assertTrue(block_is_weak_reference(30, 4))
        self.assertTrue(block_is_weak_reference(0, 0))
        self.assertFalse(block_is_weak_reference(5, 5))
        self.assertFalse(block_is_weak_reference(None, None))
        self.assertTrue(block_is_weak_reference(None, 4))
        self.assertTrue(block_is_weak_reference(4, None))
        self.assertFalse(block_is_weak_reference(None, 5))


class TestWeakLociAtTheVcfLayer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())

    def read(self, *rows, no_filter=False):
        frame = pd.DataFrame(list(rows), columns=COLUMNS)
        return VCF(
            [frame], self.db.lane_variants, self.db.unique_variants, "sample",
            "GRCh38", no_filter=no_filter,
        )

    def test_a_low_evidence_reference_block_is_noted_with_its_values(self):
        for value, expected in (("0/0:3:20", (20, 3)), ("0/0:30:2", (2, 30)),
                                ("0:4:4", (4, 4)), ("0|0:0:0", (0, 0))):
            with self.subTest(value=value):
                vcf = self.read(block(POSITION - 5, POSITION + 5, value=value))
                self.assertEqual(vcf.weak_reference_loci, {LOCUS: expected})

    def test_a_block_at_or_over_both_levels_is_not_noted(self):
        for value in ("0/0:5:5", "0/0:30:20"):
            with self.subTest(value=value):
                vcf = self.read(block(POSITION - 5, POSITION + 5, value=value))
                self.assertEqual(vcf.weak_reference_loci, {})

    def test_a_block_that_states_neither_value_is_not_noted(self):
        vcf = self.read(block(POSITION, POSITION, fmt="GT", value="0/0"))
        self.assertEqual(vcf.weak_reference_loci, {})

    def test_an_uncalled_block_is_not_noted(self):
        vcf = self.read(block(POSITION, POSITION, value="./.:0:0"))
        self.assertEqual(vcf.weak_reference_loci, {})

    def test_a_block_discarded_by_its_filter_is_not_noted(self):
        row = block(POSITION, POSITION, value="0/0:3:2", filter_value="LowQual")
        self.assertEqual(self.read(row).weak_reference_loci, {})
        self.assertEqual(
            self.read(row, no_filter=True).weak_reference_loci, {LOCUS: (2, 3)}
        )

    def test_every_database_locus_under_the_block_is_noted_and_nothing_else(self):
        vcf = self.read(block(*STRETCH, value="0/0:3:2"))
        loci = {
            f"22:{pos}"
            for pos in self.db.loci_by_type["A4GALT"]["22"]
            if STRETCH[0] <= pos <= STRETCH[1]
        }
        self.assertGreater(len(loci), 1)
        self.assertLessEqual(loci, set(vcf.weak_reference_loci))
        for locus in vcf.weak_reference_loci:
            position = int(locus.split(":")[1])
            self.assertTrue(STRETCH[0] <= position <= STRETCH[1])
            self.assertIn(locus, self.db.unique_variants)

    def test_a_file_without_blocks_notes_nothing(self):
        row = ["chr22", str(POSITION), ".", "C", "A", "50", "PASS", ".", "GT", "0/1"]
        self.assertEqual(self.read(row).weak_reference_loci, {})


class TestStrictWarningEndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory(prefix="rbceq2_weak_reference_")
        cls.addClassCleanup(directory.cleanup)
        cls.directory = Path(directory.name)
        cls.count = 0
        cls.db = Db(ref="GRCh38", df=prepare_db())
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)
        kn = {
            "KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]
        }
        relationships, group = sub_alleles_relationships(kn, "KN")
        cls.relationships = {group: relationships}

    def infer(self, rows, *flags):
        """Run rows through the production input path, collecting the log."""
        type(self).count += 1
        path = self.directory / f"sample{self.count}.vcf"
        path.write_text(HEADER + "".join("\t".join(r) + "\n" for r in rows))
        records = []
        sink = logger.add(
            lambda message: records.append(
                (message.record["level"].name, message.record["message"])
            ),
            level="DEBUG",
        )
        try:
            result = find_hits(
                self.db, path,
                args=parse_args(["--reference_genome", "GRCh38", "--HPAs", *flags]),
                allele_relationships=self.relationships,
                excluded=["RHD", "RHCE"], ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, numeric, alphanumeric, _, _ = result
        warnings = [text for level, text in records
                    if level == "WARNING" and WARNING in text]
        details = [text for level, text in records
                   if level == "DEBUG" and text.startswith("Weak reference blocks:")]
        return (genotypes, numeric, alphanumeric), warnings, details, path.stem

    def test_strict_warns_once_for_the_blood_group(self):
        _, warnings, details, sample = self.infer(
            [block(POSITION - 5, POSITION + 5, value="0/0:3:2")], "--strict"
        )
        self.assertEqual(len(warnings), 1)
        self.assertIn("Reference at 1 database position/s", warnings[0])
        self.assertIn(f"Sample: {sample}, BG: A4GALT.", warnings[0])
        self.assertIn("depth under 5 or genotype quality under 5", warnings[0])
        self.assertNotIn(str(POSITION), warnings[0])
        self.assertEqual(len(details), 1)
        self.assertIn(f"{LOCUS} depth=2 GQ=3", details[0])
        self.assertIn("BG: A4GALT", details[0])

    def test_several_loci_in_one_group_are_one_warning_with_a_count(self):
        _, warnings, details, _ = self.infer(
            [block(*STRETCH, value="0/0:3:2")], "--strict"
        )
        a4galt = [w for w in warnings if "BG: A4GALT." in w]
        self.assertEqual(len(a4galt), 1)
        expected = sum(
            STRETCH[0] <= pos <= STRETCH[1]
            for pos in self.db.loci_by_type["A4GALT"]["22"]
        )
        self.assertGreater(expected, 1)
        self.assertIn(f"Reference at {expected} database position/s", a4galt[0])
        self.assertEqual(
            details[[("BG: A4GALT" in d) for d in details].index(True)].count(
                "depth=2 GQ=3"), expected,
        )

    def test_default_mode_does_not_warn(self):
        _, warnings, details, _ = self.infer(
            [block(POSITION - 5, POSITION + 5, value="0/0:3:2")]
        )
        self.assertEqual(warnings, [])
        self.assertEqual(details, [])

    def test_strict_does_not_warn_about_a_well_supported_block(self):
        _, warnings, details, _ = self.infer(
            [block(POSITION - 5, POSITION + 5, value="0/0:30:20")], "--strict"
        )
        self.assertEqual(warnings, [])
        self.assertEqual(details, [])

    def test_strict_does_not_warn_about_an_uncalled_block(self):
        _, warnings, _, _ = self.infer(
            [block(POSITION - 5, POSITION + 5, value="./.:0:0")], "--strict"
        )
        self.assertEqual(warnings, [])

    def test_the_warning_changes_no_result(self):
        for flags in (("--strict",), ()):
            with self.subTest(flags=flags):
                weak = self.infer(
                    [block(POSITION - 5, POSITION + 5, value="0/0:3:2")], *flags
                )[0]
                strong = self.infer(
                    [block(POSITION - 5, POSITION + 5, value="0/0:30:20")], *flags
                )[0]
                self.assertEqual(weak, strong)
                self.assertEqual(weak[0]["A4GALT"], "A4GALT*01/A4GALT*01")


if __name__ == "__main__":
    unittest.main()
