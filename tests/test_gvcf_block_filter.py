"""A FILTER value on a reference block is acted on.

A reference block whose FILTER doubts this sample's call does not establish
reference at the database loci it covers. It is read exactly as a block the
caller wrote as uncalled: default inference still falls back to reference and
strict inference refuses a reference slot that depends on it. These synthetic
rows are not caller output. The locus is the curated A4GALT P1/P2 position,
which the reference allele A4GALT*01 names as reference.
"""

import tempfile
import unittest
from pathlib import Path

import pandas as pd
from loguru import logger

from rbceq2.core_logic.constants import AlleleState
from rbceq2.core_logic.data_procesing import explicit_no_data_loci
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.IO.vcf import VCF
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
           "FORMAT", "SAMPLE"]
HEADER = "##fileformat=VCFv4.2\n#" + "\t".join(COLUMNS) + "\n"
POSITION = 42717787
LOCUS = f"22:{POSITION}"
NO_DATA_TOKEN = f"{LOCUS}_N_<NON_REF>"
REFERENCE_PAIR = "A4GALT*01/A4GALT*01"

KEEPING = (".", "PASS", "RefCall", "LowMLSQ", "RefCall;LowMLSQ")
DISCARDING = ("LowQual", "LowGQ", "RefCall;LowQual")


def block_row(filter_value, gt="0/0", placeholder="<NON_REF>"):
    """One reference block covering the locus from 87 bases before it."""
    return ["chr22", str(POSITION - 87), ".", "N", placeholder, "0",
            filter_value, f"END={POSITION + 100}", "GT:GQ:MIN_DP",
            f"{gt}:3:2"]


class TestBlockFilterAtTheVcfLayer(unittest.TestCase):
    """The projection of a doubted reference block is a missing genotype."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())

    def read(self, filter_value, gt="0/0", no_filter=False,
             placeholder="<NON_REF>"):
        frame = pd.DataFrame(
            [block_row(filter_value, gt, placeholder)], columns=COLUMNS
        )
        return VCF(
            [frame], self.db.lane_variants, self.db.unique_variants, "sample",
            "GRCh38", no_filter=no_filter,
        )

    def test_a_doubted_reference_block_is_read_as_uncalled(self):
        for filter_value in DISCARDING:
            for gt, missing in (("0/0", "./."), ("0|0", ".|."), ("0", ".")):
                with self.subTest(filter_value=filter_value, gt=gt):
                    vcf = self.read(filter_value, gt)
                    self.assertEqual(vcf.variants[NO_DATA_TOKEN]["GT"], missing)
                    self.assertIn(LOCUS, explicit_no_data_loci(vcf))
                    row = vcf.df.loc[vcf.df["variant"] == NO_DATA_TOKEN].iloc[0]
                    self.assertEqual(row["FILTER"], filter_value)
                    self.assertEqual(row["SAMPLE"], f"{missing}:3:2")

    def test_it_reads_exactly_as_an_uncalled_block(self):
        doubted = self.read("LowQual", "0/0")
        uncalled = self.read(".", "./.")
        self.assertEqual(
            doubted.variants[NO_DATA_TOKEN]["GT"],
            uncalled.variants[NO_DATA_TOKEN]["GT"],
        )
        self.assertEqual(
            explicit_no_data_loci(doubted), explicit_no_data_loci(uncalled)
        )
        self.assertEqual(doubted.loci, uncalled.loci)

    def test_a_block_the_caller_did_not_doubt_stays_reference(self):
        for filter_value in KEEPING:
            with self.subTest(filter_value=filter_value):
                vcf = self.read(filter_value)
                self.assertNotIn(NO_DATA_TOKEN, vcf.variants)
                self.assertNotIn(LOCUS, explicit_no_data_loci(vcf))

    def test_both_placeholder_spellings(self):
        vcf = self.read("LowQual", placeholder="<*>")
        self.assertIn(LOCUS, explicit_no_data_loci(vcf))

    def test_nothing_is_discarded_when_filter_is_ignored(self):
        for filter_value in DISCARDING + ("NotInTheTable",):
            with self.subTest(filter_value=filter_value):
                vcf = self.read(filter_value, no_filter=True)
                self.assertNotIn(NO_DATA_TOKEN, vcf.variants)

    def test_the_native_row_is_kept_unchanged_for_audit(self):
        vcf = self.read("LowQual")
        self.assertEqual(len(vcf.gvcf_block_sources), 1)
        self.assertEqual(vcf.gvcf_block_sources[0]["SAMPLE"], "0/0:3:2")
        self.assertEqual(vcf.gvcf_block_sources[0]["FILTER"], "LowQual")

    def test_an_uncalled_block_is_unchanged_by_its_filter(self):
        for filter_value in (".", "LowQual"):
            with self.subTest(filter_value=filter_value):
                vcf = self.read(filter_value, "./.")
                self.assertEqual(vcf.variants[NO_DATA_TOKEN]["GT"], "./.")

    def test_an_unrecognised_value_discards_and_is_named(self):
        messages = []
        sink = logger.add(messages.append, level="WARNING", format="{message}")
        try:
            vcf = self.read("NotInTheTable")
        finally:
            logger.remove(sink)
        self.assertIn(LOCUS, explicit_no_data_loci(vcf))
        named = [m for m in messages if "NotInTheTable" in m]
        self.assertEqual(len(named), 1)
        self.assertIn("reference block", named[0])
        self.assertIn("filter_values.tsv", named[0])

    def test_a_recognised_value_is_not_warned_about(self):
        messages = []
        sink = logger.add(messages.append, level="WARNING", format="{message}")
        try:
            self.read("LowQual")
            self.read("RefCall")
        finally:
            logger.remove(sink)
        self.assertEqual([m for m in messages if "filter_values" in m], [])


class TestBlockFilterEndToEnd(unittest.TestCase):
    """Default and strict inference treat it as they treat an uncalled block."""

    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory(prefix="rbceq2_block_filter_")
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

    def infer(self, filter_value, gt, *flags):
        """Run one block through the production input path; return A4GALT."""
        type(self).count += 1
        path = self.directory / f"sample{self.count}.vcf"
        path.write_text(HEADER + "\t".join(block_row(filter_value, gt)) + "\n")
        result = find_hits(
            self.db, path,
            args=parse_args(["--reference_genome", "GRCh38", "--HPAs", *flags]),
            allele_relationships=self.relationships,
            excluded=["RHD", "RHCE"], ant_mapping=self.ant_mapping,
        )
        _, genotypes, numeric, alphanumeric, groups, _ = result
        group = groups["A4GALT"]
        kept = sorted(
            "/".join(pair.genotypes)
            for pair in group.alleles[AlleleState.NORMAL] or []
        )
        removed = {
            reason: sorted(
                "/".join(item.genotypes) if hasattr(item, "genotypes")
                else item.genotype
                for item in items
            )
            for reason, items in group.filtered_out.items() if items
        }
        return (
            genotypes["A4GALT"], numeric["A4GALT"], alphanumeric["A4GALT"],
            kept, removed,
        )

    def test_a_block_not_doubted_is_a_reference_call_in_both_modes(self):
        for filter_value in KEEPING:
            for flags in ((), ("--strict",)):
                with self.subTest(filter_value=filter_value, flags=flags):
                    actual = self.infer(filter_value, "0/0", *flags)
                    self.assertEqual(actual[0], REFERENCE_PAIR)
                    self.assertEqual(actual[4], {})

    def test_default_still_falls_back_to_reference(self):
        for filter_value in DISCARDING:
            with self.subTest(filter_value=filter_value):
                actual = self.infer(filter_value, "0/0")
                self.assertEqual(actual[0], REFERENCE_PAIR)
                self.assertEqual(actual, self.infer(".", "./."))

    def test_strict_refuses_the_reference_it_does_not_establish(self):
        uncalled = self.infer(".", "./.", "--strict")
        self.assertIn("Undetermined", uncalled[0])
        self.assertIn("reference_fallback_blocked_by_no_data", uncalled[4])
        for filter_value in DISCARDING:
            with self.subTest(filter_value=filter_value):
                self.assertEqual(
                    self.infer(filter_value, "0/0", "--strict"), uncalled
                )

    def test_ignoring_filter_restores_the_reference_call(self):
        for flags in (("--no_filter",), ("--no_filter", "--strict")):
            with self.subTest(flags=flags):
                actual = self.infer("LowQual", "0/0", *flags)
                self.assertEqual(actual[0], REFERENCE_PAIR)
                self.assertEqual(actual, self.infer(".", "0/0", *flags))


if __name__ == "__main__":
    unittest.main()
