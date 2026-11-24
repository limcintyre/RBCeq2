"""Strict mode warns where an uncalled locus left a blood group's result standing.

Strict refuses a reference slot only where the reference allele depends on an
uncalled locus. An uncalled locus that defines another allele refuses nothing, and
the group is reported from what was called. Under --strict a warning says so, once
per sample and blood group, with the number of such loci and not the loci. No
result changes. These synthetic rows are not caller output: they use the curated
A4GALT P1/P2 position, which the reference allele names, and the c.109A>G
modifier position, which it does not.
"""

import tempfile
import unittest
from pathlib import Path

from loguru import logger

from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
)
MODIFIER = 42693843
REFERENCE_LOCUS = 42717787
WARNING = "are uncalled and strict mode refused nothing because of them"
DETAIL = "Uncalled loci without a refusal:"
UNMODIFIED = "A4GALT*01/A4GALT*02"


def block(start, end, gt="0/0", filter_value="."):
    return (f"chr22\t{start}\t.\tN\t<NON_REF>\t0\t{filter_value}\tEND={end}"
            f"\tGT:GQ:MIN_DP\t{gt}:30:20\n")


def row(position, ref, alt, gt):
    return f"chr22\t{position}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ\t{gt}:30\n"


HET_ANTITHETICAL = row(REFERENCE_LOCUS, "C", "A,<NON_REF>", "0/1")


class TestStrictUncalledLocusWarning(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory(prefix="rbceq2_uncalled_locus_")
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
        path.write_text(HEADER + rows)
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
        _, genotypes, _, _, groups, _ = result
        warnings = [text for level, text in records
                    if level == "WARNING" and WARNING in text
                    and "BG: A4GALT." in text]
        details = [text for level, text in records
                   if level == "DEBUG" and text.startswith(DETAIL)
                   and "BG: A4GALT;" in text]
        refused = bool(groups["A4GALT"].filtered_out.get(
            "reference_fallback_blocked_by_no_data"))
        return genotypes["A4GALT"], warnings, details, refused, path.stem

    def test_an_uncalled_locus_of_another_allele_is_warned_about(self):
        rows = block(MODIFIER, MODIFIER, gt="./.") + HET_ANTITHETICAL
        genotype, warnings, details, refused, sample = self.infer(rows, "--strict")
        self.assertEqual(genotype, UNMODIFIED)
        self.assertFalse(refused)
        self.assertEqual(len(warnings), 1)
        self.assertTrue(warnings[0].startswith("1 database position/s " + WARNING))
        self.assertIn(f"Sample: {sample}, BG: A4GALT.", warnings[0])
        self.assertNotIn(str(MODIFIER), warnings[0])
        self.assertEqual(len(details), 1)
        self.assertIn(f"22:{MODIFIER}", details[0])

    def test_default_mode_does_not_warn(self):
        rows = block(MODIFIER, MODIFIER, gt="./.") + HET_ANTITHETICAL
        genotype, warnings, details, _, _ = self.infer(rows)
        self.assertEqual(genotype, UNMODIFIED)
        self.assertEqual(warnings, [])
        self.assertEqual(details, [])

    def test_a_called_reference_block_is_not_warned_about(self):
        rows = block(MODIFIER, MODIFIER, gt="0/0") + HET_ANTITHETICAL
        genotype, warnings, _, _, _ = self.infer(rows, "--strict")
        self.assertEqual(genotype, UNMODIFIED)
        self.assertEqual(warnings, [])

    def test_a_locus_behind_a_refusal_is_not_warned_about(self):
        """The result already shows an unnamed slot for it."""
        rows = block(REFERENCE_LOCUS, REFERENCE_LOCUS, gt="./.")
        genotype, warnings, details, refused, _ = self.infer(rows, "--strict")
        self.assertIn("Undetermined", genotype)
        self.assertTrue(refused)
        self.assertEqual(warnings, [])
        self.assertEqual(details, [])

    def test_only_the_loci_not_behind_the_refusal_are_counted(self):
        rows = (block(MODIFIER, MODIFIER, gt="./.")
                + block(REFERENCE_LOCUS, REFERENCE_LOCUS, gt="./."))
        genotype, warnings, details, refused, _ = self.infer(rows, "--strict")
        self.assertIn("Undetermined", genotype)
        self.assertTrue(refused)
        self.assertEqual(len(warnings), 1)
        self.assertTrue(warnings[0].startswith("1 database position/s "))
        self.assertIn(f"22:{MODIFIER}", details[0])
        self.assertNotIn(f"22:{REFERENCE_LOCUS}", details[0])

    def test_an_uncalled_ordinary_row_counts_too(self):
        rows = row(MODIFIER, "T", "C", "./.") + HET_ANTITHETICAL
        genotype, warnings, details, _, _ = self.infer(rows, "--strict")
        self.assertEqual(genotype, UNMODIFIED)
        self.assertEqual(len(warnings), 1)
        self.assertIn(f"22:{MODIFIER}", details[0])

    def test_a_reference_block_discarded_by_filter_counts_unless_filter_is_off(self):
        rows = (block(MODIFIER, MODIFIER, gt="0/0", filter_value="LowQual")
                + HET_ANTITHETICAL)
        self.assertEqual(len(self.infer(rows, "--strict")[1]), 1)
        self.assertEqual(self.infer(rows, "--strict", "--no_filter")[1], [])

    def test_several_loci_in_one_group_are_one_warning_with_a_count(self):
        stretch = (42692900, 42693842)
        expected = sum(
            stretch[0] <= pos <= stretch[1]
            for pos in self.db.loci_by_type["A4GALT"]["22"]
        )
        self.assertGreater(expected, 1)
        rows = block(*stretch, gt="./.") + HET_ANTITHETICAL
        _, warnings, details, _, _ = self.infer(rows, "--strict")
        self.assertEqual(len(warnings), 1)
        self.assertTrue(
            warnings[0].startswith(f"{expected} database position/s ")
        )
        self.assertEqual(details[0].count("22:"), expected)

    def test_the_warning_changes_no_result(self):
        uncalled = block(MODIFIER, MODIFIER, gt="./.") + HET_ANTITHETICAL
        absent = HET_ANTITHETICAL
        self.assertEqual(
            self.infer(uncalled, "--strict")[0], self.infer(absent, "--strict")[0]
        )
        self.assertEqual(self.infer(absent, "--strict")[1], [])


if __name__ == "__main__":
    unittest.main()
