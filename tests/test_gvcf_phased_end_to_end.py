"""Run a phased gVCF through the whole pipeline with --phased.

A reference-confidence file states the same calls as an ordinary file, with
reference blocks between its variant rows and a placeholder alternate beside each
called allele. Phase read from it must therefore place alleles exactly as the
ordinary file's phase does. These synthetic files are not caller output: they
use two curated A4GALT variants, the c.109A>G modifier and the P1/P2
antithetical variant, whose placement is decided by phase and by nothing else.
"""

import gzip
import tempfile
import unittest
from pathlib import Path

from rbceq2.core_logic.constants import AlleleState
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
)
MODIFIER = (42693843, "T", "C")
ANTITHETICAL = (42717787, "C", "A")
FIRST_BASE, LAST_BASE = 42692900, 42718300

MODIFIED_ALTERNATE = "A4GALT*01/A4GALT*02.02"
MODIFIED_REFERENCE = "A4GALT*01.02/A4GALT*02"
UNMODIFIED = "A4GALT*01/A4GALT*02"
EITHER_PLACEMENT = {MODIFIED_ALTERNATE, MODIFIED_REFERENCE}

# name: (modifier GT, antithetical GT, modifier PS, antithetical PS, expected)
# A phase set of None leaves PS out of FORMAT altogether.
SCENARIOS = {
    "cis": ("0|1", "0|1", "10", "10", {MODIFIED_ALTERNATE}),
    "trans": ("0|1", "1|0", "10", "10", {MODIFIED_REFERENCE}),
    "unphased": ("0/1", "0/1", None, None, EITHER_PLACEMENT),
    "bar without a phase set": ("0|1", "0|1", None, None, EITHER_PLACEMENT),
    "bar with an unknown phase set": ("0|1", "0|1", ".", ".", EITHER_PLACEMENT),
    "two phase sets": ("0|1", "0|1", "10", "20", EITHER_PLACEMENT),
    "homozygous modifier": (
        "1/1", "0|1", None, "10", {"A4GALT*01.02/A4GALT*02.02"}
    ),
}


class TestPhasedGvcfEndToEnd(unittest.TestCase):
    """Phase in a gVCF places alleles as the same phase in an ordinary file."""

    @classmethod
    def setUpClass(cls):
        """Load the curated database once and own a folder for the inputs."""
        directory = tempfile.TemporaryDirectory(prefix="rbceq2_phased_gvcf_")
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

    @staticmethod
    def sample_fields(gt, phase_set):
        """Return FORMAT and sample value, with PS only when one is given."""
        if phase_set is None:
            return "GT:GQ", f"{gt}:30"
        return "GT:GQ:PS", f"{gt}:30:{phase_set}"

    def variant_row(self, variant, gt, phase_set, placeholder, first):
        """Write one called row, as an ordinary row or beside a placeholder."""
        position, ref, alt = variant
        if placeholder is not None:
            if first:
                alt = f"{placeholder},{alt}"
                gt = gt.replace("1", "2")
            else:
                alt = f"{alt},{placeholder}"
        fmt, value = self.sample_fields(gt, phase_set)
        return f"chr22\t{position}\t.\t{ref}\t{alt}\t50\tPASS\t.\t{fmt}\t{value}\n"

    @staticmethod
    def block(start, end, placeholder, gt="0/0", phase_set=None):
        """Write one reference block covering start to end inclusive."""
        fmt, value = "GT:GQ:MIN_DP", f"{gt}:30:20"
        if phase_set is not None:
            fmt, value = fmt + ":PS", f"{value}:{phase_set}"
        return (
            f"chr22\t{start}\t.\tN\t{placeholder}\t0\t.\tEND={end}"
            f"\t{fmt}\t{value}\n"
        )

    def ordinary_file(self, scenario):
        """The two called rows and nothing else."""
        modifier_gt, antithetical_gt, modifier_ps, antithetical_ps, _ = scenario
        return (
            self.variant_row(MODIFIER, modifier_gt, modifier_ps, None, False)
            + self.variant_row(
                ANTITHETICAL, antithetical_gt, antithetical_ps, None, False
            )
        )

    def gvcf_file(self, scenario, placeholder="<NON_REF>", first=False,
                  block_gt="0/0", block_ps=None, modifier_block_gt=None):
        """The same calls with blocks tiling every base between them.

        Args:
            scenario: A SCENARIOS value.
            placeholder: The placeholder alternate spelling.
            first: Whether the placeholder is listed before the called allele.
            block_gt: Genotype written on every reference block.
            block_ps: Phase set written on every reference block, if any.
            modifier_block_gt: When given, the modifier is not a called row
                but a one-base block with this genotype.
        """
        modifier_gt, antithetical_gt, modifier_ps, antithetical_ps, _ = scenario
        text = self.block(
            FIRST_BASE, MODIFIER[0] - 1, placeholder, block_gt, block_ps
        )
        if modifier_block_gt is None:
            text += self.variant_row(
                MODIFIER, modifier_gt, modifier_ps, placeholder, first
            )
        else:
            text += self.block(
                MODIFIER[0], MODIFIER[0], placeholder, modifier_block_gt,
                block_ps,
            )
        text += self.block(
            MODIFIER[0] + 1, ANTITHETICAL[0] - 1, placeholder, block_gt, block_ps
        )
        text += self.variant_row(
            ANTITHETICAL, antithetical_gt, antithetical_ps, placeholder, first
        )
        text += self.block(
            ANTITHETICAL[0] + 1, LAST_BASE, placeholder, block_gt, block_ps
        )
        return text

    def infer(self, rows, *flags, compressed=False):
        """Read a file through the production input path and return A4GALT.

        Returns:
            Genotype set, numeric phenotype, alphanumeric phenotype, the pairs
            kept, and every named exclusion with what it removed.
        """
        type(self).count += 1
        name = f"sample{self.count}.vcf" + (".gz" if compressed else "")
        path = self.directory / name
        opener = gzip.open if compressed else open
        with opener(path, "wt") as handle:
            handle.write(HEADER + rows)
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
            set(genotypes["A4GALT"].split(",")), numeric["A4GALT"],
            alphanumeric["A4GALT"], kept, removed,
        )

    def test_phase_places_the_modifier(self):
        """Each phase scenario gives its expected pair or pairs."""
        for name, scenario in SCENARIOS.items():
            with self.subTest(scenario=name):
                actual = self.infer(self.gvcf_file(scenario), "--phased")
                self.assertEqual(actual[0], scenario[4])
                self.assertEqual(set(actual[3]), scenario[4])
                self.assertEqual(actual[2], "P1+,Pk+")

    def test_phased_exclusions_are_named(self):
        """Cis and trans remove the unmodified pair by the phased filter."""
        for name in ("cis", "trans"):
            with self.subTest(scenario=name):
                actual = self.infer(self.gvcf_file(SCENARIOS[name]), "--phased")
                self.assertIn(
                    UNMODIFIED, actual[4]["filter_impossible_alleles_phased"]
                )
                self.assertIn("remove_unphased", actual[4])

    def test_matches_the_ordinary_phased_file(self):
        """Genotype, phenotypes, pairs and exclusions equal the ordinary file's.

        Cis and trans are read in every spelling; the other scenarios in the
        plain spelling and with phased blocks.
        """
        for name, scenario in SCENARIOS.items():
            expected = self.infer(self.ordinary_file(scenario), "--phased")
            every_spelling = name in ("cis", "trans")
            for placeholder in ("<NON_REF>", "<*>") if every_spelling else (
                "<NON_REF>",
            ):
                for first in (False, True) if every_spelling else (False,):
                    for block_gt, block_ps in (("0/0", None), ("0|0", "10")):
                        with self.subTest(
                            scenario=name, placeholder=placeholder,
                            first=first, block_gt=block_gt,
                        ):
                            actual = self.infer(
                                self.gvcf_file(
                                    scenario, placeholder, first, block_gt,
                                    block_ps,
                                ),
                                "--phased",
                            )
                            self.assertEqual(actual, expected)

    def test_compressed_input_reads_the_same(self):
        rows = self.gvcf_file(SCENARIOS["cis"])
        self.assertEqual(
            self.infer(rows, "--phased", compressed=True),
            self.infer(rows, "--phased"),
        )

    def test_phase_is_not_used_without_the_flag(self):
        """Without --phased a phased gVCF leaves both placements, as ordinary."""
        for name in ("cis", "trans"):
            with self.subTest(scenario=name):
                scenario = SCENARIOS[name]
                actual = self.infer(self.gvcf_file(scenario))
                self.assertEqual(actual[0], EITHER_PLACEMENT)
                self.assertEqual(actual, self.infer(self.ordinary_file(scenario)))

    def test_phase_on_a_block_joins_nothing(self):
        """A phase set on reference blocks does not phase unphased calls."""
        actual = self.infer(
            self.gvcf_file(SCENARIOS["unphased"], block_gt="0|0", block_ps="10"),
            "--phased",
        )
        self.assertEqual(actual[0], EITHER_PLACEMENT)

    def test_reference_block_over_the_modifier(self):
        """A reference block at the modifier is a measured reference call."""
        scenario = (None, "0|1", None, "10", {UNMODIFIED})
        for block_gt, block_ps in (("0/0", None), ("0|0", "10")):
            for flags in (("--phased",), ("--phased", "--strict"), ()):
                with self.subTest(block_gt=block_gt, flags=flags):
                    actual = self.infer(
                        self.gvcf_file(
                            scenario, block_gt=block_gt, block_ps=block_ps,
                            modifier_block_gt=block_gt,
                        ),
                        *flags,
                    )
                    self.assertEqual(actual[0], {UNMODIFIED})
                    self.assertEqual(actual[3], [UNMODIFIED])
                    self.assertEqual(actual[4], {})


if __name__ == "__main__":
    unittest.main()
