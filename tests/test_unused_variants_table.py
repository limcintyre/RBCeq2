"""The optional unused-variants table, switched on by --unused_variants.

A fourth output table in the layout of the genotype and phenotype tables: one
row per sample, one column per blood group. A cell lists the called variants at
that blood group's database positions that the variant pool does not hold, each
written as the debug trace writes it under 'Vars_unused:' with its FILTER value
added:

    22:42693843_T_C : c.109A>G : Heterozygous : LowQual

The table is off by default and must never change the three existing tables.
The inputs here are synthetic rows at two curated A4GALT positions; they are not
caller output.
"""

import tempfile
import unittest
from pathlib import Path

import pandas as pd

from rbceq2.core_logic.alleles import BloodGroup
from rbceq2.core_logic.constants import (
    GENOMIC_TO_TRANSCRIPT_GRCh37,
    GENOMIC_TO_TRANSCRIPT_GRCh38,
)
from rbceq2.core_logic.utils import (
    Zygosity,
    collapse_variant,
    sub_alleles_relationships,
)
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.IO.record_data import (
    format_unused_variants,
    save_df,
    unused_variants_row,
)
from rbceq2.main import find_hits, parse_args

HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
)
MODIFIER = "22:42693843_T_C"  # c.109A>G, a database variant
NOVEL = "22:42693843_T_G"  # same position, a change the database does not define


def row(alt, filter_value="PASS", gt="0/1", position=42693843, ref="T"):
    """One called row on chromosome 22."""
    return f"chr22\t{position}\t.\t{ref}\t{alt}\t50\t{filter_value}\t.\tGT\t{gt}\n"


ANTITHETICAL_ROW = row("A", position=42717787, ref="C")


def group(unused, filters=None):
    """A blood group holding only unused variants: token -> zygosity."""
    bg = BloodGroup(type="A4GALT", alleles={}, sample="sample")
    bg.unused_pool = dict(unused)
    bg.unused_pool_filters = dict(filters or {})
    return bg


class TestFlag(unittest.TestCase):
    """The table is asked for by name and is off otherwise."""

    def test_off_by_default(self):
        args = parse_args(["--reference_genome", "GRCh38"])
        self.assertFalse(args.unused_variants)

    def test_switched_on(self):
        args = parse_args(["--reference_genome", "GRCh38", "--unused_variants"])
        self.assertTrue(args.unused_variants)

    def test_independent_of_debug(self):
        args = parse_args(["--reference_genome", "GRCh38", "--unused_variants"])
        self.assertFalse(args.debug)


class TestCell(unittest.TestCase):
    """One cell: the entries of one blood group of one sample."""

    def test_entry_is_the_debug_line_and_its_filter(self):
        bg = group({MODIFIER: Zygosity.HET}, {MODIFIER: "LowQual"})
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_C : c.109A>G : Heterozygous : LowQual",
        )

    def test_change_without_a_coding_annotation(self):
        bg = group({NOVEL: Zygosity.HOM}, {NOVEL: "PASS"})
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_G : (None) : Homozygous : PASS",
        )

    def test_uncalled_position_is_left_out(self):
        placeholder = "22:42693843_T_<NON_REF>"
        bg = group(
            {placeholder: Zygosity.NO_DATA, MODIFIER: Zygosity.HET},
            {placeholder: ".", MODIFIER: "PASS"},
        )
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_C : c.109A>G : Heterozygous : PASS",
        )

    def test_uncalled_is_decided_by_zygosity_not_spelling(self):
        """An uncalled ordinary row is left out; a called placeholder is kept."""
        placeholder = "22:42693843_T_<NON_REF>"
        bg = group(
            {NOVEL: Zygosity.NO_DATA, placeholder: Zygosity.HET},
            {NOVEL: "PASS", placeholder: "PASS"},
        )
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_<NON_REF> : (None) : Heterozygous : PASS",
        )

    def test_only_uncalled_positions_gives_an_empty_cell(self):
        bg = group({"22:42693843_T_<NON_REF>": Zygosity.NO_DATA})
        self.assertEqual(format_unused_variants(bg, "GRCh38"), "")

    def test_nothing_unused_gives_an_empty_cell(self):
        self.assertEqual(format_unused_variants(group({}), "GRCh38"), "")

    def test_entries_are_in_debug_trace_order_and_comma_joined(self):
        """Sorted by the full token, whatever order the pool was filled in."""
        tokens = [NOVEL, "22:42717787_C_A", MODIFIER, "22:42693843_T_A"]
        expected = ",".join(
            [
                "22:42693843_T_A : (None) : Heterozygous : PASS",
                "22:42693843_T_C : c.109A>G : Heterozygous : PASS",
                "22:42693843_T_G : (None) : Heterozygous : PASS",
                "22:42717787_C_A : "
                f"{GENOMIC_TO_TRANSCRIPT_GRCh38['22:42717787_C_A']}"
                " : Heterozygous : PASS",
            ]
        )
        for order in (tokens, tokens[::-1]):
            with self.subTest(first=order[0]):
                bg = group(
                    {token: Zygosity.HET for token in order},
                    {token: "PASS" for token in order},
                )
                self.assertEqual(format_unused_variants(bg, "GRCh38"), expected)

    def test_reference_token_is_not_listed(self):
        """It states the reference at a position, not a variant the sample has."""
        for token in ("18:45739554_ref", "4:143997559_ref"):
            for zygosity in (Zygosity.HOM, Zygosity.HET, Zygosity.HEM):
                with self.subTest(token=token, zygosity=zygosity):
                    bg = group(
                        {token: zygosity}, {token: "not read - reference token"}
                    )
                    self.assertEqual(format_unused_variants(bg, "GRCh38"), "")

    def test_reference_token_does_not_hide_a_variant_beside_it(self):
        reference = "22:42693843_ref"
        bg = group(
            {reference: Zygosity.HET, MODIFIER: Zygosity.HET},
            {reference: "not read - reference token", MODIFIER: "PASS"},
        )
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_C : c.109A>G : Heterozygous : PASS",
        )

    def test_long_allele_is_collapsed_as_in_the_trace(self):
        token = "22:42693843_T" + "A" * 30 + "_T"
        bg = group({token: Zygosity.HET}, {token: "PASS"})
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_del_30 : (None) : Heterozygous : PASS",
        )

    def test_comma_in_a_filter_value_is_encoded(self):
        bg = group({NOVEL: Zygosity.HOM}, {NOVEL: "q10,x;s50"})
        cell = format_unused_variants(bg, "GRCh38")
        self.assertEqual(cell, "22:42693843_T_G : (None) : Homozygous : q10%2Cx;s50")
        self.assertNotIn(",", cell)

    def test_unread_genotype_is_kept_as_the_input_wrote_it(self):
        bg = group({NOVEL: "1/2"}, {NOVEL: "PASS"})
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_G : (None) : 1/2 : PASS",
        )

    def test_missing_filter_is_a_dot(self):
        bg = group({NOVEL: Zygosity.HET})
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            "22:42693843_T_G : (None) : Heterozygous : .",
        )

    def test_coding_annotation_follows_the_build(self):
        token = next(
            key
            for key in sorted(GENOMIC_TO_TRANSCRIPT_GRCh37)
            if key not in GENOMIC_TO_TRANSCRIPT_GRCh38
            and not key.endswith("_ref")
            and collapse_variant(key) == key
        )
        bg = group({token: Zygosity.HET}, {token: "PASS"})
        coding = GENOMIC_TO_TRANSCRIPT_GRCh37[token]
        self.assertEqual(
            format_unused_variants(bg, "GRCh37"),
            f"{token} : {coding} : Heterozygous : PASS",
        )
        self.assertEqual(
            format_unused_variants(bg, "GRCh38"),
            f"{token} : (None) : Heterozygous : PASS",
        )

    def test_the_cell_does_not_change_the_group(self):
        bg = group({NOVEL: Zygosity.NO_DATA, MODIFIER: Zygosity.HET})
        before = dict(bg.unused_pool), dict(bg.unused_pool_filters)
        format_unused_variants(bg, "GRCh38")
        self.assertEqual((bg.unused_pool, bg.unused_pool_filters), before)


class TestSeparatorsAreSafe(unittest.TestCase):
    """What the comma-joined cell relies on, checked against the curated maps."""

    def test_no_coding_annotation_or_token_holds_a_separator(self):
        for name, mapping in (
            ("GRCh37", GENOMIC_TO_TRANSCRIPT_GRCh37),
            ("GRCh38", GENOMIC_TO_TRANSCRIPT_GRCh38),
        ):
            for token, coding in mapping.items():
                for text in (token, coding):
                    with self.subTest(build=name, text=text):
                        self.assertNotIn(",", text)
                        self.assertNotIn("\t", text)
                        self.assertNotIn(" : ", text)

    def test_no_zygosity_value_holds_a_separator(self):
        values = [
            Zygosity.HOM, Zygosity.HET, Zygosity.HEM,
            Zygosity.NO_DATA, Zygosity.NO_COPIES,
        ]
        for value in values:
            with self.subTest(value=value):
                self.assertNotIn(",", value)
                self.assertNotIn(" : ", value)


class TestRowAndFile(unittest.TestCase):
    """One row per sample, and the file layout of the other tables."""

    def test_every_blood_group_gets_a_cell(self):
        groups = {
            "A4GALT": group({MODIFIER: Zygosity.HET}, {MODIFIER: "PASS"}),
            "ABO": group({}),
        }
        self.assertEqual(
            unused_variants_row(groups, "GRCh38"),
            {
                "A4GALT": "22:42693843_T_C : c.109A>G : Heterozygous : PASS",
                "ABO": "",
            },
        )

    def test_file_lines_up_with_the_genotype_table(self):
        """Same header cell, columns and row order; cells written unquoted."""
        entry = "22:42693843_T_C : c.109A>G : Heterozygous : PASS"
        both = f"{entry},22:42693843_T_G : (None) : Homozygous : q10%2Cx"
        genotypes = {
            "sample_b": {"KN": "KN*01/KN*01", "A4GALT": "A4GALT*01/A4GALT*01"},
            "sample_a": {"KN": "KN*01/KN*01", "A4GALT": "A4GALT*01/A4GALT*02"},
        }
        unused = {
            "sample_b": {"KN": "", "A4GALT": both},
            "sample_a": {"KN": "", "A4GALT": entry},
        }
        with tempfile.TemporaryDirectory(prefix="rbceq2_unused_") as directory:
            paths = []
            for name, table in (("geno", genotypes), ("unused_variants", unused)):
                path = Path(directory) / f"result_{name}.tsv"
                frame = pd.DataFrame.from_dict(table, orient="index").sort_index()
                save_df(frame, str(path), "run-identifier")
                paths.append(path.read_text().splitlines())
        geno_lines, unused_lines = paths
        self.assertEqual(unused_lines[0], "UUID: run-identifier\tA4GALT\tKN")
        self.assertEqual(unused_lines[0], geno_lines[0])
        self.assertEqual(
            [line.split("\t")[0] for line in unused_lines],
            [line.split("\t")[0] for line in geno_lines],
        )
        self.assertEqual(unused_lines[1], f"sample_a\t{entry}\t")
        self.assertEqual(unused_lines[2], f"sample_b\t{both}\t")


class TestPipeline(unittest.TestCase):
    """The collector runs for the flag alone and changes no result."""

    @classmethod
    def setUpClass(cls):
        """Load the curated database once and own a folder for the inputs."""
        directory = tempfile.TemporaryDirectory(prefix="rbceq2_unused_")
        cls.addClassCleanup(directory.cleanup)
        cls.directory = Path(directory.name)
        cls.count = 0
        cls.db = Db(ref="GRCh38", df=prepare_db())
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)
        kn = {
            "KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]
        }
        relationships, name = sub_alleles_relationships(kn, "KN")
        cls.relationships = {name: relationships}

    def infer(self, rows, *flags):
        """Read a file through the production input path."""
        type(self).count += 1
        path = self.directory / f"sample{self.count}.vcf"
        path.write_text(HEADER + rows)
        return find_hits(
            self.db, path,
            args=parse_args(["--reference_genome", "GRCh38", "--HPAs", *flags]),
            allele_relationships=self.relationships,
            excluded=["RHD", "RHCE"], ant_mapping=self.ant_mapping,
        )

    def cell(self, rows, *flags):
        """The A4GALT cell the table would hold for these rows."""
        groups = self.infer(rows, *flags)[4]
        return unused_variants_row(groups, "GRCh38")["A4GALT"]

    def test_flag_alone_lists_a_variant_removed_by_filter(self):
        """A database variant failing FILTER, in a group that has a result."""
        rows = row("C", "LowQual") + ANTITHETICAL_ROW
        self.assertEqual(
            self.cell(rows, "--unused_variants"),
            "22:42693843_T_C : c.109A>G : Heterozygous : LowQual",
        )

    def test_flag_alone_lists_a_change_the_database_does_not_define(self):
        """The group gets its reference result late; it is collected too."""
        result = self.infer(row("G"), "--unused_variants")
        self.assertEqual(result[1]["A4GALT"], "A4GALT*01/A4GALT*01")
        self.assertEqual(
            unused_variants_row(result[4], "GRCh38")["A4GALT"],
            "22:42693843_T_G : (None) : Heterozygous : PASS",
        )

    def test_both_alternates_of_one_row_are_listed(self):
        self.assertEqual(
            self.cell(row("G,A", gt="1/2"), "--unused_variants"),
            "22:42693843_T_A : (None) : Heterozygous : PASS,"
            "22:42693843_T_G : (None) : Heterozygous : PASS",
        )

    def test_uncalled_row_is_not_listed(self):
        self.assertEqual(self.cell(row("G", gt="./."), "--unused_variants"), "")

    def test_reference_block_placeholder_is_not_listed(self):
        """An uncalled reference-confidence block over the position."""
        block = (
            "chr22\t42693800\t.\tN\t<NON_REF>\t0\t.\tEND=42693900"
            "\tGT:GQ:MIN_DP\t./.:0:0\n"
        )
        result = self.infer(block, "--unused_variants")
        self.assertIn(
            Zygosity.NO_DATA, result[4]["A4GALT"].unused_pool.values()
        )
        self.assertEqual(unused_variants_row(result[4], "GRCh38")["A4GALT"], "")

    def test_reference_token_in_the_pool_is_not_listed(self):
        """GYPB is given a reference token that no allele uses."""
        groups = self.infer(row("G"), "--unused_variants")[4]
        self.assertEqual(
            groups["GYPB"].unused_pool, {"4:143997559_ref": Zygosity.HOM}
        )
        cells = unused_variants_row(groups, "GRCh38")
        self.assertEqual(cells["GYPB"], "")
        self.assertNotIn("_ref", "".join(cells.values()))

    def test_without_either_flag_nothing_is_collected(self):
        groups = self.infer(row("C", "LowQual") + ANTITHETICAL_ROW)[4]
        self.assertTrue(all(not bg.unused_pool for bg in groups.values()))
        self.assertTrue(all(not bg.unused_pool_filters for bg in groups.values()))

    def test_flag_and_debug_collect_the_same(self):
        rows = row("C", "LowQual") + ANTITHETICAL_ROW + row("G", position=42693844)
        with_flag = unused_variants_row(
            self.infer(rows, "--unused_variants")[4], "GRCh38"
        )
        with_debug = unused_variants_row(self.infer(rows, "--debug")[4], "GRCh38")
        self.assertEqual(with_flag, with_debug)

    def test_results_are_the_same_with_and_without_the_flag(self):
        """Genotype and both phenotype rows, every blood group, four inputs."""
        inputs = {
            "removed by filter": row("C", "LowQual") + ANTITHETICAL_ROW,
            "undefined change": row("G"),
            "uncalled": row("G", gt="./."),
            "used variants only": row("C") + ANTITHETICAL_ROW,
        }
        for name, rows in inputs.items():
            for mode in ((), ("--strict",), ("--phased",)):
                with self.subTest(input=name, mode=mode):
                    without = self.infer(rows, *mode)
                    with_flag = self.infer(rows, *mode, "--unused_variants")
                    self.assertEqual(without[1], with_flag[1])
                    self.assertEqual(without[2], with_flag[2])
                    self.assertEqual(without[3], with_flag[3])

    def test_same_input_gives_the_same_row(self):
        rows = row("G,A", gt="1/2") + ANTITHETICAL_ROW
        first = unused_variants_row(
            self.infer(rows, "--unused_variants")[4], "GRCh38"
        )
        second = unused_variants_row(
            self.infer(rows, "--unused_variants")[4], "GRCh38"
        )
        self.assertEqual(first, second)
        self.assertEqual(list(first), list(second))


if __name__ == "__main__":
    unittest.main()
