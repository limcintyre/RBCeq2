"""Coding exons: the file shipped beside the database, and its loader.

The database writes a large event as a position and a size, and those start and
end at coding exons. The first half reads the shipped file and looks at the
exons that named definitions and the rows of named samples hold. The second half
tests what the loader refuses, on made-up files.

Nothing here goes through the matcher: the table is read and not yet used.

A stretch is given as its first and last base. For a row that is the base after
its position to its end; for a definition written as a size, the base after the
token's position and as many bases as the size.

Inputs are named by kind: long reads on aligner A, long reads on aligner B
(linear).
"""

import re
import unittest

from rbceq2.core_logic.large_variants import (
    EXON_COLUMNS,
    CodingExon,
    CodingExons,
    CodingExonsFileError,
    load_coding_exons,
    load_db_defs,
    parse_coding_exons,
)
from rbceq2.db.db import prepare_db

BUILDS = ("GRCh37", "GRCh38")

# Definitions written as a size that hold no coding exon of any gene in the
# table, in both builds. A change here means the database has a new such
# definition, or the table needs the genes around one.
NO_CODING_EXON = {
    "A4GALT*N.01",
    "A4GALT*N.02",
    "A4GALT*N.03",
    "ABCC1*01N.01",
    "GYPB*04N.06",
}
# The GRCh37 token of this definition (143832512_del_224kb) holds no glycophorin
# exon on GRCh37, while its GRCh38 token holds GYPE 1 to 3 and GYPB 1 to 5.
# Reported to the maintainer on 10 December 2026; left out of the comparison of
# the two builds until the database is looked at.
BUILDS_DISAGREE = {"GYPB*05N.05"}


def written_as_a_size(token):
    return re.search(r"_(del|ins|dup)_", token, re.I) is not None


def by_gene(exons):
    """{gene: [numbers, ascending]} of what ``touched`` gave."""
    found = {}
    for exon in exons:
        found.setdefault(exon.gene, []).append(exon.number)
    return {gene: sorted(numbers) for gene, numbers in found.items()}


def numbered(first, last):
    return list(range(first, last + 1))


class ShippedTable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        database = prepare_db()
        cls.exons = {build: load_coding_exons(build) for build in BUILDS}
        cls.defs = {
            build: [
                d
                for d in load_db_defs(database, svtoken_col=build)
                if written_as_a_size(d.raw)
            ]
            for build in BUILDS
        }

    def of_token(self, build, d):
        return by_gene(self.exons[build].touched(d.chrom, d.pos + 1, d.pos + d.length))

    def of_definition(self, build, allele):
        """Exons of an allele that has one token written as a size."""
        found = [d for d in self.defs[build] if d.id == allele]
        self.assertEqual(len(found), 1, f"{allele} in {build}")
        return self.of_token(build, found[0])

    def of_every_token(self, build):
        """{allele: [(kind, size, exons)]}; an allele of a pair has two tokens."""
        found = {}
        for d in self.defs[build]:
            found.setdefault(d.id, []).append(
                (d.svtype, d.length, sorted(self.of_token(build, d).items()))
            )
        return {allele: sorted(tokens) for allele, tokens in found.items()}

    def of_row(self, chrom, pos, end):
        return by_gene(self.exons["GRCh38"].touched(chrom, pos + 1, end))


class TestTheTwoBuilds(ShippedTable):
    def test_both_builds_hold_the_same_genes(self):
        self.assertEqual(self.exons["GRCh37"].genes(), self.exons["GRCh38"].genes())
        self.assertEqual(len(self.exons["GRCh37"]), len(self.exons["GRCh38"]))
        self.assertIn("RHD", self.exons["GRCh38"].genes())
        self.assertIn("GYPE", self.exons["GRCh38"].genes())

    def test_every_exon_is_as_long_in_one_build_as_in_the_other(self):
        lengths = {}
        for build in BUILDS:
            lengths[build] = {
                (exon.gene, exon.number): exon.end - exon.start + 1
                for chrom in [str(n) for n in range(1, 23)] + ["X", "Y"]
                for exon in self.exons[build].touched(chrom, 1, 10**9)
            }
        self.assertEqual(lengths["GRCh37"], lengths["GRCh38"])
        self.assertEqual(lengths["GRCh38"][("RHD", 1)], 148)

    def test_a_definition_holds_the_same_exons_in_both_builds(self):
        old, new = self.of_every_token("GRCh37"), self.of_every_token("GRCh38")
        self.assertEqual(sorted(old), sorted(new))
        self.assertGreater(len(new), 70)
        for allele in sorted(set(new) - BUILDS_DISAGREE):
            with self.subTest(allele=allele):
                self.assertEqual(old[allele], new[allele])

    def test_an_allele_of_a_pair_holds_the_same_exons_of_each_gene(self):
        # RHD*01EL.23: RHD exons 5 to 7 replaced by RHCE exons 5 to 7.
        for build in BUILDS:
            with self.subTest(build=build):
                self.assertEqual(
                    [
                        (kind, exons)
                        for kind, _size, exons in self.of_every_token(build)[
                            "RHD*01EL.23"
                        ]
                    ],
                    [("DEL", [("RHD", [5, 6, 7])]), ("INS", [("RHCE", [5, 6, 7])])],
                )

    def test_the_definitions_with_no_coding_exon_are_the_known_ones(self):
        for build in BUILDS:
            with self.subTest(build=build):
                none = {d.id for d in self.defs[build] if not self.of_token(build, d)}
                self.assertEqual(none - BUILDS_DISAGREE, NO_CODING_EXON)


class TestNamedDefinitionsAndRows(ShippedTable):
    def test_the_rhd_deletion_is_rhd_1_to_10_and_starts_at_its_first_coding_base(self):
        for build in BUILDS:
            with self.subTest(build=build):
                self.assertEqual(
                    self.of_definition(build, "RHD*01N.01"), {"RHD": numbered(1, 10)}
                )
        # GRCh38 token 25272547_DEL_59419: the base after it is coding base 1.
        first = self.exons["GRCh38"].touched("1", 25272548, 25272548)
        self.assertEqual(first, (CodingExon("1", 25272548, 25272695, "RHD", 1),))

    def test_hg00129_rows_hold_the_exons_of_the_rhd_deletion(self):
        # Aligner A: 7.1 kb before the token and 18% longer. Aligner B (linear):
        # 4.5 kb before it. Neither meets the criteria from the token.
        for name, pos, end in (
            ("long reads, aligner A", 25265487, 25335808),
            ("long reads, aligner B (linear)", 25268025, 25329024),
        ):
            with self.subTest(input=name):
                self.assertEqual(self.of_row("1", pos, end), {"RHD": numbered(1, 10)})

    def test_hg01880_row_holds_the_exons_of_gypb_05n_03(self):
        # The row starts 7.3 kb before the token 143990949_del_19kb.
        self.assertEqual(
            self.of_definition("GRCh38", "GYPB*05N.03"), {"GYPB": numbered(2, 5)}
        )
        self.assertEqual(
            self.of_row("chr4", 143983667, 144002273), {"GYPB": numbered(2, 5)}
        )

    def test_the_200_kb_row_holds_the_exons_of_gypb_05n_05(self):
        # HG01398 and others, chr4:143,832,504-144,032,744. The row is ruled not
        # to be GYPB*05N.05; its exons are those of the definition all the same,
        # so exons alone can never be what keeps the two apart.
        both = {"GYPE": numbered(1, 3), "GYPB": numbered(1, 5)}
        self.assertEqual(self.of_definition("GRCh38", "GYPB*05N.05"), both)
        self.assertEqual(self.of_row("4", 143832504, 144032744), both)

    def test_hg02554_duplication_differs_from_gyp_401_02_at_each_end(self):
        self.assertEqual(
            self.of_definition("GRCh38", "GYP*401.02"),
            {"GYPA": numbered(4, 7), "GYPB": numbered(1, 2)},
        )
        self.assertEqual(
            self.of_row("4", 143998734, 144118050),
            {"GYPA": numbered(5, 7), "GYPB": numbered(1, 3)},
        )

    def test_a_definition_that_takes_a_neighbouring_gene_holds_its_exons_too(self):
        for build in BUILDS:
            with self.subTest(build=build):
                self.assertEqual(
                    self.of_definition(build, "XG*01N.03"),
                    {"XG": numbered(4, 10), "GYG2": numbered(1, 10)},
                )

    def test_abo_o_16_is_abo_5_to_7(self):
        for build in BUILDS:
            with self.subTest(build=build):
                self.assertEqual(
                    self.of_definition(build, "ABO*O.16"), {"ABO": numbered(5, 7)}
                )


class TestTouched(unittest.TestCase):
    def setUp(self):
        # GYPB lies on the reverse strand: exon 1 is the last on the chromosome.
        self.exons = CodingExons(
            "GRCh38",
            [
                CodingExon("4", 144019251, 144019287, "GYPB", 1),
                CodingExon("4", 144001185, 144001283, "GYPB", 2),
                CodingExon("1", 25272548, 25272695, "RHD", 1),
            ],
        )

    def test_both_ends_of_a_stretch_count(self):
        self.assertEqual(by_gene(self.exons.touched("4", 1, 144001184)), {})
        self.assertEqual(by_gene(self.exons.touched("4", 1, 144001185)), {"GYPB": [2]})
        self.assertEqual(
            by_gene(self.exons.touched("4", 144001283, 144019251)), {"GYPB": [1, 2]}
        )
        self.assertEqual(by_gene(self.exons.touched("4", 144001284, 144019250)), {})

    def test_exons_come_back_in_order_of_position(self):
        found = self.exons.touched("4", 1, 10**9)
        self.assertEqual([exon.number for exon in found], [2, 1])

    def test_the_chromosome_is_read_with_or_without_chr(self):
        self.assertEqual(
            self.exons.touched("chr1", 25272548, 25272548),
            self.exons.touched("1", 25272548, 25272548),
        )
        self.assertEqual(len(self.exons.touched("chr1", 25272548, 25272548)), 1)

    def test_a_chromosome_with_no_exon_gives_nothing(self):
        self.assertEqual(self.exons.touched("7", 1, 10**9), ())

    def test_what_is_held(self):
        self.assertEqual(len(self.exons), 3)
        self.assertEqual(self.exons.genes(), ("GYPB", "RHD"))
        self.assertEqual(self.exons.build, "GRCh38")


HEADER = "\t".join(EXON_COLUMNS)
# RHD (forward strand) and GYPB (reverse strand), two coding exons of each.
RHD_1 = ["GRCh38", "RHD", "chr1", "+", "NM_016124.6", "1", "25272548", "25272695"]
RHD_2 = ["GRCh38", "RHD", "chr1", "+", "NM_016124.6", "2", "25284573", "25284759"]
GYPB_1 = ["GRCh38", "GYPB", "chr4", "-", "NM_002100.6", "1", "144019251", "144019287"]
GYPB_2 = ["GRCh38", "GYPB", "chr4", "-", "NM_002100.6", "2", "144001185", "144001283"]
RHD_1_OLD = ["GRCh37", "RHD", "chr1", "+", "NM_016124.6", "1", "25599039", "25599186"]


def file_of(*lines):
    return "\n".join([HEADER, *("\t".join(line) for line in lines)]) + "\n"


def changed(line, **cells):
    return [cells.get(column, cell) for column, cell in zip(EXON_COLUMNS, line)]


class TestWhatTheLoaderReads(unittest.TestCase):
    def test_the_lines_of_the_build_in_use_are_returned(self):
        text = file_of(RHD_1_OLD, RHD_1, RHD_2, GYPB_1, GYPB_2)
        new = parse_coding_exons(text, "GRCh38")
        self.assertEqual(len(new), 4)
        self.assertEqual(by_gene(new.touched("4", 1, 10**9)), {"GYPB": [1, 2]})
        old = parse_coding_exons(text, "GRCh37")
        self.assertEqual(
            old.touched("1", 1, 10**9), (CodingExon("1", 25599039, 25599186, "RHD", 1),)
        )

    def test_a_blank_line_holds_no_exon(self):
        text = HEADER + "\n" + "\t".join(RHD_1) + "\n\n" + "\t".join(RHD_2) + "\n"
        self.assertEqual(len(parse_coding_exons(text, "GRCh38")), 2)

    def test_a_build_with_no_line_gives_an_empty_table(self):
        self.assertEqual(len(parse_coding_exons(file_of(RHD_1), "GRCh37")), 0)


class TestWhatTheLoaderRefuses(unittest.TestCase):
    def refused(self, text, said, build="GRCh38"):
        with self.assertRaises(CodingExonsFileError) as caught:
            parse_coding_exons(text, build)
        self.assertIn(said, str(caught.exception))

    def test_an_empty_file(self):
        self.refused("", "line 1: the file is empty")

    def test_another_header(self):
        self.refused("\t".join(EXON_COLUMNS[:-1]) + "\n", "line 1: the columns are")

    def test_a_line_with_a_cell_missing(self):
        self.refused(file_of(RHD_1[:-1]), "line 2: 7 cells, expected 8")

    def test_an_unknown_build_even_on_a_line_not_in_use(self):
        text = file_of(changed(RHD_1, build="hg19"))
        self.refused(text, "line 2: build 'hg19'")
        self.refused(text, "line 2: build 'hg19'", build="GRCh37")

    def test_an_unknown_strand(self):
        self.refused(file_of(changed(RHD_1, strand="1")), "strand '1' is not + or -")

    def test_an_empty_cell(self):
        for column in ("gene", "chrom", "transcript"):
            with self.subTest(column=column):
                self.refused(
                    file_of(changed(RHD_1, **{column: " "})),
                    f"line 2: {column} is empty",
                )

    def test_a_figure_that_is_not_a_whole_number(self):
        for column, cell in (
            ("coding_exon", "1a"),
            ("coding_exon", "0"),
            ("start", "25,272,548"),
            ("end", "-5"),
            ("end", ""),
        ):
            with self.subTest(column=column, cell=cell):
                self.refused(
                    file_of(changed(RHD_1, **{column: cell})),
                    f"line 2: {column} is '{cell}'",
                )

    def test_a_start_above_its_end(self):
        self.refused(
            file_of(changed(RHD_1, start="25272696")),
            "line 2: start 25272696 is above end 25272695",
        )

    def test_a_gene_that_does_not_start_at_exon_1(self):
        self.refused(file_of(RHD_2), "line 2: the first line of RHD in GRCh38")

    def test_a_gap_in_the_numbers(self):
        self.refused(
            file_of(RHD_1, changed(RHD_2, coding_exon="3")),
            "line 3: coding exon 3 of RHD follows coding exon 1 on line 2",
        )

    def test_an_exon_written_twice(self):
        self.refused(
            file_of(RHD_1, RHD_1),
            "line 3: coding exon 1 of RHD follows coding exon 1 on line 2",
        )

    def test_lines_of_one_gene_that_disagree(self):
        for column, cell in (
            ("chrom", "chr4"),
            ("strand", "-"),
            ("transcript", "NM_016124.5"),
        ):
            with self.subTest(column=column):
                self.refused(
                    file_of(RHD_1, changed(RHD_2, **{column: cell})),
                    f"line 3: {column} of RHD is '{cell}'",
                )

    def test_an_exon_that_does_not_lie_after_the_one_before(self):
        # Forward strand: exon 2 must start after exon 1 ends.
        self.refused(
            file_of(RHD_1, changed(RHD_2, start="25272695")),
            "line 3: coding exon 2 of RHD does not lie after coding exon 1",
        )
        # Reverse strand: exon 2 must end before exon 1 starts.
        self.refused(
            file_of(GYPB_1, changed(GYPB_2, end="144019251")),
            "line 3: coding exon 2 of GYPB does not lie after coding exon 1",
        )
        # Reverse-strand exons written in forward order.
        self.refused(
            file_of(changed(GYPB_2, coding_exon="1"), changed(GYPB_1, coding_exon="2")),
            "line 3: coding exon 2 of GYPB does not lie after coding exon 1",
        )

    def test_the_same_gene_is_judged_apart_in_each_build(self):
        # Exon 1 of each build, one after the other: not a repeat.
        text = file_of(RHD_1_OLD, RHD_1)
        self.assertEqual(len(parse_coding_exons(text, "GRCh38")), 1)

    def test_a_build_that_is_not_one_of_the_two(self):
        with self.assertRaises(ValueError) as caught:
            parse_coding_exons(file_of(RHD_1), "hg38")
        self.assertNotIsInstance(caught.exception, CodingExonsFileError)


if __name__ == "__main__":
    unittest.main()
