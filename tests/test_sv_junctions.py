"""Breakend rows read as junctions.

A breakend row states one junction: its own position, the other position and
the side of each that is joined. Its mate row states the same junction from the
other end, so the pair is one junction. The rows below are the breakend rows of
named samples around RHD and RHCE (GRCh38), from their long-read files on
aligner A, with INFO cut down to the fields read here and the row ids
shortened. A junction is matched to nothing.
"""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    KEEPS_LEFT,
    KEEPS_RIGHT,
    CodingExons,
    Junction,
    JunctionEnd,
    SvMatcher,
    SvReader,
    breakend_junction_ends,
    junctions_of_rows,
    load_db_defs,
)
from rbceq2.db.db import prepare_db

COLUMNS = [
    "CHROM",
    "POS",
    "ID",
    "REF",
    "ALT",
    "QUAL",
    "FILTER",
    "INFO",
    "FORMAT",
    "SAMPLE",
]


def frame(rows):
    """Rows given as (POS, ID, ALT, FILTER, mate, event, sample value) on chr1."""
    table = []
    for pos, row_id, alt, filter_value, mate, event, sample in rows:
        info = "SVTYPE=BND"
        if mate:
            info += f";MATEID={mate}"
        if event:
            info += f";EVENT={event}"
        fmt = "GT:GQ:DR:DV:PS" if sample.count(":") == 4 else "GT:GQ:DR:DV"
        table.append(
            ["chr1", pos, row_id, "N", alt, "30", filter_value, info, fmt, sample]
        )
    return pd.DataFrame(table, columns=COLUMNS)


def end(pos, side):
    return JunctionEnd("1", pos, side)


def shape(junction):
    return (
        (junction.first.pos, junction.first.side),
        (junction.second.pos, junction.second.side),
        tuple(row.id for row in junction.rows),
        junction.event_ids,
    )


# HG01107: the four rows of the 16 kb conversion (ruling 1), one EVENT id.
HG01107 = [
    (25293909, "BND.25", "N]chr1:25399455]", "PASS", "BND.28", "EVENT_1", "1/1:0:0:12"),
    (25309851, "BND.26", "[chr1:25382768[N", "PASS", "BND.27", "EVENT_1", "1/1:0:0:8"),
    (25382768, "BND.27", "[chr1:25309851[N", "PASS", "BND.26", "EVENT_1", "1/1:0:18:8"),
    (
        25399455,
        "BND.28",
        "N]chr1:25293909]",
        "PASS",
        "BND.25",
        "EVENT_1",
        "1/1:0:20:11",
    ),
]
# HG03198: six rows under one EVENT id, the conversion's four and the two of a
# second event beside it (ruling 3).
HG03198 = [
    (25291176, "BND.43", "[chr1:25402176[N", "PASS", "BND.48", "EVENT_2", "1/1:0:0:11"),
    (25293918, "BND.44", "N]chr1:25399446]", "PASS", "BND.47", "EVENT_2", "1/1:0:0:20"),
    (25309710, "BND.45", "[chr1:25382736[N", "PASS", "BND.46", "EVENT_2", "1/1:0:0:8"),
    (25382736, "BND.46", "[chr1:25309710[N", "PASS", "BND.45", "EVENT_2", "1/1:0:19:8"),
    (
        25399446,
        "BND.47",
        "N]chr1:25293918]",
        "PASS",
        "BND.44",
        "EVENT_2",
        "1/1:0:11:20",
    ),
    (
        25402176,
        "BND.48",
        "[chr1:25291176[N",
        "PASS",
        "BND.43",
        "EVENT_2",
        "1/1:0:16:11",
    ),
]
# HG03163: the conversion's four rows and one row that names no mate and has no
# row at the position it points to.
HG03163 = [
    (25292244, "BND.45", "N]chr1:25403761]", "LowSupport", "", "", "0/1:9:10:3"),
    (
        25293876,
        "BND.46",
        "N]chr1:25399489]",
        "LowSupport",
        "BND.49",
        "EVENT_4",
        "0|1:21:8:4:25195124",
    ),
    (
        25310043,
        "BND.47",
        "[chr1:25382403[N",
        "PASS",
        "BND.48",
        "EVENT_4",
        "0|1:19:6:5:25195124",
    ),
    (
        25382403,
        "BND.48",
        "[chr1:25310043[N",
        "PASS",
        "BND.47",
        "EVENT_4",
        "0|1:21:13:5:25195124",
    ),
    (
        25399489,
        "BND.49",
        "N]chr1:25293876]",
        "LowSupport",
        "BND.46",
        "EVENT_4",
        "0|1:17:10:4:25195124",
    ),
]
# NA19137: a carrier with one of the conversion's two junctions in the file. Its
# two rows carry different genotypes and phase sets.
NA19137 = [
    (
        25293917,
        "BND.38",
        "N]chr1:25399447]",
        "PASS",
        "BND.42",
        "EVENT_3",
        "0|1:0:3:8:25141481",
    ),
    (
        25323415,
        "BND.39",
        "N]chr1:25368031]",
        "PASS",
        "BND.41",
        "EVENT_4",
        "0|1:29:8:5:25310078",
    ),
    (
        25325089,
        "BND.40",
        "[chr1:25366361[N",
        "LowSupport",
        "",
        "",
        "0|1:6:12:3:25310078",
    ),
    (
        25368031,
        "BND.41",
        "N]chr1:25323415]",
        "PASS",
        "BND.39",
        "EVENT_4",
        "0|1:0:3:7:25310078",
    ),
    (
        25399447,
        "BND.42",
        "N]chr1:25293917]",
        "PASS",
        "BND.38",
        "EVENT_3",
        "1|0:33:10:8:25310078",
    ),
]


class TestTheFourBracketForms(unittest.TestCase):
    def test_each_form_gives_the_side_of_each_end(self):
        for alt, own_side, other_side in (
            ("N[chr1:25399455[", KEEPS_LEFT, KEEPS_RIGHT),
            ("N]chr1:25399455]", KEEPS_LEFT, KEEPS_LEFT),
            ("]chr1:25399455]N", KEEPS_RIGHT, KEEPS_LEFT),
            ("[chr1:25399455[N", KEEPS_RIGHT, KEEPS_RIGHT),
        ):
            with self.subTest(alt=alt):
                self.assertEqual(
                    breakend_junction_ends("chr1", 25293909, alt),
                    (end(25293909, own_side), end(25399455, other_side)),
                )

    def test_hg01107_rows_as_written(self):
        # RHD and RHCE lie in opposite directions, so a junction between them
        # joins two left sides or two right sides.
        self.assertEqual(
            breakend_junction_ends("chr1", 25293909, "N]chr1:25399455]"),
            (end(25293909, KEEPS_LEFT), end(25399455, KEEPS_LEFT)),
        )
        self.assertEqual(
            breakend_junction_ends("chr1", 25309851, "[chr1:25382768[N"),
            (end(25309851, KEEPS_RIGHT), end(25382768, KEEPS_RIGHT)),
        )

    def test_chromosome_names_with_and_without_the_prefix_are_one(self):
        self.assertEqual(
            breakend_junction_ends("1", 25293909, "N]1:25399455]"),
            breakend_junction_ends("chr1", 25293909, "N]chr1:25399455]"),
        )

    def test_bases_written_at_the_junction_do_not_change_the_ends(self):
        self.assertEqual(
            breakend_junction_ends("1", 25293909, "NACGT]chr1:25399455]"),
            breakend_junction_ends("1", 25293909, "N]chr1:25399455]"),
        )

    def test_the_other_end_may_be_on_another_chromosome(self):
        own, other = breakend_junction_ends("1", 25293909, "N[chr4:143999410[")
        self.assertEqual(
            (other.chrom, other.pos, other.side), ("4", 143999410, KEEPS_RIGHT)
        )

    def test_rows_that_state_no_junction(self):
        for alt in (
            "<DEL>",  # a typed row
            "<BND>",  # no bracket form, so no sides
            "CATGAACTTACTGGG",  # sequence
            "N.",  # one end only
            ".N",
            "N]chr1:25399455],N[chr1:25399455[",  # two alleles
            "N]chr1]",  # no position
            "]chr1:25399455]",  # no bases of its own
        ):
            with self.subTest(alt=alt):
                self.assertIsNone(breakend_junction_ends("1", 25293909, alt))


class TestMateRowsAreOneJunction(unittest.TestCase):
    def test_hg01107_four_rows_are_two_junctions(self):
        found = SvReader(frame(HG01107)).junctions()
        self.assertEqual(
            [shape(junction) for junction in found],
            [
                (
                    (25293909, KEEPS_LEFT),
                    (25399455, KEEPS_LEFT),
                    ("BND.25", "BND.28"),
                    ("EVENT_1",),
                ),
                (
                    (25309851, KEEPS_RIGHT),
                    (25382768, KEEPS_RIGHT),
                    ("BND.26", "BND.27"),
                    ("EVENT_1",),
                ),
            ],
        )
        self.assertTrue(all(isinstance(junction, Junction) for junction in found))

    def test_either_row_alone_states_the_same_ends(self):
        pair = SvReader(frame(HG01107)).junctions()[0]
        for row in (HG01107[0], HG01107[3]):
            with self.subTest(row=row[1]):
                alone = SvReader(frame([row])).junctions()
                self.assertEqual(len(alone), 1)
                self.assertEqual(alone[0].ends, pair.ends)

    def test_the_order_of_the_rows_does_not_change_the_junctions(self):
        forward = SvReader(frame(HG01107)).junctions()
        backward = SvReader(frame(HG01107[::-1])).junctions()
        self.assertEqual(
            sorted(junction.ends for junction in forward),
            sorted(junction.ends for junction in backward),
        )

    def test_na19137_both_rows_of_a_junction_keep_their_own_genotype(self):
        found = SvReader(frame(NA19137)).junctions()
        self.assertEqual(len(found), 3)
        first = found[0]
        self.assertEqual(
            shape(first),
            (
                (25293917, KEEPS_LEFT),
                (25399447, KEEPS_LEFT),
                ("BND.38", "BND.42"),
                ("EVENT_3",),
            ),
        )
        self.assertEqual(
            [row.sample_value for row in first.rows],
            ["0|1:0:3:8:25141481", "1|0:33:10:8:25310078"],
        )
        self.assertEqual([row.filter_value for row in first.rows], ["PASS", "PASS"])


class TestARowWithoutItsMate(unittest.TestCase):
    def test_hg03163_row_that_names_no_mate_is_a_junction(self):
        found = SvReader(frame(HG03163)).junctions()
        self.assertEqual(len(found), 3)
        self.assertEqual(
            shape(found[0]),
            ((25292244, KEEPS_LEFT), (25403761, KEEPS_LEFT), ("BND.45",), ()),
        )
        self.assertEqual(found[0].rows[0].filter_value, "LowSupport")

    def test_na19137_row_that_names_no_mate_is_a_junction(self):
        found = SvReader(frame(NA19137)).junctions()
        self.assertEqual(
            shape(found[2]),
            ((25325089, KEEPS_RIGHT), (25366361, KEEPS_RIGHT), ("BND.40",), ()),
        )

    def test_a_row_whose_named_mate_is_not_in_the_file_is_a_junction(self):
        # HG01107's first row with its mate left out of the file.
        reader = SvReader(frame(HG01107[:1]))
        self.assertEqual(
            [shape(junction) for junction in reader.junctions()],
            [
                (
                    (25293909, KEEPS_LEFT),
                    (25399455, KEEPS_LEFT),
                    ("BND.25",),
                    ("EVENT_1",),
                )
            ],
        )
        # The row-by-row reader still waits for the mate and passes nothing on.
        self.assertEqual(list(reader.events()), [])


class TestRowsThatNameNoMate(unittest.TestCase):
    def rows_without_mates(self, rows):
        return [
            (pos, row_id, alt, flt, "", "", sample)
            for pos, row_id, alt, flt, _, _, sample in rows
        ]

    def test_two_rows_that_state_each_other_are_one_junction(self):
        # HG01107's four rows as a file that names no mates would write them.
        found = SvReader(frame(self.rows_without_mates(HG01107))).junctions()
        self.assertEqual(
            [shape(junction)[:3] for junction in found],
            [
                ((25293909, KEEPS_LEFT), (25399455, KEEPS_LEFT), ("BND.25", "BND.28")),
                (
                    (25309851, KEEPS_RIGHT),
                    (25382768, KEEPS_RIGHT),
                    ("BND.26", "BND.27"),
                ),
            ],
        )

    def test_rows_that_point_elsewhere_stay_apart(self):
        # HG03198's second event starts 2.7 kb before the conversion's first
        # junction; neither row states the other.
        rows = self.rows_without_mates([HG03198[0], HG03198[1]])
        found = SvReader(frame(rows)).junctions()
        self.assertEqual([len(junction.rows) for junction in found], [1, 1])

    def test_the_same_positions_with_other_sides_are_another_junction(self):
        rows = [
            (25293909, "a", "N]chr1:25399455]", "PASS", "", "", "0/1:0:0:5"),
            (25399455, "b", "]chr1:25293909]N", "PASS", "", "", "0/1:0:0:5"),
        ]
        found = SvReader(frame(rows)).junctions()
        self.assertEqual([len(junction.rows) for junction in found], [1, 1])


class TestNamedMatesThatDoNotPointExactly(unittest.TestCase):
    """Rows of HG01890 from two other callers' long-read files, ids shortened."""

    def rows(self, *rows):
        table = []
        for pos, row_id, alt, info in rows:
            table.append(
                ["chr1", pos, row_id, "N", alt, "30", "PASS", info, "GT", "0/1"]
            )
        return pd.DataFrame(table, columns=COLUMNS)

    def test_apart_by_the_homology_both_rows_state_is_one_junction(self):
        # Each row sits 69 bp from where the other points, and both state 69 bp
        # of identical sequence at the join.
        found = SvReader(
            self.rows(
                (
                    125180691,
                    "293:0",
                    "C]chr1:143217047]",
                    "SVTYPE=BND;HOMLEN=69;MATEID=293:1",
                ),
                (
                    143216978,
                    "293:1",
                    "G]chr1:125180760]",
                    "SVTYPE=BND;HOMLEN=69;MATEID=293:0",
                ),
            )
        ).junctions()
        self.assertEqual(
            [shape(junction) for junction in found],
            [
                (
                    (125180691, KEEPS_LEFT),
                    (143216978, KEEPS_LEFT),
                    ("293:0", "293:1"),
                    (),
                )
            ],
        )

    def test_the_same_rows_without_the_stated_homology_are_two(self):
        found = SvReader(
            self.rows(
                (125180691, "293:0", "C]chr1:143217047]", "SVTYPE=BND;MATEID=293:1"),
                (143216978, "293:1", "G]chr1:125180760]", "SVTYPE=BND;MATEID=293:0"),
            )
        ).junctions()
        self.assertEqual([len(junction.rows) for junction in found], [1, 1])

    def test_apart_by_another_amount_than_stated_are_two(self):
        found = SvReader(
            self.rows(
                (
                    125180691,
                    "293:0",
                    "C]chr1:143217047]",
                    "SVTYPE=BND;HOMLEN=60;MATEID=293:1",
                ),
                (
                    143216978,
                    "293:1",
                    "G]chr1:125180760]",
                    "SVTYPE=BND;HOMLEN=60;MATEID=293:0",
                ),
            )
        ).junctions()
        self.assertEqual([len(junction.rows) for junction in found], [1, 1])

    def test_named_mates_that_state_different_junctions_are_two(self):
        # Rows 511 and 6528 name each other and state two different junctions.
        found = SvReader(
            self.rows(
                (3583262, "511", "]chr1:3583932]G", "SVTYPE=BND;MATEID=6528"),
                (3583558, "6528", "G[chr1:3583763[", "SVTYPE=BND;MATEID=511"),
            )
        ).junctions()
        self.assertEqual(
            [shape(junction)[:3] for junction in found],
            [
                ((3583262, KEEPS_RIGHT), (3583932, KEEPS_LEFT), ("511",)),
                ((3583558, KEEPS_LEFT), (3583763, KEEPS_RIGHT), ("6528",)),
            ],
        )


class TestTheEventIdDecidesNothing(unittest.TestCase):
    def test_hg03198_one_id_over_three_junctions(self):
        found = SvReader(frame(HG03198)).junctions()
        self.assertEqual(
            [shape(junction) for junction in found],
            [
                (
                    (25291176, KEEPS_RIGHT),
                    (25402176, KEEPS_RIGHT),
                    ("BND.43", "BND.48"),
                    ("EVENT_2",),
                ),
                (
                    (25293918, KEEPS_LEFT),
                    (25399446, KEEPS_LEFT),
                    ("BND.44", "BND.47"),
                    ("EVENT_2",),
                ),
                (
                    (25309710, KEEPS_RIGHT),
                    (25382736, KEEPS_RIGHT),
                    ("BND.45", "BND.46"),
                    ("EVENT_2",),
                ),
            ],
        )

    def test_the_junctions_are_the_same_without_the_id(self):
        without = [
            (pos, row_id, alt, flt, mate, "", sample)
            for pos, row_id, alt, flt, mate, _, sample in HG03198
        ]
        self.assertEqual(
            [junction.ends for junction in SvReader(frame(without)).junctions()],
            [junction.ends for junction in SvReader(frame(HG03198)).junctions()],
        )


class TestAJunctionIsMatchedToNothing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")

    def test_no_carrier_row_meets_a_definition(self):
        # The conversion's token pair is a deletion of 5,784 bp at 25,300,945 and
        # an insertion of 6,431 bp at 25,385,710. A junction is neither.
        matcher = SvMatcher(forms={}, exons=CodingExons("GRCh38", []))
        for name, rows in (
            ("HG01107", HG01107),
            ("HG03198", HG03198),
            ("NA19137", NA19137),
        ):
            with self.subTest(sample=name):
                events = list(SvReader(frame(rows)).events())
                self.assertTrue(events)
                self.assertEqual({event.svtype for event in events}, {"BND"})
                self.assertEqual(matcher.match(self.defs, events), [])

    def test_typed_rows_are_passed_over(self):
        table = frame(HG01107)
        table.loc[len(table)] = [
            "chr1",
            25265844,
            "DEL.24",
            "N",
            "<DEL>",
            "30",
            "PASS",
            "SVTYPE=DEL;END=25336169;SVLEN=-70325",
            "GT:GQ:DR:DV",
            "0|1:0:8:6",
        ]
        reader = SvReader(table)
        self.assertEqual(len(reader.junctions()), 2)
        ids = {row.id for junction in reader.junctions() for row in junction.rows}
        self.assertEqual(ids, {"BND.25", "BND.26", "BND.27", "BND.28"})
        self.assertEqual(junctions_of_rows([]), [])


if __name__ == "__main__":
    unittest.main()
