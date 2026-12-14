"""Exchanges between two facing genes, assembled from junctions.

Where a stretch of RHD is replaced by the facing stretch of RHCE, or the other
way round, the file states it as two junctions between the genes. The rows
below are the breakend rows of named samples around RHD and RHCE (GRCh38), from
their long-read files on aligner A, with INFO cut down to the mate and the
EVENT id, the sample value to the genotype and the row ids shortened.

What each sample holds was ruled by the maintainer (worked example 9 and the
assembly rulings of 14 December 2026). Nothing here is matched to a definition.
"""

import unittest

import pandas as pd

from rbceq2.core_logic.large_variants import (
    EXCHANGE_MARGIN_BP,
    KEEPS_LEFT,
    KEEPS_RIGHT,
    PAIRED_AS_OBSERVED,
    PAIRED_BY_ID,
    PAIRED_BY_ID_SHARED,
    PAIRED_NO_CHOICE,
    CodingExon,
    CodingExons,
    SvReader,
    assemble_exchanges,
    exchange_of_joins,
    facing_genes,
    fits_exchange_forms,
    joins_between,
    load_coding_exons,
    load_db_defs,
    load_forms,
)
from rbceq2.db.db import prepare_db

COLUMNS = [
    "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE",
]

# (POS, ID, ALT, FILTER, mate, EVENT, genotype) on chr1.
# The plain case: the exchange of RHD exons 4 to 7 (the 16 kb conversion).
HG02283 = [
    (25293924, "b35", "N]chr1:25399441]", "PASS", "b38", "EVENT_4", "0|1"),
    (25309851, "b36", "[chr1:25382590[N", "PASS", "b37", "EVENT_4", "0|1"),
    (25382590, "b37", "[chr1:25309851[N", "PASS", "b36", "EVENT_4", "0|1"),
    (25399441, "b38", "N]chr1:25293924]", "PASS", "b35", "EVENT_4", "0|1"),
]
# The same exchange beside the common exchange of RHCE exon 2, whose one edge
# is a chain: two junctions with 64 bp of RHD between them.
NA20294 = [
    (25283626, "b37", "[chr1:25409859[N", "PASS", "b46", "EVENT_2", "1|0"),
    (25287191, "b38", "]chr1:25405618]N", "PASS", "b45", "EVENT_2", "0/1"),
    (25287255, "b39", "N]chr1:25287801]", "PASS", "b40", "EVENT_2", "0/1"),
    (25287801, "b40", "N]chr1:25287255]", "PASS", "b39", "EVENT_2", "0/1"),
    (25293977, "b41", "N]chr1:25399388]", "PASS", "b44", "EVENT_3", "0|1"),
    (25309986, "b42", "[chr1:25382790[N", "PASS", "b43", "EVENT_3", "0|1"),
    (25382790, "b43", "[chr1:25309986[N", "PASS", "b42", "EVENT_3", "0|1"),
    (25399388, "b44", "N]chr1:25293977]", "PASS", "b41", "EVENT_3", "0|1"),
    (25405618, "b45", "N[chr1:25287191[", "PASS", "b38", "EVENT_2", "0/1"),
    (25409859, "b46", "[chr1:25283626[N", "PASS", "b37", "EVENT_2", "1|0"),
]
# The chain's join stated three times, and a junction 39 kb along with nothing
# facing it under its own id.
HG00427 = [
    (25283595, "b30", "[chr1:25409848[N", "PASS", "b40", "EVENT_3", "1/1"),
    (25287191, "b31", "]chr1:25405618]N", "PASS", "b38", "EVENT_3", "1/1"),
    (25287191, "b32", "]chr1:25405618]N", "LowSupport", "", "", "0|1"),
    (25287255, "b33", "N]chr1:25287801]", "PASS", "b34", "EVENT_3", "1/1"),
    (25287801, "b34", "N]chr1:25287255]", "PASS", "b33", "EVENT_3", "1/1"),
    (25287801, "b35", "N]chr1:25405618]", "PASS", "b39", "EVENT_3", "1/1"),
    (25326947, "b36", "[chr1:25364506[N", "PASS", "b37", "EVENT_4", "1|0"),
    (25364506, "b37", "[chr1:25326947[N", "PASS", "b36", "EVENT_4", "1|0"),
    (25405618, "b38", "N[chr1:25287191[", "PASS", "b31", "EVENT_3", "1/1"),
    (25405618, "b39", "N]chr1:25287801]", "PASS", "b35", "EVENT_3", "1/1"),
    (25409848, "b40", "[chr1:25283595[N", "PASS", "b30", "EVENT_3", "1/1"),
]
# Two exchanges side by side that share the join at 25,287,801 / 25,405,618:
# the common one of RHCE exon 2 and a 1.1 kb one in RHD. One id on every row.
NA18612 = [
    (25283596, "b27", "[chr1:25409847[N", "PASS", "b38", "EVENT_1", "1/1"),
    (25287188, "b28", "]chr1:25405615]N", "PASS", "", "", "0|1"),
    (25287191, "b29", "]chr1:25405618]N", "PASS", "b36", "EVENT_1", "1/1"),
    (25287255, "b30", "N]chr1:25287801]", "PASS", "b32", "EVENT_1", "1/1"),
    (25287801, "b32", "N]chr1:25287255]", "PASS", "b30", "EVENT_1", "1/1"),
    (25287801, "b33", "N]chr1:25405618]", "LowSupport", "b37", "EVENT_1", "1/1"),
    (25288900, "b34", "[chr1:25404564[N", "PASS", "b35", "EVENT_1", "1/1"),
    (25404564, "b35", "[chr1:25288900[N", "PASS", "b34", "EVENT_1", "1/1"),
    (25405618, "b36", "N[chr1:25287191[", "PASS", "b29", "EVENT_1", "1/1"),
    (25405618, "b37", "N]chr1:25287801]", "LowSupport", "b33", "EVENT_1", "1/1"),
    (25409847, "b38", "[chr1:25283596[N", "PASS", "b27", "EVENT_1", "1/1"),
]
# The 16 kb conversion and a smaller exchange directly beside it, one id on
# all three junctions.
HG03198 = [
    (25291176, "b43", "[chr1:25402176[N", "PASS", "b48", "EVENT_2", "1/1"),
    (25293918, "b44", "N]chr1:25399446]", "PASS", "b47", "EVENT_2", "1/1"),
    (25309710, "b45", "[chr1:25382736[N", "PASS", "b46", "EVENT_2", "1/1"),
    (25382736, "b46", "[chr1:25309710[N", "PASS", "b45", "EVENT_2", "1/1"),
    (25399446, "b47", "N]chr1:25293918]", "PASS", "b44", "EVENT_2", "1/1"),
    (25402176, "b48", "[chr1:25291176[N", "PASS", "b43", "EVENT_2", "1/1"),
]
# Seven junctions. The conversion's two are not the nearest to each other.
HG01883 = [
    (25289699, "b33", "N]chr1:25403877]", "PASS", "b46", "EVENT_4", "0/1"),
    (25293867, "b34", "N]chr1:25399705]", "PASS", "b45", "EVENT_4,EVENT_5", "1|0"),
    (25294868, "b35", "N]chr1:25398498]", "LowSupport", "b44", "EVENT_6", "1|0"),
    (25308819, "b36", "N]chr1:25383572]", "PASS", "b43", "EVENT_7", "0/1"),
    (25309659, "b37", "[chr1:25382862[N", "PASS", "b42", "EVENT_5", "0/1"),
    (25318737, "b38", "N]chr1:25373696]", "PASS", "b41", "EVENT_8", "0|1"),
    (25324688, "b39", "[chr1:25367672[N", "PASS", "b40", "EVENT_8", "0/1"),
    (25367672, "b40", "[chr1:25324688[N", "LowSupport", "b39", "EVENT_8", "0/1"),
    (25373696, "b41", "N]chr1:25318737]", "PASS", "b38", "EVENT_8", "0|1"),
    (25382862, "b42", "[chr1:25309659[N", "PASS", "b37", "EVENT_5", "0/1"),
    (25383572, "b43", "N]chr1:25308819]", "PASS", "b36", "EVENT_7", "0/1"),
    (25398498, "b44", "N]chr1:25294868]", "LowSupport", "b35", "EVENT_6", "0/1"),
    (25399705, "b45", "N]chr1:25293867]", "PASS", "b34", "EVENT_4,EVENT_5", "0/1"),
    (25403877, "b46", "N]chr1:25289699]", "PASS", "b33", "EVENT_4", "0/1"),
]
# A carrier of the conversion whose second junction is not in the file. The
# one junction that keeps the right fits either of the two that keep the left.
NA19137 = [
    (25293917, "b38", "N]chr1:25399447]", "PASS", "b42", "EVENT_3", "0|1"),
    (25323415, "b39", "N]chr1:25368031]", "PASS", "b41", "EVENT_4", "0|1"),
    (25325089, "b40", "[chr1:25366361[N", "LowSupport", "", "", "0|1"),
    (25368031, "b41", "N]chr1:25323415]", "PASS", "b39", "EVENT_4", "0|1"),
    (25399447, "b42", "N]chr1:25293917]", "PASS", "b38", "EVENT_3", "1|0"),
]
# The exchange of RHD exons 4 to 9. Its two junctions carry different ids.
HG02144 = [
    (25293919, "b33", "N]chr1:25399455]", "LowSupport", "b36", "EVENT_2", "0/1"),
    (25323472, "b34", "[chr1:25367980[N", "LowSupport", "b35", "EVENT_3", "0/1"),
    (25367980, "b35", "[chr1:25323472[N", "LowSupport", "b34", "EVENT_3", "1|0"),
    (25399455, "b36", "N]chr1:25293919]", "LowSupport", "b33", "EVENT_2", "0/1"),
]
# The common exchange and a 36 kb one that begins at the same join, under
# another id. It is not built from junctions.
HG04039 = [
    (25283590, "b37", "[chr1:25409860[N", "PASS", "b46", "EVENT_3", "1/1"),
    (25287191, "b38", "]chr1:25405618]N", "PASS", "b44", "EVENT_3", "1/1"),
    (25287255, "b39", "N]chr1:25287801]", "PASS", "b40", "EVENT_3", "1/1"),
    (25287801, "b40", "N]chr1:25287255]", "PASS", "b39", "EVENT_3", "1/1"),
    (25323815, "b41", "[chr1:25367637[N", "LowSupport", "b42", "EVENT_4", "0/1"),
    (25367637, "b42", "[chr1:25323815[N", "LowSupport", "b41", "EVENT_4", "0/1"),
    (25405596, "b43", "N]chr1:25406148]", "LowSupport", "b45", "EVENT_3", "1/1"),
    (25405618, "b44", "N[chr1:25287191[", "PASS", "b38", "EVENT_3", "1/1"),
    (25406148, "b45", "N]chr1:25405596]", "LowSupport", "b43", "EVENT_3", "1/1"),
    (25409860, "b46", "[chr1:25283590[N", "PASS", "b37", "EVENT_3", "1/1"),
]
# Under EVENT_4 one junction that keeps the right has two partners on the same
# side of it.
HG00125 = [
    (25283596, "b46", "[chr1:25409847[N", "PASS", "b59", "EVENT_3", "0/1"),
    (25287191, "b47", "]chr1:25405618]N", "PASS", "b57", "EVENT_3", "0/1"),
    (25287255, "b48", "N]chr1:25287801]", "PASS", "b49", "EVENT_3", "0/1"),
    (25287801, "b49", "N]chr1:25287255]", "PASS", "b48", "EVENT_3", "0/1"),
    (25287801, "b50", "N]chr1:25405618]", "LowSupport", "b58", "EVENT_3", "0/1"),
    (25317494, "b51", "[chr1:25375009[N", "PASS", "b56", "EVENT_4", "0|1"),
    (25326213, "b52", "N]chr1:25365280]", "LowSupport", "b55", "EVENT_4", "0|1"),
    (25328557, "b53", "N]chr1:25362890]", "PASS", "b54", "EVENT_4", "0|1"),
    (25362890, "b54", "N]chr1:25328557]", "PASS", "b53", "EVENT_4", "0|1"),
    (25365280, "b55", "N]chr1:25326213]", "LowSupport", "b52", "EVENT_4", "0|1"),
    (25375009, "b56", "[chr1:25317494[N", "PASS", "b51", "EVENT_4", "0|1"),
    (25405618, "b57", "N[chr1:25287191[", "PASS", "b47", "EVENT_3", "0/1"),
    (25405618, "b58", "N]chr1:25287801]", "LowSupport", "b50", "EVENT_3", "0/1"),
    (25409847, "b59", "[chr1:25283596[N", "PASS", "b46", "EVENT_3", "0/1"),
]
# Two small exchanges in RHD, each under its own id. The junction that ends
# the first and the one that begins the second also fit as an exchange in RHCE.
HG02938 = [
    (25294611, "b38", "N]chr1:25398757]", "PASS", "b45", "EVENT_3", "1|0"),
    (25297439, "b39", "[chr1:25396077[N", "PASS", "b44", "EVENT_3", "1|0"),
    (25315154, "b40", "N]chr1:25377261]", "PASS", "b43", "EVENT_4", "0|1"),
    (25317407, "b41", "[chr1:25375160[N", "PASS", "b42", "EVENT_4", "0|1"),
    (25375160, "b42", "[chr1:25317407[N", "PASS", "b41", "EVENT_4", "0/1"),
    (25377261, "b43", "N]chr1:25315154]", "PASS", "b40", "EVENT_4", "0/1"),
    (25396077, "b44", "[chr1:25297439[N", "PASS", "b39", "EVENT_3", "0/1"),
    (25398757, "b45", "N]chr1:25294611]", "PASS", "b38", "EVENT_3", "0/1"),
]
# One junction of each of two events, under two ids, and nothing else.
NA12766 = [
    (25283586, "b37", "[chr1:25409863[N", "PASS", "b40", "EVENT_4", "0/1"),
    (25324565, "b38", "N]chr1:25366893]", "PASS", "b39", "EVENT_5", "0/1"),
    (25366893, "b39", "N]chr1:25324565]", "LowSupport", "b38", "EVENT_5", "0/1"),
    (25409863, "b40", "[chr1:25283586[N", "PASS", "b37", "EVENT_4", "0|1"),
]

# HG01883 in another caller's file (long reads, aligner A): the conversion's
# first join is written twice, 349 bp apart, which is more than the margin, and
# its second twice, 87 bp apart. Both of the first fit the observed exchange.
HG01883_OTHER_CALLER = [
    (25293577, "b12_1", "N]chr1:25399785]", "PASS", "b12_2", "", "0/1"),
    (25293926, "b13_1", "N]chr1:25399436]", "PASS", "b13_2", "", "0/1"),
    (25308781, "b14_1", "N]chr1:25383656]", "PASS", "b14_2", "", "0/1"),
    (25309573, "b15_1", "[chr1:25382868[N", "PASS", "b15_2", "", "0/1"),
    (25309660, "b16_1", "[chr1:25382782[N", "PASS", "b16_2", "", "0/1"),
    (25318726, "b17_1", "N]chr1:25373709]", "PASS", "b17_2", "", "0/1"),
    (25373709, "b17_2", "N]chr1:25318726]", "PASS", "b17_1", "", "0/1"),
    (25382782, "b16_2", "[chr1:25309660[N", "PASS", "b16_1", "", "0/1"),
    (25382868, "b15_2", "[chr1:25309573[N", "PASS", "b15_1", "", "0/1"),
    (25383656, "b14_2", "N]chr1:25308781]", "PASS", "b14_1", "", "0/1"),
    (25399436, "b13_2", "N]chr1:25293926]", "PASS", "b13_1", "", "0/1"),
    (25399785, "b12_2", "N]chr1:25293577]", "PASS", "b12_1", "", "0/1"),
]

# The exchange of RHCE exon 2 for RHD exon 2, in more than half the cohort:
# (gene that receives, where it stops, where it resumes, stretch given).
COMMON_EXON_2 = "RHCE"
SIXTEEN_KB = "RHD"


def junctions(rows, with_ids=True):
    """The junctions the reader makes of a sample's rows."""
    table = []
    for pos, row_id, alt, filter_value, mate, event, genotype in rows:
        info = "SVTYPE=BND"
        if mate:
            info += f";MATEID={mate}"
        if event and with_ids:
            info += f";EVENT={event}"
        table.append(
            ["chr1", pos, row_id, "N", alt, "30", filter_value, info, "GT", genotype]
        )
    return SvReader(pd.DataFrame(table, columns=COLUMNS)).junctions()


def figures(exchange):
    """An exchange as (gene that receives, its four positions, how paired)."""
    return (
        exchange.receives,
        exchange.replaced_start,
        exchange.replaced_end,
        exchange.given_start,
        exchange.given_end,
        exchange.paired_by,
    )


class Assembled(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.exons = load_coding_exons("GRCh38")
        cls.genes = facing_genes(cls.exons, "RHD", "RHCE")
        forms = load_forms(load_db_defs(prepare_db(), svtoken_col="GRCh38"), "GRCh38")
        cls.observed = [
            (forms[("1", "25300945_DEL_5784")][0], forms[("1", "25385710_INS_6431")][0])
        ]

    def assembled(self, rows, observed=True, with_ids=True):
        return assemble_exchanges(
            junctions(rows, with_ids), self.genes, self.observed if observed else ()
        )

    def built(self, rows, **how):
        return [figures(e) for e in self.assembled(rows, **how).exchanges]

    def left_over(self, rows, **how):
        """[(lower position of a join left unpaired, how many it could pair with)]."""
        return [
            (join.lower.pos, len(could))
            for join, could in self.assembled(rows, **how).unpaired
        ]


class TestTheTwoGenes(Assembled):
    def test_rhd_and_rhce_meet_half_way_between_their_coding_bases(self):
        self.assertEqual((self.genes.lower, self.genes.upper), ("RHD", "RHCE"))
        self.assertEqual(self.genes.lower_ground, (25255747, 25345725))
        self.assertEqual(self.genes.upper_ground, (25345726, 25437587))
        self.assertEqual(facing_genes(self.exons, "RHCE", "RHD"), self.genes)

    def test_a_position_belongs_to_one_gene_or_to_neither(self):
        for pos, gene in (
            (25293924, "RHD"), (25345725, "RHD"), (25345726, "RHCE"),
            (25399441, "RHCE"), (25255746, ""), (25437588, ""),
        ):
            with self.subTest(pos=pos):
                self.assertEqual(self.genes.gene_at("chr1", pos), gene)
        self.assertEqual(self.genes.gene_at("4", 25293924), "")

    def test_genes_that_do_not_face_each_other_are_refused(self):
        # GYPB and GYPA lie on the same strand; ABO is on another chromosome.
        for pair, said in (
            (("GYPB", "GYPA"), "opposite strands"),
            (("RHD", "ABO"), "one chromosome"),
            (("RHD", "RHD"), "one chromosome"),
            (("RHD", "NOT_A_GENE"), "0 coding exons"),
        ):
            with self.subTest(pair=pair):
                with self.assertRaises(ValueError) as caught:
                    facing_genes(self.exons, *pair)
                self.assertIn(said, str(caught.exception))

    def test_genes_whose_coding_bases_overlap_are_refused(self):
        exons = CodingExons("GRCh38", [
            CodingExon("1", 1000, 1100, "LOW", 1),
            CodingExon("1", 3000, 3100, "LOW", 2),
            CodingExon("1", 2000, 2100, "HIGH", 2),
            CodingExon("1", 5000, 5100, "HIGH", 1),
        ])
        with self.assertRaises(ValueError) as caught:
            facing_genes(exons, "LOW", "HIGH")
        self.assertIn("overlap", str(caught.exception))


class TestTheJoinsAFileStates(Assembled):
    def test_hg02283_two_junctions_are_two_joins(self):
        left, right = joins_between(junctions(HG02283), self.genes)
        self.assertEqual((left.side, left.lower.pos, left.upper.pos),
                         (KEEPS_LEFT, 25293924, 25399441))
        self.assertEqual((right.side, right.lower.pos, right.upper.pos),
                         (KEEPS_RIGHT, 25309851, 25382590))
        self.assertEqual((left.stated, left.chain, left.event_ids),
                         (1, None, ("EVENT_4",)))

    def test_na20294_chain_is_one_join_between_its_outer_ends(self):
        chains = [
            j for j in joins_between(junctions(NA20294), self.genes) if j.chain
        ]
        self.assertEqual(len(chains), 1)
        (chain,) = chains
        self.assertEqual((chain.side, chain.lower.pos, chain.upper.pos),
                         (KEEPS_LEFT, 25287801, 25405618))
        self.assertEqual(chain.chain, (25287191, 25287255))
        self.assertEqual(len(chain.junctions), 2)

    def test_hg00427_join_stated_three_times_is_read_once(self):
        # Directly, by the chain, and by the chain with the second row of its
        # first junction.
        joins = joins_between(junctions(HG00427), self.genes)
        self.assertEqual(
            [(j.side, j.lower.pos, j.upper.pos, j.stated) for j in joins],
            [
                (KEEPS_RIGHT, 25283595, 25409848, 1),
                (KEEPS_LEFT, 25287801, 25405618, 3),
                (KEEPS_RIGHT, 25326947, 25364506, 1),
            ],
        )
        self.assertEqual(len(joins[1].junctions), 4)

    def test_a_chain_is_no_longer_than_the_margin(self):
        self.assertEqual(EXCHANGE_MARGIN_BP, 300)

        def chain_with(piece):
            rows = [
                (25283626, "b37", "[chr1:25409859[N", "PASS", "", "", "0/1"),
                (25287801 - piece, "b38", "]chr1:25405618]N", "PASS", "", "", "0/1"),
                (25287801, "b39", "N]chr1:25280000]", "PASS", "", "", "0/1"),
            ]
            return [j for j in joins_between(junctions(rows), self.genes) if j.chain]

        self.assertEqual(len(chain_with(300)), 1)
        self.assertEqual(len(chain_with(301)), 0)

    def test_a_junction_with_an_end_outside_both_genes_is_not_read(self):
        rows = [
            (25293924, "b1", "N]chr1:25399441]", "PASS", "", "", "0/1"),
            (25309851, "b2", "[chr1:25437588[N", "PASS", "", "", "0/1"),
            (25309900, "b3", "[chr4:143999961[N", "PASS", "", "", "0/1"),
        ]
        joins = joins_between(junctions(rows), self.genes)
        self.assertEqual([j.lower.pos for j in joins], [25293924])


class TestOneExchange(Assembled):
    def test_hg02283_is_the_observed_exchange(self):
        self.assertEqual(
            self.built(HG02283),
            [(SIXTEEN_KB, 25293924, 25309851, 25382590, 25399441, PAIRED_AS_OBSERVED)],
        )
        self.assertEqual(self.left_over(HG02283), [])

    def test_hg02283_stretches_are_the_bases_between_and_the_bases_given(self):
        (exchange,) = self.assembled(HG02283).exchanges
        self.assertEqual((exchange.receives, exchange.gives), ("RHD", "RHCE"))
        self.assertEqual(exchange.replaced, (25293925, 25309850))
        self.assertEqual(exchange.given, (25382590, 25399441))
        self.assertEqual(len(exchange.junctions), 2)
        self.assertEqual(sum(len(j.rows) for j in exchange.junctions), 4)

    def test_without_the_forms_hg02283_is_paired_by_its_id(self):
        self.assertEqual(
            self.built(HG02283, observed=False),
            [(SIXTEEN_KB, 25293924, 25309851, 25382590, 25399441, PAIRED_BY_ID)],
        )

    def test_without_forms_or_ids_hg02283_is_paired_for_want_of_a_choice(self):
        self.assertEqual(
            self.built(HG02283, observed=False, with_ids=False),
            [(SIXTEEN_KB, 25293924, 25309851, 25382590, 25399441, PAIRED_NO_CHOICE)],
        )

    def test_hg02144_junctions_under_two_ids_are_paired_for_want_of_a_choice(self):
        self.assertEqual(
            self.built(HG02144),
            [("RHD", 25293919, 25323472, 25367980, 25399455, PAIRED_NO_CHOICE)],
        )

    def test_hg02144_does_not_fit_the_observed_exchange(self):
        (exchange,) = self.assembled(HG02144).exchanges
        (hg02283,) = self.assembled(HG02283).exchanges
        self.assertFalse(fits_exchange_forms(exchange, *self.observed[0]))
        self.assertTrue(fits_exchange_forms(hg02283, *self.observed[0]))
        # The forms the other way round are those of another exchange.
        self.assertFalse(fits_exchange_forms(hg02283, *reversed(self.observed[0])))

    def test_the_order_of_the_rows_does_not_change_what_is_built(self):
        for rows in (HG02283, NA20294, NA18612, HG01883, HG00125):
            with self.subTest(first_row=rows[0]):
                self.assertEqual(self.built(rows), self.built(rows[::-1]))


class TestSeveralExchangesInOneFile(Assembled):
    def test_na20294_the_chain_goes_with_the_exon_2_exchange(self):
        self.assertEqual(
            self.built(NA20294),
            [
                (COMMON_EXON_2, 25405618, 25409859, 25283626, 25287801, PAIRED_BY_ID),
                (SIXTEEN_KB, 25293977, 25309986, 25382790, 25399388, PAIRED_AS_OBSERVED),
            ],
        )
        self.assertEqual(self.left_over(NA20294), [])

    def test_na20294_is_the_same_without_the_forms(self):
        self.assertEqual(
            [f[:5] for f in self.built(NA20294, observed=False)],
            [f[:5] for f in self.built(NA20294)],
        )

    def test_hg02938_two_exchanges_each_under_its_own_id(self):
        self.assertEqual(
            self.built(HG02938),
            [
                ("RHD", 25294611, 25297439, 25396077, 25398757, PAIRED_BY_ID),
                ("RHD", 25315154, 25317407, 25375160, 25377261, PAIRED_BY_ID),
            ],
        )

    def test_hg01883_the_observed_exchange_is_paired_before_its_neighbours(self):
        self.assertEqual(
            self.built(HG01883),
            [
                (SIXTEEN_KB, 25293867, 25309659, 25382862, 25399705, PAIRED_AS_OBSERVED),
                ("RHD", 25318737, 25324688, 25367672, 25373696, PAIRED_BY_ID),
            ],
        )
        # The three other junctions that keep the left are in no exchange.
        self.assertEqual(
            [pos for pos, _ in self.left_over(HG01883)],
            [25289699, 25294868, 25308819],
        )

    def test_hg01883_is_found_from_its_id_without_the_forms(self):
        """One row of the conversion carries two ids, and one of them is shared."""
        self.assertIn(
            (SIXTEEN_KB, 25293867, 25309659, 25382862, 25399705, PAIRED_BY_ID),
            self.built(HG01883, observed=False),
        )

    def test_hg01883_row_with_two_ids_keeps_each_as_its_own(self):
        by_position = {j.first.pos: j.event_ids for j in junctions(HG01883)}
        self.assertEqual(by_position[25293867], ("EVENT_4", "EVENT_5"))
        self.assertEqual(by_position[25309659], ("EVENT_5",))


class TestAJoinSharedByTwoExchanges(Assembled):
    def test_na18612_two_exchanges_side_by_side(self):
        self.assertEqual(
            self.built(NA18612),
            [
                (COMMON_EXON_2, 25405618, 25409847, 25283596, 25287801,
                 PAIRED_BY_ID_SHARED),
                ("RHD", 25287801, 25288900, 25404564, 25405618, PAIRED_BY_ID_SHARED),
            ],
        )
        self.assertEqual(self.left_over(NA18612), [])
        first, second = self.assembled(NA18612).exchanges
        self.assertIs(first.keeps_left, second.keeps_left)

    def test_hg03198_the_exchange_beside_the_observed_one(self):
        self.assertEqual(
            self.built(HG03198),
            [
                ("RHCE", 25399446, 25402176, 25291176, 25293918, PAIRED_BY_ID_SHARED),
                (SIXTEEN_KB, 25293918, 25309710, 25382736, 25399446, PAIRED_AS_OBSERVED),
            ],
        )

    def test_hg03198_is_found_from_its_id_without_the_forms(self):
        self.assertEqual(
            self.built(HG03198, observed=False),
            [
                ("RHCE", 25399446, 25402176, 25291176, 25293918, PAIRED_BY_ID_SHARED),
                (SIXTEEN_KB, 25293918, 25309710, 25382736, 25399446, PAIRED_BY_ID_SHARED),
            ],
        )

    def test_without_ids_nothing_is_shared(self):
        self.assertEqual(self.built(NA18612, with_ids=False), [])
        self.assertEqual(
            self.built(HG03198, with_ids=False),
            [(SIXTEEN_KB, 25293918, 25309710, 25382736, 25399446, PAIRED_AS_OBSERVED)],
        )

    def test_hg04039_the_far_junction_is_under_another_id_and_stays_unpaired(self):
        self.assertEqual(
            self.built(HG04039),
            [(COMMON_EXON_2, 25405618, 25409860, 25283590, 25287801, PAIRED_BY_ID)],
        )
        self.assertEqual(self.left_over(HG04039), [(25323815, 1)])

    def test_hg00427_the_far_junction_stays_unpaired_too(self):
        self.assertEqual(
            self.built(HG00427),
            [(COMMON_EXON_2, 25405618, 25409848, 25283595, 25287801, PAIRED_BY_ID)],
        )
        self.assertEqual(self.left_over(HG00427), [(25326947, 1)])


class TestAChoiceIsNotMade(Assembled):
    def test_na19137_one_junction_fits_two_and_is_paired_with_neither(self):
        self.assertEqual(self.built(NA19137), [])
        self.assertEqual(
            self.left_over(NA19137), [(25293917, 1), (25323415, 1), (25325089, 2)]
        )

    def test_hg00125_two_partners_on_one_side_under_one_id(self):
        self.assertEqual(
            self.built(HG00125),
            [(COMMON_EXON_2, 25405618, 25409847, 25283596, 25287801, PAIRED_BY_ID)],
        )
        self.assertEqual(
            [pos for pos, _ in self.left_over(HG00125)],
            [25317494, 25326213, 25328557],
        )

    def test_the_nearer_partner_is_not_taken(self):
        # NA18612 with a made-up third junction that keeps the right, 400 bp
        # beyond the 1.1 kb exchange's own and under the same id: the join now
        # has two partners on that side, and none of the group is paired.
        rows = NA18612 + [
            (25289300, "b98", "[chr1:25404164[N", "PASS", "b99", "EVENT_1", "1/1"),
            (25404164, "b99", "[chr1:25289300[N", "PASS", "b98", "EVENT_1", "1/1"),
        ]
        self.assertEqual(self.built(rows), [])

    def test_hg01883_other_caller_two_joins_fit_the_observed_exchange(self):
        """Both fit with the one join that resumes RHD, so neither is paired."""
        joins = joins_between(junctions(HG01883_OTHER_CALLER), self.genes)
        resumes = [j for j in joins if j.side == KEEPS_RIGHT]
        self.assertEqual([(j.lower.pos, j.stated) for j in resumes], [(25309573, 2)])
        fits = [
            j.lower.pos
            for j in joins
            if (made := exchange_of_joins(j, resumes[0], self.genes))
            and fits_exchange_forms(made, *self.observed[0])
        ]
        self.assertEqual(fits, [25293577, 25293926])
        self.assertEqual(self.built(HG01883_OTHER_CALLER), [])
        self.assertEqual(
            self.left_over(HG01883_OTHER_CALLER),
            [(25293577, 1), (25293926, 1), (25308781, 1), (25309573, 4), (25318726, 1)],
        )

    def test_na12766_two_junctions_of_two_events_are_all_there_is(self):
        """Accepted with the rule: read as one exchange, which has no definition."""
        self.assertEqual(
            self.built(NA12766),
            [("RHCE", 25366893, 25409863, 25283586, 25324565, PAIRED_NO_CHOICE)],
        )


if __name__ == "__main__":
    unittest.main()
