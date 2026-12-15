"""Exchanges between two facing genes, assembled from junctions.

Where a stretch of RHD is replaced by the facing stretch of RHCE, or the other
way round, the file states it as two junctions between the genes. The rows
below are the breakend rows of named samples around RHD and RHCE (GRCh38), from
their long-read files on aligner A, with INFO cut down to the mate and the
EVENT id, the sample value to the genotype and the row ids shortened.

What each sample holds was ruled by the maintainer (worked example 9 and the
assembly rulings of 14 December 2026). The first classes assemble exchanges;
the next match them to the pairs of definitions that state them; the last
enter a matched exchange as the sample's variants.
"""

import unittest

import pandas as pd
from loguru import logger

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
    SvForm,
    SvFormsFileError,
    SvMatcher,
    SvReader,
    assemble_exchanges,
    describe_join,
    exchange_defs,
    exchange_of_joins,
    exchanges_of_file,
    facing_genes,
    fits_exchange_forms,
    joins_between,
    load_coding_exons,
    load_db_defs,
    load_forms,
    rows_of_exchange,
)
from rbceq2.core_logic.utils import (
    BeyondLogicError,
    Zygosity,
    collapse_variant,
    sub_alleles_relationships,
)
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.core_logic.alleles import BloodGroup
from rbceq2.core_logic.constants import AlleleState
from rbceq2.core_logic.data_procesing import (
    _modify_variant_pool_with_large_indel,
    make_blood_groups,
    modify_phase_of_large_indel,
)
from rbceq2.main import enter_exchange, find_hits, parse_args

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
    """The junctions the reader makes of a sample's rows.

    A genotype written with a colon (``0|1:25112958``) is a genotype and its
    phase set.
    """
    table = []
    for pos, row_id, alt, filter_value, mate, event, genotype in rows:
        info = "SVTYPE=BND"
        if mate:
            info += f";MATEID={mate}"
        if event and with_ids:
            info += f";EVENT={event}"
        fmt = "GT:PS" if ":" in genotype else "GT"
        table.append(
            ["chr1", pos, row_id, "N", alt, "30", filter_value, info, fmt, genotype]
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
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        forms = load_forms(cls.defs, "GRCh38")
        cls.observed = [
            (forms[("1", "25300945_DEL_5784")][0], forms[("1", "25385710_INS_6431")][0])
        ]
        cls.pairs = exchange_defs(cls.defs, cls.genes, cls.exons)
        cls.matcher = SvMatcher(forms=forms, exons=cls.exons)

    def assembled(self, rows, observed=True, with_ids=True):
        return assemble_exchanges(
            junctions(rows, with_ids), self.genes, self.observed if observed else ()
        )

    def built(self, rows, **how):
        return [figures(e) for e in self.assembled(rows, **how).exchanges]

    def matched(self, rows, matcher=None):
        """The matches of a sample's exchanges, assembled as the program does."""
        matcher = matcher or self.matcher
        observed = [f for pair in self.pairs for f in matcher.exchange_forms(pair)]
        built = assemble_exchanges(junctions(rows), self.genes, observed)
        return matcher.match_exchanges(self.pairs, built.exchanges)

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


SIXTEEN_KB_PAIR = ("1:25300945_DEL_5784", "1:25385710_INS_6431")
HG02144_PAIR = ("1:25300943_DEL_21017", "1:25370466_INS_21675")

# HG02283 and HG01883 as their files write the genotype and phase set of the
# rows of the 16 kb conversion.
HG02283_PHASED = [row[:6] + (row[6] + ":25112958",) for row in HG02283]
HG01883_CONVERSION = [
    (25293867, "b34", "N]chr1:25399705]", "PASS", "b45", "EVENT_4,EVENT_5", "1|0:25145974"),
    (25309659, "b37", "[chr1:25382862[N", "PASS", "b42", "EVENT_5", "0/1:."),
    (25382862, "b42", "[chr1:25309659[N", "PASS", "b37", "EVENT_5", "0/1:."),
    (25399705, "b45", "N]chr1:25293867]", "PASS", "b34", "EVENT_4,EVENT_5", "0/1:."),
]


def with_row(rows, index, **changed):
    """A sample's rows with one field of one row changed."""
    names = ("pos", "id", "alt", "filter", "mate", "event", "genotype")
    row = list(rows[index])
    for name, value in changed.items():
        row[names.index(name)] = value
    return rows[:index] + [tuple(row)] + rows[index + 1 :]


class TestThePairsOfTheDatabase(Assembled):
    def test_fifteen_pairs_between_rhd_and_rhce(self):
        self.assertEqual(len(self.pairs), 15)
        self.assertEqual(
            [pair.receives for pair in self.pairs], ["RHD"] * 8 + ["RHCE"] * 7
        )

    def test_rhce_01_44_is_exons_5_to_6_of_both_genes(self):
        """RHCE exons 5 to 6 replaced by RHD exons 5 to 6, 1,940 bp in each gene."""
        (pair,) = [pair for pair in self.pairs if "RHCE*01.44" in pair.alleles]
        self.assertEqual(
            pair.tokens, ("1:25388974_DEL_1940", "1:25301518_INS_1940")
        )
        self.assertEqual((pair.receives, pair.gives), ("RHCE", "RHD"))
        for definition in (pair.replaced, pair.given):
            self.assertEqual(
                sorted(e.number for e in self.matcher._exons_of(definition)), [5, 6]
            )

    def test_alleles_that_hold_the_same_two_tokens_are_one_pair(self):
        by_tokens = {pair.tokens: pair.alleles for pair in self.pairs}
        self.assertEqual(
            by_tokens[SIXTEEN_KB_PAIR], ("RHD*01N.06", "RHD*01N.07", "RHD*03N.01")
        )
        self.assertEqual(by_tokens[HG02144_PAIR], ("RHD*01EL.44", "RHD*03N.02"))

    def test_each_pair_is_the_same_exons_of_the_two_genes(self):
        held = set()
        for pair in self.pairs:
            numbers = [
                tuple(e.number for e in self.matcher._exons_of(definition))
                for definition in (pair.replaced, pair.given)
            ]
            self.assertEqual(sorted(numbers[0]), sorted(numbers[1]))
            held.add((pair.receives, tuple(sorted(numbers[0]))))
        # No two pairs hold the same exons in the same gene.
        self.assertEqual(len(held), len(self.pairs))

    def test_alleles_that_state_something_else_give_no_pair(self):
        # RHD*01N.42 holds two deletions and two insertions; RHD*01W.150 one
        # insertion alone.
        paired = {allele for pair in self.pairs for allele in pair.alleles}
        for allele in ("RHD*01N.42", "RHD*01W.150"):
            with self.subTest(allele=allele):
                self.assertNotIn(allele, paired)

    def test_one_pair_is_observed_as_an_exchange(self):
        observed = {
            pair.tokens: self.matcher.exchange_forms(pair)
            for pair in self.pairs
            if self.matcher.exchange_forms(pair)
        }
        self.assertEqual(observed, {SIXTEEN_KB_PAIR: tuple(self.observed)})

    def test_a_line_for_one_token_only_is_an_error_in_the_forms_file(self):
        one = SvMatcher(
            forms={("1", "25300945_DEL_5784"): (self.observed[0][0],)}, exons=self.exons
        )
        pair = next(p for p in self.pairs if p.tokens == SIXTEEN_KB_PAIR)
        with self.assertRaises(SvFormsFileError) as caught:
            one.exchange_forms(pair)
        self.assertIn("25385710_INS_6431 has 0", str(caught.exception))


class TestAnExchangeMatchedToItsPair(Assembled):
    def test_hg02283_is_matched_through_the_two_lines(self):
        (match,) = self.matched(HG02283_PHASED)
        lines = (self.observed[0][0].line, self.observed[0][1].line)
        self.assertEqual(match.pair.tokens, SIXTEEN_KB_PAIR)
        self.assertEqual(match.matched_by, f"form(sv_forms.tsv:{lines[0]},{lines[1]})")
        self.assertEqual(
            match.source, "1:25293924-1:25399441 and 1:25309851-1:25382590"
        )
        self.assertEqual(
            (match.genotype, match.phase_set, match.filter_value),
            ("0|1", "25112958", "PASS"),
        )
        self.assertEqual(match.exchange.paired_by, PAIRED_AS_OBSERVED)

    def test_hg02144_is_matched_by_its_exons(self):
        """Its stretch is 29.6 kb against the definition's 21 kb: no length test."""
        (match,) = self.matched(HG02144)
        self.assertEqual(match.pair.tokens, HG02144_PAIR)
        self.assertEqual(match.matched_by, "best_guess_exons(RHD:4-9<RHCE:4-9)")
        self.assertEqual(
            (match.genotype, match.phase_set, match.filter_value),
            ("0/1", ".", "LowSupport"),
        )
        self.assertEqual(match.exchange.paired_by, PAIRED_NO_CHOICE)

    def test_only_the_exchange_that_states_a_pair_is_matched(self):
        # HG01883 and HG03198 hold a second exchange, NA20294 the common one
        # of RHCE exon 2: none of those is a pair of the database.
        for rows, genotype in ((HG01883, "0/1"), (HG03198, "1/1"), (NA20294, "0|1")):
            with self.subTest(first_row=rows[0]):
                (match,) = self.matched(rows)
                self.assertEqual(match.pair.tokens, SIXTEEN_KB_PAIR)
                self.assertEqual(match.genotype, genotype)
                self.assertEqual(len(rows_of_exchange(match.exchange)), 4)

    def test_exchanges_that_state_no_pair_are_matched_to_nothing(self):
        for rows in (NA18612, HG00427, HG02938, NA12766, HG00125):
            with self.subTest(first_row=rows[0]):
                self.assertEqual(self.matched(rows), [])

    def test_a_carrier_with_one_junction_is_not_matched(self):
        for rows in (NA19137, HG04039):
            with self.subTest(first_row=rows[0]):
                self.assertEqual(self.matched(rows), [])

    def test_the_observed_pair_is_never_matched_by_its_exons(self):
        # HG02283 with its first junction 700 bp along: still exons 4 to 7 of
        # both genes, and outside the lines of the forms file.
        rows = [
            (25294624, "b35", "N]chr1:25398741]", "PASS", "b38", "EVENT_4", "0|1"),
            HG02283[1],
            HG02283[2],
            (25398741, "b38", "N]chr1:25294624]", "PASS", "b35", "EVENT_4", "0|1"),
        ]
        (exchange,) = assemble_exchanges(junctions(rows), self.genes).exchanges
        held = self.exons.touched("1", *exchange.replaced)
        self.assertEqual([e.number for e in held], [4, 5, 6, 7])
        self.assertEqual(self.matched(rows), [])

    def test_the_same_exons_the_other_way_round_are_another_pair(self):
        # Made up: HG02283's junctions with the sides exchanged, so that RHCE
        # receives exons 4 to 7 of RHD. That is RHCE*01.34, never observed.
        rows = [
            (25293924, "b35", "[chr1:25399441[N", "PASS", "b38", "EVENT_4", "0/1"),
            (25309851, "b36", "N]chr1:25382590]", "PASS", "b37", "EVENT_4", "0/1"),
            (25382590, "b37", "N]chr1:25309851]", "PASS", "b36", "EVENT_4", "0/1"),
            (25399441, "b38", "[chr1:25293924[N", "PASS", "b35", "EVENT_4", "0/1"),
        ]
        (match,) = self.matched(rows)
        self.assertEqual(match.pair.alleles, ("RHCE*01.34",))
        self.assertEqual(match.matched_by, "best_guess_exons(RHCE:4-7<RHD:4-7)")

    def test_a_token_with_a_line_of_another_kind_is_not_matched_by_exons(self):
        seen_as_a_row = SvForm(
            build="GRCh38", chrom="1", token="25300943_DEL_21017", row_kind="DEL",
            start_low=25293919, start_high=25293919, end_low=25323472,
            end_high=25323472, length_low=29553, length_high=29553, carriers=1,
            examples="HG02144", input_kind="made up", ruled="made up", note="",
            line=99,
        )
        matcher = SvMatcher(
            forms={("1", "25300943_DEL_21017"): (seen_as_a_row,)}, exons=self.exons
        )
        self.assertEqual(self.matched(HG02144, matcher), [])


class TestTheGenotypeOfAMatchedExchange(Assembled):
    def test_hg01883_rows_phased_and_not_give_an_unphased_genotype(self):
        (match,) = self.matched(HG01883_CONVERSION)
        self.assertEqual((match.genotype, match.phase_set), ("0/1", "."))

    def test_rows_in_two_phase_sets_give_an_unphased_genotype(self):
        rows = with_row(HG02283_PHASED, 3, genotype="0|1:25372929")
        (match,) = self.matched(rows)
        self.assertEqual((match.genotype, match.phase_set), ("0/1", "."))

    def test_rows_phased_both_ways_give_an_unphased_genotype(self):
        rows = with_row(HG02283_PHASED, 3, genotype="1|0:25112958")
        (match,) = self.matched(rows)
        self.assertEqual((match.genotype, match.phase_set), ("0/1", "."))

    def test_rows_that_disagree_on_copies_are_refused(self):
        rows = with_row(HG02283, 1, genotype="1/1")
        with self.assertRaises(BeyondLogicError) as caught:
            self.matched(rows)
        said = str(caught.exception)
        self.assertIn("rows_disagree_on_genotype", said)
        self.assertIn("1:25300945_DEL_5784+1:25385710_INS_6431", said)
        self.assertIn("1:25309851 ALT=[chr1:25382590[N GT=1/1", said)

    def test_an_exchange_that_states_no_pair_is_never_refused(self):
        rows = with_row(HG02938, 1, genotype="1/1")
        self.assertEqual(self.matched(rows), [])

    def test_a_row_with_no_allele_called_states_nothing(self):
        rows = with_row(HG02283_PHASED, 2, genotype="./.:.")
        (match,) = self.matched(rows)
        self.assertEqual((match.genotype, match.phase_set), ("0/1", "."))
        nothing = [row[:6] + ("./.",) for row in HG02283]
        (match,) = self.matched(nothing)
        self.assertEqual((match.genotype, match.phase_set), ("./.", "."))

    def test_the_filter_is_pass_only_when_every_row_is(self):
        self.assertEqual(self.matched(HG02283)[0].filter_value, "PASS")
        one = with_row(HG02283, 0, filter="LowSupport")
        self.assertEqual(self.matched(one)[0].filter_value, "LowSupport")
        two = with_row(one, 2, filter="q5;LowSupport")
        self.assertEqual(self.matched(two)[0].filter_value, "LowSupport;q5")

    def test_two_exchanges_for_one_pair_are_refused(self):
        # Made up: HG02283's conversion and a second one 350 bp inside it,
        # under another id. Each junction fits the observed exchange with two
        # partners, so the ids pair them, and both exchanges fit the pair.
        second = [
            (25294274, "c35", "N]chr1:25399091]", "PASS", "c38", "EVENT_9", "0|1"),
            (25310201, "c36", "[chr1:25382240[N", "PASS", "c37", "EVENT_9", "0|1"),
            (25382240, "c37", "[chr1:25310201[N", "PASS", "c36", "EVENT_9", "0|1"),
            (25399091, "c38", "N]chr1:25294274]", "PASS", "c35", "EVENT_9", "0|1"),
        ]
        self.assertEqual(len(self.matched(second)), 1)
        built = self.built(HG02283 + second)
        self.assertEqual([f[5] for f in built], [PAIRED_BY_ID, PAIRED_BY_ID])
        with self.assertRaises(BeyondLogicError) as caught:
            self.matched(HG02283 + second)
        self.assertIn("two_exchanges_for_one_pair", str(caught.exception))


class TestTheExchangesOfAFile(Assembled):
    def found(self, rows):
        (found,) = exchanges_of_file(self.matcher, self.defs, junctions(rows))
        return found

    def test_hg02283_one_exchange_and_its_match(self):
        found = self.found(HG02283_PHASED)
        self.assertEqual((found.genes.lower, found.genes.upper), ("RHD", "RHCE"))
        (exchange,) = found.assembly.exchanges
        (match,) = found.matches
        self.assertIs(found.match_of(exchange), match)
        self.assertEqual(match.pair.tokens, SIXTEEN_KB_PAIR)
        self.assertEqual(exchange.paired_by, PAIRED_AS_OBSERVED)

    def test_hg01883_the_second_exchange_and_three_joins_have_no_match(self):
        found = self.found(HG01883)
        self.assertEqual(
            [found.match_of(e) is not None for e in found.assembly.exchanges],
            [True, False],
        )
        self.assertEqual(len(found.assembly.unpaired), 3)

    def test_a_file_with_no_junction_between_the_genes_states_nothing(self):
        found = self.found([])
        self.assertEqual((found.assembly.exchanges, found.matches), ((), ()))

    def test_a_join_is_written_with_its_positions_side_and_ids(self):
        shared = self.found(NA18612).assembly.exchanges[0].keeps_left
        self.assertEqual(
            describe_join(shared), "1:25287801-1:25405618(keeps=left,EVENT=EVENT_1)"
        )
        two_ids = self.found(HG01883).assembly.exchanges[0].keeps_left
        self.assertEqual(
            describe_join(two_ids),
            "1:25293867-1:25399705(keeps=left,EVENT=EVENT_4&EVENT_5)",
        )


class TestAnExchangeEntersTheVariantTable(Assembled):
    """Both tokens of the pair, or neither (assembly ruling 9)."""

    SOURCES = ("1:25293924_junctions_25309851", "1:25382590_junctions_25399441")

    def hg02283(self):
        (match,) = self.matched(HG02283_PHASED)
        return match

    def test_both_tokens_get_the_one_genotype_phase_set_and_filter(self):
        variants, filters, var_map = {"1:25317062_T_C": {"GT": "0/1"}}, {}, {}
        enter_exchange(self.hg02283(), variants, filters, var_map)
        for token, source in zip(SIXTEEN_KB_PAIR, self.SOURCES):
            with self.subTest(token=token):
                self.assertEqual(variants[token], {"GT": "0|1", "PS": "25112958"})
                self.assertEqual(filters[token], "PASS")
                self.assertEqual(var_map[token], source)
                # The debug record writes a source through collapse_variant.
                self.assertEqual(collapse_variant(source), source)
        self.assertEqual(variants["1:25317062_T_C"], {"GT": "0/1"})

    def test_hg02144_both_tokens_carry_the_filter_of_its_rows(self):
        (match,) = self.matched(HG02144)
        variants, filters, var_map = {}, {}, {}
        enter_exchange(match, variants, filters, var_map)
        self.assertEqual(sorted(variants), sorted(HG02144_PAIR))
        self.assertEqual(set(filters.values()), {"LowSupport"})
        self.assertEqual(
            {tuple(v.items()) for v in variants.values()},
            {(("GT", "0/1"), ("PS", "."))},
        )

    def a_row_for_the_deletion(self, genotype, filter_value):
        """A made-up single row already selected for the deletion's token."""
        token = SIXTEEN_KB_PAIR[0]
        return (
            {token: {"GT": genotype, "PS": "7", "DP": "30"}},
            {token: filter_value},
            {token: "1:25293950-25309900:DEL"},
        )

    def test_a_row_that_states_the_same_gives_way_to_the_exchange(self):
        variants, filters, var_map = self.a_row_for_the_deletion("1|0", "PASS")
        enter_exchange(self.hg02283(), variants, filters, var_map)
        for token, source in zip(SIXTEEN_KB_PAIR, self.SOURCES):
            with self.subTest(token=token):
                self.assertEqual(variants[token], {"GT": "0|1", "PS": "25112958"})
                self.assertEqual(var_map[token], source)

    def test_a_row_that_states_otherwise_is_refused_and_nothing_is_entered(self):
        for genotype, filter_value in (("1/1", "PASS"), ("0/1", "LowSupport")):
            with self.subTest(genotype=genotype, filter_value=filter_value):
                variants, filters, var_map = self.a_row_for_the_deletion(
                    genotype, filter_value
                )
                with self.assertRaises(BeyondLogicError) as caught:
                    enter_exchange(self.hg02283(), variants, filters, var_map)
                said = str(caught.exception)
                self.assertIn("row_and_exchange_for_one_token", said)
                self.assertIn("1:25300945_DEL_5784", said)
                self.assertNotIn(SIXTEEN_KB_PAIR[1], variants)
                self.assertEqual(variants[SIXTEEN_KB_PAIR[0]]["DP"], "30")
                self.assertEqual(var_map[SIXTEEN_KB_PAIR[0]], "1:25293950-25309900:DEL")


class TestACarrierThroughTheProgram(unittest.TestCase):
    """The rows of named carriers through find_hits, as one sample each.

    Besides its breakend rows each sample is given the one ordinary row every
    RHD allele here requires (25317062 T>C, homozygous), so that the two tokens
    are what decides the result.
    """

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, rows, *flags, small_rows=()):
        table = []
        for pos, row_id, alt, filter_value, mate, event, genotype in rows:
            info = "SVTYPE=BND"
            if mate:
                info += f";MATEID={mate}"
            if event:
                info += f";EVENT={event}"
            fmt = "GT:PS" if ":" in genotype else "GT"
            table.append(
                ["chr1", str(pos), row_id, "N", alt, "30", filter_value, info, fmt,
                 genotype]
            )
        table.append(["chr1", "25317062", ".", "T", "C", "50", "PASS", ".", "GT", "1/1"])
        for pos, ref, alt, genotype in small_rows:
            fmt = "GT:PS" if ":" in genotype else "GT"
            table.append(
                ["chr1", str(pos), ".", ref, alt, "50", "PASS", ".", fmt, genotype]
            )
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        try:
            result = find_hits(
                self.db, (pd.DataFrame(table, columns=COLUMNS), "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH", *flags]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, _, groups, _ = result
        return genotypes, groups, [str(line).strip() for line in lines]

    def test_hg02283_both_tokens_enter_and_the_allele_is_built(self):
        genotypes, groups, lines = self.run_rows(HG02283_PHASED)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.07")
        self.assertEqual(genotypes["RHCE"], "RHCE*01.01/RHCE*01.01")
        pool = groups["RHD"].variant_pool
        for token in SIXTEEN_KB_PAIR:
            with self.subTest(token=token):
                self.assertEqual(pool[token], Zygosity.HET)
        (selected,) = [line for line in lines if "Selected SV evidence" in line]
        self.assertTrue(
            selected.startswith(
                "Selected SV evidence: sample=named_sample "
                "database=1:25300945_DEL_5784+1:25385710_INS_6431 "
                "source=junctions 1:25293924-1:25399441 and 1:25309851-1:25382590 "
                "paired_by=observed GT=0|1 PS=25112958 FILTER=PASS "
                "matched_by=form(sv_forms.tsv:"
            ),
            selected,
        )

    def test_hg02283_phase_reaches_the_pool_when_asked_for(self):
        _, groups, _ = self.run_rows(HG02283_PHASED, "--phased")
        bg = groups["RHD"]
        for token in SIXTEEN_KB_PAIR:
            with self.subTest(token=token):
                self.assertEqual(bg.variant_pool_phase[token], "0|1")
                self.assertEqual(bg.variant_pool_phase_set[token], "25112958")

    def test_hg02144_rows_not_pass_set_the_allele_aside(self):
        genotypes, groups, lines = self.run_rows(HG02144)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        set_aside = groups["RHD"].filtered_out["FILTER_not_PASS"]
        self.assertEqual([allele.genotype for allele in set_aside], ["RHD*01EL.44"])
        self.assertTrue(
            any(
                "database=1:25300943_DEL_21017+1:25370466_INS_21675" in line
                and "paired_by=no_choice GT=0/1 PS=. FILTER=LowSupport "
                "matched_by=best_guess_exons(RHD:4-9<RHCE:4-9)" in line
                for line in lines
            )
        )

    def test_hg02144_is_named_when_filter_is_not_applied(self):
        genotypes, groups, _ = self.run_rows(HG02144, "--no_filter")
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01EL.44")
        for token in HG02144_PAIR:
            with self.subTest(token=token):
                self.assertEqual(groups["RHD"].variant_pool[token], Zygosity.HET)

    def test_hg01883_every_exchange_and_unpaired_junction_is_recorded(self):
        genotypes, _, lines = self.run_rows(HG01883)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01N.07")
        self.assertIn(
            "SV exchange matched to no definition: sample=named_sample "
            "receives=RHD replaced=1:25318738-25324687 gives=RHCE "
            "given=1:25367672-25373696 exons=RHD:9<RHCE:9 "
            "source=junctions 1:25318737-1:25373696 and 1:25324688-1:25367672 "
            "paired_by=same_id",
            lines,
        )
        unpaired = [line for line in lines if "SV junction paired with none" in line]
        self.assertEqual(len(unpaired), 3)
        self.assertEqual(
            unpaired[0],
            "SV junction paired with none: sample=named_sample "
            "junction=1:25289699-1:25403877(keeps=left,EVENT=EVENT_4) "
            "possible_partners=1:25309659-1:25382862(keeps=right,EVENT=EVENT_5);"
            "1:25324688-1:25367672(keeps=right,EVENT=EVENT_8)",
        )

    def test_a_sample_with_one_junction_of_the_conversion_is_unchanged(self):
        genotypes, groups, lines = self.run_rows(NA19137)
        self.assertEqual(genotypes["RHD"], "RHD*01/RHD*01")
        self.assertEqual(list(groups["RHD"].variant_pool), ["1:25317062_T_C"])
        self.assertFalse(any("Selected SV evidence" in line for line in lines))
        self.assertEqual(
            sum("SV junction paired with none" in line for line in lines), 3
        )

    def test_rows_that_disagree_on_copies_stop_the_sample(self):
        with self.assertRaises(BeyondLogicError) as caught:
            self.run_rows(with_row(HG02283, 1, genotype="1/1"))
        self.assertIn("rows_disagree_on_genotype", str(caught.exception))

    def test_hg01883_variants_inside_the_stretch_stay_homozygous(self):
        genotypes, groups, _ = self.run_rows(
            HG01883, small_rows=HG01883_SMALL_ROWS
        )
        bg = groups["RHD"]
        self.assertEqual(bg.exchange_tokens, frozenset(SIXTEEN_KB_PAIR))
        for token in INSIDE_THE_REPLACED_STRETCH:
            with self.subTest(token=token):
                self.assertEqual(bg.variant_pool[token], Zygosity.HOM)
        for token in SIXTEEN_KB_PAIR:
            with self.subTest(token=token):
                self.assertEqual(bg.variant_pool[token], Zygosity.HET)
        self.assertEqual(genotypes["RHD"], "RHD*01N.07/RHD*03.01")

    def test_a_sample_with_no_exchange_carries_no_exchange_tokens(self):
        _, groups, _ = self.run_rows(NA19137)
        self.assertEqual(groups["RHD"].exchange_tokens, frozenset())


# HG01883's ordinary rows in RHD, all written 1/1 in its file. The last three lie
# inside the stretch the 16 kb exchange replaces.
HG01883_SMALL_ROWS = [
    (25284610, "G", "T", "1/1"),
    (25290715, "C", "T", "1/1"),
    (25290760, "A", "C", "1/1"),
    (25301061, "C", "G", "1/1"),
    (25301552, "T", "G", "1/1"),
    (25303339, "G", "A", "1/1"),
]
INSIDE_THE_REPLACED_STRETCH = (
    "1:25301061_C_G",
    "1:25301552_T_G",
    "1:25303339_G_A",
)
SEVENTY_KB_DELETION = "1:25272547_DEL_59419"


class TestAnExchangeIsNotADeletion(unittest.TestCase):
    """The stretch an exchange replaces is not removed.

    The deletion token of an exchange is passed by wherever a deletion is acted
    on: variants inside the stretch keep the copies their rows state, and no
    phase is inferred from or for the token.
    """

    def test_variants_inside_the_replaced_stretch_keep_their_copies(self):
        pool = {
            SIXTEEN_KB_PAIR[0]: Zygosity.HET,
            SIXTEEN_KB_PAIR[1]: Zygosity.HET,
            **{token: Zygosity.HOM for token in INSIDE_THE_REPLACED_STRETCH},
        }
        self.assertEqual(
            _modify_variant_pool_with_large_indel(
                pool, "HG01883", "RHD", exchange_tokens=frozenset(SIXTEEN_KB_PAIR)
            ),
            {},
        )

    def test_the_same_token_from_a_row_of_its_own_is_a_deletion(self):
        pool = {
            SIXTEEN_KB_PAIR[0]: Zygosity.HET,
            **{token: Zygosity.HOM for token in INSIDE_THE_REPLACED_STRETCH},
        }
        changed = _modify_variant_pool_with_large_indel(pool, "a_sample", "RHD")
        for token in INSIDE_THE_REPLACED_STRETCH:
            with self.subTest(token=token):
                self.assertEqual(changed[token], Zygosity.HEM)

    def test_hg03198_a_deletion_on_one_chromosome_still_acts(self):
        # The 70 kb deletion (0|1) and the exchange (1/1). Only the deletion
        # takes a copy of what lies inside it.
        pool = {
            SEVENTY_KB_DELETION: Zygosity.HET,
            SIXTEEN_KB_PAIR[0]: Zygosity.HOM,
            SIXTEEN_KB_PAIR[1]: Zygosity.HOM,
            "1:25317062_T_C": Zygosity.HOM,
        }
        changed = _modify_variant_pool_with_large_indel(
            pool, "HG03198", "RHD", exchange_tokens=frozenset(SIXTEEN_KB_PAIR)
        )
        self.assertEqual(changed["1:25317062_T_C"], Zygosity.HEM)
        self.assertEqual(changed[SIXTEEN_KB_PAIR[0]], Zygosity.HEM)
        self.assertEqual(changed[SEVENTY_KB_DELETION], Zygosity.HET)

    def phased_group(self, exchange_tokens):
        return BloodGroup(
            type="RHD",
            alleles={AlleleState.RAW: []},
            sample="a_sample",
            variant_pool={
                SIXTEEN_KB_PAIR[0]: Zygosity.HET,
                "1:25301061_C_G": Zygosity.HET,
            },
            variant_pool_phase={
                SIXTEEN_KB_PAIR[0]: "0/1",
                "1:25301061_C_G": "1|0",
            },
            variant_pool_phase_set={
                SIXTEEN_KB_PAIR[0]: ".",
                "1:25301061_C_G": "25112958",
            },
            exchange_tokens=exchange_tokens,
        )

    def test_no_phase_is_inferred_for_an_exchange(self):
        bg = modify_phase_of_large_indel(
            {"RHD": self.phased_group(frozenset(SIXTEEN_KB_PAIR))}, phased=True
        )["RHD"]
        self.assertEqual(bg.variant_pool_phase[SIXTEEN_KB_PAIR[0]], "0/1")
        self.assertEqual(bg.variant_pool_phase_set[SIXTEEN_KB_PAIR[0]], ".")

    def test_phase_is_inferred_for_the_same_token_from_a_row_of_its_own(self):
        bg = modify_phase_of_large_indel(
            {"RHD": self.phased_group(frozenset())}, phased=True
        )["RHD"]
        self.assertEqual(bg.variant_pool_phase[SIXTEEN_KB_PAIR[0]], "0|1")
        self.assertEqual(bg.variant_pool_phase_set[SIXTEEN_KB_PAIR[0]], "25112958")

    def test_blood_groups_carry_the_exchange_tokens(self):
        made = make_blood_groups({"RHD": []}, "a_sample", frozenset(SIXTEEN_KB_PAIR))
        self.assertEqual(made["RHD"].exchange_tokens, frozenset(SIXTEEN_KB_PAIR))
        self.assertEqual(
            make_blood_groups({"RHD": []}, "a_sample")["RHD"].exchange_tokens,
            frozenset(),
        )


if __name__ == "__main__":
    unittest.main()
