"""A whole-gene RHD deletion beside an exchange into RHCE, read from depth.

A sample with RHD deleted on one chromosome and a stretch of RHD given to RHCE
on the other shows the two added together in depth: losses over RHD except
the stretch given, where the exchange puts a copy back, and a loss over the
stretch of RHCE replaced. No gain is written.

    - The RHD loss rows that begin at the start of a recorded shape of the
      deletion, or end at its end, are read as the deletion where a loss at
      RHCE holds the same-numbered coding exon for every RHD coding exon they
      leave out; RHD exon 10 need be held by neither.
    - The deletion has the fewest copies lost on any of its RHD rows; a row
      whose exons a loss at RHCE holds is first counted with the copies lost
      there, up to the most on any other row.
    - It carries the FILTER values of the RHCE loss only where it is read
      through that loss. Rows read without it stay as they were.
    - The RHCE loss and the stretch of RHD left out, or with fewer copies
      lost, are matched to a pair of definitions as a loss and a gain are.

The rows are those of named samples in their short-read files (GRCh38), with
INFO cut down to the fields the reader uses and the row ids shortened. Rows
said to be made up are in no file measured. With the cut-down tables used
here a copy of RHD that is not deleted is written ``RHD*10.00``.
"""

import unittest

import pandas as pd
from loguru import logger

from rbceq2.core_logic.large_variants import (
    CodingExon,
    LossBesideDeletionMatch,
    SvEvent,
    SvMatcher,
    SvReader,
    deletions_beside_exchanges,
    load_coding_exons,
    load_db_defs,
    load_forms,
    losses_and_gains_of_file,
    pair_defs,
    select_best_per_vcf,
)
from rbceq2.core_logic.utils import sub_alleles_relationships
from rbceq2.db.db import Db, build_antigen_map_for_checks, prepare_db
from rbceq2.main import find_hits, parse_args

COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SAMPLE"]
DELETION = "database=1:25272547_DEL_59419 "
ENTERED = "Selected SV evidence: sample=named_sample "
NAMED = "SV row matched to no definition: sample=named_sample "


def copy_number_row(pos, end, alt, sample, claim="D", filter_value="PASS"):
    signed = pos - end if alt == "<DEL>" else end - pos
    return (
        "chr1", pos, f"ROW.{pos}", "N", alt, "50", filter_value,
        f"SVLEN={signed};SVTYPE=CNV;END={end};SVCLAIM={claim}", "GT:CN", sample,
    )


def loss(pos, end, sample="0/1:1", **more):
    return copy_number_row(pos, end, "<DEL>", sample, **more)


def gain(pos, end, sample="./1:3", **more):
    return copy_number_row(pos, end, "<DUP>", sample, **more)


# NA12766: the deletion on one chromosome and RHD exons 2 to 9 given to RHCE
# on the other. One RHD row, over exon 1; the RHCE loss holds exons 2 to 9.
NA12766 = (loss(25271073, 25283065), loss(25366423, 25410249))
# HG00096: a recorded shape that ends short, and a short failing RHCE loss.
HG00096 = (
    loss(25271073, 25316538),
    loss(25366423, 25375889, filter_value="cnvLength"),
)
# HG00100: a run that leaves RHD exon 2 out, and a short failing RHCE loss.
HG00100 = (
    loss(25271073, 25283065),
    loss(25288042, 25331683),
    loss(25405352, 25410249, filter_value="cnvLength;cnvLikelihoodRatio"),
)
# HG01596: a run that leaves RHD exons 2 and 3 out, and a passing RHCE loss.
HG01596 = (
    loss(25271073, 25283065),
    loss(25292012, 25331683),
    loss(25399352, 25410249),
)
# HG02971: the deletion beside an exchange the other way, into RHD.
HG02971 = (
    loss(25271073, 25294011),
    loss(25294315, 25310557, "1/1:0"),
    loss(25310558, 25331683),
    gain(25381890, 25399049),
)

# Made up, one for each pair of definitions that states an exchange into
# RHCE: the RHD rows of the deletion on the other chromosome, the RHCE loss,
# the two tokens and how the two are matched.
DEFINED_EXCHANGES = {
    "RHCE*02.08.02": (
        (loss(25271073, 25302500),),
        loss(25362500, 25389500),
        "1:25362526_DEL_26587+1:25303321_INS_28645",
        "RHCE:6-10<RHD:6-10",
    ),
    "RHCE*01.29": (
        (loss(25271073, 25300000), loss(25323001, 25331683)),
        loss(25370000, 25392500),
        "1:25370466_DEL_21675+1:25300943_INS_21017",
        "RHCE:4-9<RHD:4-9",
    ),
    "RHCE*02N.08": (
        (loss(25271073, 25289000), loss(25323001, 25331683)),
        loss(25369500, 25403500),
        "1:25370466_DEL_32280+1:25290638_INS_31322",
        "RHCE:3-9<RHD:3-9",
    ),
    "RHCE*02N.07": (
        (loss(25271073, 25289000), loss(25318000, 25331683)),
        loss(25375000, 25403500),
        "1:25375348_DEL_27398+1:25290637_INS_26439",
        "RHCE:3-8<RHD:3-8",
    ),
    "RHCE*01.34": (
        (loss(25271073, 25300000), loss(25307500, 25331683)),
        loss(25385000, 25392800),
        "1:25385710_DEL_6431+1:25300945_INS_5784",
        "RHCE:4-7<RHD:4-7",
    ),
    "RHCE*01.44": (
        (loss(25271073, 25301300), loss(25303600, 25331683)),
        loss(25388900, 25391000),
        "1:25388974_DEL_1940+1:25301518_INS_1940",
        "RHCE:5-6<RHD:5-6",
    ),
    "RHCE*03.02": (
        (loss(25292000, 25331683),),
        loss(25402000, 25421500),
        "1:25402595_DEL_18269+1:25272547_INS_18244",
        "RHCE:1-3<RHD:1-3",
    ),
}


class ThroughTheProgram(unittest.TestCase):
    """Rows through find_hits, as one sample, with the forms file as shipped."""

    @classmethod
    def setUpClass(cls):
        cls.db = Db(ref="GRCh38", df=prepare_db())
        kn = {"KN": [a for a in cls.db.make_alleles() if a.blood_group == "KN"]}
        relationships, bg_type = sub_alleles_relationships(kn, "KN")
        cls.relationships = {bg_type: relationships}
        cls.ant_mapping = build_antigen_map_for_checks(cls.db.df)

    def run_rows(self, *rows, flags=()):
        lines = []
        sink = logger.add(lines.append, level="DEBUG", format="{message}")
        table = pd.DataFrame([[str(cell) for cell in row] for row in rows], columns=COLUMNS)
        try:
            result = find_hits(
                self.db, (table, "named_sample"),
                args=parse_args(["--reference_genome", "GRCh38", "--RH", *flags]),
                allele_relationships=self.relationships, excluded=[],
                ant_mapping=self.ant_mapping,
            )
        finally:
            logger.remove(sink)
        _, genotypes, _, _, _, _ = result
        written = [str(line).strip() for line in lines]
        entered = [line.removeprefix(ENTERED) for line in written if ENTERED in line]
        named = [line.removeprefix(NAMED) for line in written if NAMED in line]
        return genotypes, entered, named

    def the_deletion(self, entered):
        found = [line for line in entered if line.startswith(DELETION)]
        self.assertEqual(len(found), 1, entered)
        return found[0]


class TestTheDeletionIsReadThroughTheLossAtRhce(ThroughTheProgram):
    def test_na12766_one_rhd_row_and_a_loss_over_rhce_exons_2_to_9(self):
        genotypes, entered, named = self.run_rows(*NA12766)
        self.assertEqual(
            self.the_deletion(entered),
            DELETION + "source=1:25271073_loss_25283065 POS=25271073 END=25283065 "
            "SVLEN=0 GT=0/1 PS=. FILTER=PASS "
            "matched_by=form(sv_forms.tsv:11)+lost_beside(RHCE:2-9) claim=D "
            "rows=loss=1:25271073-25283065(GT=0/1,CN=1) "
            "beside=loss=1:25366423-25410249(GT=0/1,CN=1)",
        )
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        # No pair of definitions replaces RHCE exons 2 to 9: nothing is
        # entered for the exchange and the RHCE loss keeps its line.
        self.assertEqual(len(entered), 1)
        self.assertEqual(
            named,
            ["loss=1:25366423-25410249(RHCE:2-9,GT=0/1,CN=1) SVLEN=-43826 "
             "FILTER=PASS claim=D"],
        )

    def test_na12766_in_a_file_of_many_samples(self):
        # Its joint file also holds the whole-gene loss row of other samples,
        # on which NA12766 calls no alternate allele. That row is matched to
        # the deletion and states nothing in this sample; it does not stop
        # the reading and gives way to it.
        for uncalled in ("0/0:2", "./.:."):
            with self.subTest(uncalled=uncalled):
                genotypes, entered, named = self.run_rows(
                    loss(25271073, 25331683, uncalled), *NA12766
                )
                self.assertIn(
                    "source=1:25271073_loss_25283065 POS=25271073 END=25283065 "
                    "SVLEN=0 GT=0/1 PS=. FILTER=PASS "
                    "matched_by=form(sv_forms.tsv:11)+lost_beside(RHCE:2-9)",
                    self.the_deletion(entered),
                )
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
                self.assertEqual(len(named), 1)

    def test_made_up_it_carries_the_filter_of_the_rhce_loss(self):
        _, entered, _ = self.run_rows(
            NA12766[0], loss(25366423, 25410249, filter_value="cnvLength"),
            flags=("--no_filter",),
        )
        self.assertIn(" FILTER=cnvLength ", self.the_deletion(entered))

    def test_made_up_it_carries_the_filter_of_its_rhd_rows_too(self):
        _, entered, _ = self.run_rows(
            loss(25271073, 25283065, filter_value="cnvQual"),
            loss(25366423, 25410249, filter_value="cnvLength"),
            flags=("--no_filter",),
        )
        self.assertIn(" FILTER=cnvLength;cnvQual ", self.the_deletion(entered))

    def test_made_up_rows_that_end_at_the_end_of_a_shape(self):
        # The start of RHD left out (exons 1 to 3) and lost at RHCE.
        rhd_rows, rhce_loss, _, _ = DEFINED_EXCHANGES["RHCE*03.02"]
        genotypes, entered, _ = self.run_rows(*rhd_rows, rhce_loss)
        self.assertIn(
            "matched_by=form(sv_forms.tsv:11)+lost_beside(RHCE:1-3)",
            self.the_deletion(entered),
        )
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_made_up_rhd_exon_10_need_be_held_by_neither(self):
        # As NA12766 with a second RHD row that stops before exon 10.
        _, entered, _ = self.run_rows(
            NA12766[0], loss(25283066, 25284400), NA12766[1]
        )
        self.assertIn("+lost_beside(RHCE:2-9)", self.the_deletion(entered))


class TestRowsThatAreNotReadSo(ThroughTheProgram):
    def assert_no_deletion(self, *rows):
        genotypes, entered, _ = self.run_rows(*rows)
        self.assertEqual([line for line in entered if line.startswith(DELETION)], [])
        self.assertEqual(genotypes["RHD"], "RHD*10.00/RHD*10.00")

    def test_made_up_the_rhd_row_with_no_loss_at_rhce(self):
        self.assert_no_deletion(NA12766[0])

    def test_made_up_an_exon_left_out_that_no_rhce_loss_holds(self):
        # The RHCE loss stops before RHCE exon 2; RHD exon 2 is left out.
        self.assert_no_deletion(NA12766[0], loss(25366423, 25405000))

    def test_made_up_rows_that_reach_neither_end_of_a_shape(self):
        self.assert_no_deletion(loss(25272073, 25283065), NA12766[1])

    def test_made_up_rows_that_leave_no_exon_out_but_exon_10(self):
        # Exons 1 to 9 lost, ending 1 kb before the nearest recorded end:
        # there is no exon for a loss at RHCE to account for.
        self.assert_no_deletion(loss(25271073, 25322000), NA12766[1])

    def test_made_up_rhd_rows_that_overlap(self):
        self.assert_no_deletion(
            NA12766[0], loss(25283000, 25284400), NA12766[1]
        )


class TestRowsReadWithoutTheRhceLossStayAsTheyWere(ThroughTheProgram):
    def test_hg00096_a_shape_that_ends_short_keeps_its_filter(self):
        genotypes, entered, named = self.run_rows(*HG00096)
        line = self.the_deletion(entered)
        self.assertIn(" FILTER=PASS matched_by=form(sv_forms.tsv:19) claim=D", line)
        self.assertNotIn("beside=", line)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")
        self.assertEqual(len(named), 1)

    def test_hg00100_a_run_that_leaves_exon_2_out_keeps_its_filter(self):
        _, entered, _ = self.run_rows(*HG00100)
        line = self.the_deletion(entered)
        self.assertIn(" FILTER=PASS matched_by=form(sv_forms.tsv:11) claim=D", line)
        self.assertNotIn("beside=", line)

    def test_hg01596_a_run_that_leaves_exons_2_and_3_out(self):
        _, entered, named = self.run_rows(*HG01596)
        line = self.the_deletion(entered)
        self.assertIn(" GT=0/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:11) ", line)
        self.assertNotIn("beside=", line)
        # No pair replaces RHCE exons 2 and 3.
        self.assertEqual(len(entered), 1)
        self.assertEqual(len(named), 1)

    def test_hg02971_the_exchange_the_other_way_is_read_as_before(self):
        genotypes, entered, _ = self.run_rows(*HG02971)
        self.assertIn(" GT=0/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:11) ",
                      self.the_deletion(entered))
        self.assertTrue(
            any("matched_by=exons_lost_and_gained(RHD:4-7<RHCE:4-7)" in line
                for line in entered),
            entered,
        )


class TestCopiesAreCountedWithThoseLostAtRhce(ThroughTheProgram):
    # Made up: both RHD copies deleted and one RHCE copy carrying RHD exons 2
    # to 9. RHD has no copies at its two ends and one over the stretch given.
    BOTH_COPIES = (
        loss(25271073, 25283065, "1/1:0"),
        loss(25283066, 25324565),
        loss(25324566, 25331683, "1/1:0"),
    )

    def test_made_up_the_deletion_is_on_both_copies(self):
        genotypes, entered, _ = self.run_rows(*self.BOTH_COPIES, NA12766[1])
        line = self.the_deletion(entered)
        self.assertIn(" GT=1/1 PS=. FILTER=PASS ", line)
        self.assertIn("matched_by=form(sv_forms.tsv:11)+lost_beside(RHCE:2-9)", line)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*01N.01")

    def test_made_up_without_the_loss_at_rhce_it_is_on_one_copy(self):
        genotypes, entered, _ = self.run_rows(*self.BOTH_COPIES)
        line = self.the_deletion(entered)
        self.assertIn(" GT=0/1 PS=. FILTER=PASS matched_by=form(sv_forms.tsv:11) ", line)
        self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_made_up_a_loss_at_rhce_over_part_of_the_row_is_not_counted(self):
        _, entered, _ = self.run_rows(*self.BOTH_COPIES, loss(25366423, 25405000))
        self.assertIn(" GT=0/1 ", self.the_deletion(entered))

    def test_made_up_the_filter_of_the_rhce_loss_is_carried(self):
        _, entered, _ = self.run_rows(
            *self.BOTH_COPIES, loss(25366423, 25410249, filter_value="cnvLength"),
            flags=("--no_filter",),
        )
        line = self.the_deletion(entered)
        self.assertIn(" GT=1/1 PS=. FILTER=cnvLength ", line)

    def test_made_up_the_exchange_is_entered_once_beside_both_copies(self):
        rhd_rows = (
            loss(25271073, 25289000, "1/1:0"),
            loss(25289001, 25323000),
            loss(25323001, 25331683, "1/1:0"),
        )
        _, entered, _ = self.run_rows(*rhd_rows, loss(25369500, 25403500))
        self.assertIn(" GT=1/1 ", self.the_deletion(entered))
        exchange = [line for line in entered if "_INS_" in line]
        self.assertEqual(len(exchange), 1, entered)
        self.assertIn(
            "copies_lost=1 copies_kept=1 GT=0/1 PS=. FILTER=PASS "
            "matched_by=exons_lost_and_kept_beside_deletion(RHCE:3-9<RHD:3-9)",
            exchange[0],
        )


class TestTheExchangeIsMatchedToAPair(ThroughTheProgram):
    def test_made_up_every_defined_exchange_into_rhce_beside_the_deletion(self):
        for allele, (rhd_rows, rhce_loss, tokens, exons) in DEFINED_EXCHANGES.items():
            with self.subTest(allele=allele):
                genotypes, entered, named = self.run_rows(*rhd_rows, rhce_loss)
                self.assertIn(" GT=0/1 ", self.the_deletion(entered))
                exchange = [
                    line for line in entered if line.startswith(f"database={tokens} ")
                ]
                self.assertEqual(len(exchange), 1, entered)
                self.assertIn(
                    "copies_lost=1 copies_kept=1 GT=0/1 PS=. FILTER=PASS "
                    f"matched_by=exons_lost_and_kept_beside_deletion({exons})",
                    exchange[0],
                )
                self.assertEqual(named, [])
                self.assertEqual(genotypes["RHD"], "RHD*01N.01/RHD*10.00")

    def test_made_up_the_same_pairs_with_no_deletion_are_read_from_a_gain(self):
        # The loss-and-gain reading is untouched: RHCE*02N.08 with a gain row.
        _, entered, _ = self.run_rows(
            gain(25289001, 25323000), loss(25369500, 25403500)
        )
        self.assertEqual(len(entered), 1)
        self.assertIn("matched_by=exons_lost_and_gained(RHCE:3-9<RHD:3-9)", entered[0])

    def test_made_up_a_loss_that_holds_one_exon_more_matches_no_pair(self):
        # RHCE exons 2 to 9 lost beside a deletion that leaves RHD 3 to 9 out.
        rhd_rows, _, tokens, _ = DEFINED_EXCHANGES["RHCE*02N.08"]
        _, entered, named = self.run_rows(*rhd_rows, NA12766[1])
        self.assertEqual(len(entered), 1)
        self.assertIn("+lost_beside(RHCE:2-9)", self.the_deletion(entered))
        self.assertEqual(len(named), 1)

    def test_made_up_the_exchange_carries_the_filter_of_both(self):
        rhd_rows, _, tokens, _ = DEFINED_EXCHANGES["RHCE*01.34"]
        _, entered, _ = self.run_rows(
            rhd_rows[0], loss(25307500, 25331683, filter_value="cnvQual"),
            loss(25385000, 25392800, filter_value="cnvLength"),
            flags=("--no_filter",),
        )
        exchange = [line for line in entered if line.startswith(f"database={tokens} ")]
        self.assertEqual(len(exchange), 1, entered)
        self.assertIn(" FILTER=cnvLength;cnvQual ", exchange[0])
        # The deletion is a run read without the RHCE loss: its own FILTER.
        self.assertIn(" FILTER=cnvQual matched_by=form(sv_forms.tsv:11) ",
                      self.the_deletion(entered))


class TestTheFunction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defs = load_db_defs(prepare_db(), svtoken_col="GRCh38")
        cls.matcher = SvMatcher(
            forms=load_forms(cls.defs, "GRCh38"), exons=load_coding_exons("GRCh38")
        )

    def read(self, *rows):
        events = list(SvReader(pd.DataFrame(list(rows), columns=COLUMNS)).events())
        best = select_best_per_vcf(self.matcher.match(self.defs, events))
        pairs = losses_and_gains_of_file(
            pair_defs(self.defs, self.matcher.exons), events, self.matcher.exons
        )
        return best, deletions_beside_exchanges(
            self.matcher, self.defs, events, best, pairs
        )

    def test_rows_it_does_not_read_are_given_back_as_they_came(self):
        for rows in (HG00096, HG00100, HG02971, (NA12766[0],)):
            best, read = self.read(*rows)
            self.assertEqual(len(read.matches), len(best))
            self.assertTrue(all(a is b for a, b in zip(read.matches, best)))
            self.assertEqual(read.exchanges, ())
            self.assertEqual(read.set_aside, ())

    def test_na12766_one_match_is_added_and_names_what_it_was_read_through(self):
        best, read = self.read(*NA12766)
        self.assertEqual(len(best), 0)
        (match,) = read.matches
        self.assertEqual(match.db.raw, "25272547_DEL_59419")
        self.assertEqual(match.variant, "1:25271073_loss_25283065")
        self.assertEqual([row.pos for row in match.vcf.pieces], [25271073])
        self.assertEqual([row.pos for row in match.beside], [25366423])
        self.assertEqual(
            sorted(exon.number for exon in match.beside_exons), list(range(2, 10))
        )

    def test_made_up_the_sources_of_an_exchange_keep_the_shape_of_a_token(self):
        rhd_rows, rhce_loss, _, _ = DEFINED_EXCHANGES["RHCE*02N.08"]
        _, read = self.read(*rhd_rows, rhce_loss)
        (exchange,) = read.exchanges
        self.assertIsInstance(exchange, LossBesideDeletionMatch)
        self.assertEqual(
            exchange.variants, ("1:25369500_loss_25403500", "1:25289000_kept_25323001")
        )
        self.assertEqual(exchange.copies, (1, 1))
        self.assertEqual((exchange.genotype, exchange.phase_set), ("0/1", "."))

    def test_grch37_has_no_recorded_depth_shape_so_nothing_is_read(self):
        defs = load_db_defs(prepare_db(), svtoken_col="GRCh37")
        matcher = SvMatcher(
            forms=load_forms(defs, "GRCh37"), exons=load_coding_exons("GRCh37")
        )
        events = list(SvReader(pd.DataFrame(list(NA12766), columns=COLUMNS)).events())
        pairs = losses_and_gains_of_file(
            pair_defs(defs, matcher.exons), events, matcher.exons
        )
        read = deletions_beside_exchanges(matcher, defs, events, [], pairs)
        self.assertEqual((read.matches, read.exchanges), ((), ()))


class TestBuiltNotRuled(ThroughTheProgram):
    """Behaviour as built that no ruling covers; pinned so a change is seen."""

    def test_made_up_a_typed_row_of_the_deletion_stops_the_reading(self):
        # A typed deletion of the whole gene and NA12766's two depth rows.
        typed = (
            "chr1", 25265487, "TYPED.1", "N", "<DEL>", "50", "PASS",
            "SVLEN=-70321;SVTYPE=DEL;END=25335808", "GT", "0/1",
        )
        _, entered, _ = self.run_rows(typed, *NA12766)
        line = self.the_deletion(entered)
        self.assertIn("source=1:25265487_del_70kb", line)
        self.assertNotIn("beside=", line)

    def test_made_up_the_exchange_is_unphased_though_the_rows_are_phased(self):
        rhd_rows = (
            ("chr1", 25271073, "R.1", "N", "<DEL>", "50", "PASS",
             "SVLEN=-17927;SVTYPE=CNV;END=25289000;SVCLAIM=D", "GT:CN:PS", "1|0:1:7"),
            ("chr1", 25323001, "R.2", "N", "<DEL>", "50", "PASS",
             "SVLEN=-8682;SVTYPE=CNV;END=25331683;SVCLAIM=D", "GT:CN:PS", "1|0:1:7"),
        )
        rhce_loss = (
            "chr1", 25369500, "R.3", "N", "<DEL>", "50", "PASS",
            "SVLEN=-34000;SVTYPE=CNV;END=25403500;SVCLAIM=D", "GT:CN:PS", "0|1:1:7",
        )
        _, entered, _ = self.run_rows(*rhd_rows, rhce_loss)
        self.assertIn(" GT=1|0 PS=7 ", self.the_deletion(entered))
        exchange = [line for line in entered if "_INS_" in line]
        self.assertIn(" GT=0/1 PS=. ", exchange[0])


if __name__ == "__main__":
    unittest.main()
