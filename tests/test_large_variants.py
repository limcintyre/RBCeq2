import unittest
import pandas as pd
from rbceq2.core_logic.large_variants import (
    _parse_length_unit,
    CodingExons,
    parse_db_token,
    SvDef,
    SvEvent,
    SvMatcher,
    MatchResult,
    ConfidenceInterval,
    _parse_info,
    _is_large_indel,
    SvReader,
    select_best_per_vcf,
)


class TestHelpers(unittest.TestCase):
    def test_parse_length_unit(self):
        self.assertEqual(_parse_length_unit("100"), 100)
        self.assertEqual(_parse_length_unit("1kb"), 1000)
        self.assertEqual(_parse_length_unit("1.5kb"), 1500)
        self.assertEqual(_parse_length_unit("1mb"), 1_000_000)
        self.assertEqual(_parse_length_unit("  500 bp "), 500)

        with self.assertRaises(ValueError):
            _parse_length_unit("100gb")  # Unhandled unit
        with self.assertRaises(ValueError):
            _parse_length_unit("abc")

    def test_parse_info(self):
        info_str = "SVTYPE=DEL;SVLEN=-500;IMPRECISE"
        res = _parse_info(info_str)
        self.assertEqual(res["SVTYPE"], "DEL")
        self.assertEqual(res["SVLEN"], "-500")
        self.assertEqual(res["IMPRECISE"], "True")
        self.assertEqual(_parse_info("."), {})
        self.assertEqual(_parse_info(""), {})

    def test_is_large_indel(self):
        # Threshold = 10
        # Small insertion
        self.assertFalse(_is_large_indel("A", "ACGT", 10))
        # Large insertion
        self.assertTrue(_is_large_indel("A", "A" * 12, 10))
        # Large deletion (REF is long)
        self.assertTrue(_is_large_indel("A" * 12, "A", 10))
        # Symbolic
        self.assertFalse(_is_large_indel("A", "<DEL>", 10))


class TestSvDef(unittest.TestCase):
    def test_parse_db_token_word_form(self):
        # 1:25272547_del_59kb
        res = parse_db_token("1", "25272547_del_59kb", "id1")
        self.assertIsNotNone(res)
        self.assertEqual(res.svtype, "DEL")
        self.assertEqual(res.length, 59000)
        self.assertEqual(res.pos, 25272547)
        self.assertEqual(res.id, "id1")

    def test_parse_db_token_seq_form_del(self):
        # DEL: REF > ALT
        ref = "A" * 20
        alt = "A"
        token = f"100_{ref}_{alt}"
        res = parse_db_token("1", token)
        self.assertEqual(res.svtype, "DEL")
        self.assertEqual(res.length, 19)

    def test_parse_db_token_seq_form_ins(self):
        # INS: ALT > REF
        ref = "A"
        alt = "A" * 20
        token = f"100_{ref}_{alt}"
        res = parse_db_token("1", token)
        self.assertEqual(res.svtype, "INS")
        self.assertEqual(res.length, 19)

    def test_parse_db_token_invalid(self):
        self.assertIsNone(parse_db_token("1", "invalid"))
        self.assertIsNone(parse_db_token("1", "100_bad_unit"))
        self.assertIsNone(parse_db_token("1", "notadigit_del_100"))

    def test_interval_property(self):
        # DEL: span = length
        d = SvDef("1", 100, "DEL", 50, "raw")
        self.assertEqual(d.interval, (100, 150))

        # INS: span = 1 (point)
        i = SvDef("1", 100, "INS", 50, "raw")
        self.assertEqual(i.interval, (100, 101))


class TestSvMatcher(unittest.TestCase):
    """The matcher on made-up figures.

    Rows of named samples through the matcher are in
    test_sv_matcher_worked_examples.py.
    """

    def setUp(self):
        self.matcher = SvMatcher(forms={}, exons=CodingExons("GRCh38", []))

    def _make_event(self, pos, end, svtype, length, **more):
        return SvEvent(
            chrom="1",
            pos=pos,
            end=end,
            svtype=svtype,
            svlen=length,
            alt="",
            id=".",
            qual=".",
            variant="var1",
            info={},
            **more,
        )

    def test_a_row_of_another_kind_is_not_matched(self):
        db = SvDef("1", 100, "DEL", 100, "raw")
        ev_del = self._make_event(100, 200, "DEL", -100)
        ev_ins = self._make_event(100, 100, "INS", 100)

        self.assertIsNotNone(self.matcher.fit(db, ev_del))
        self.assertIsNone(self.matcher.fit(db, ev_ins))

    def test_the_same_row_is_at_distance_zero(self):
        db = SvDef("1", 100, "DEL", 100, "raw")
        ev = self._make_event(100, 200, "DEL", -100)

        found = self.matcher.fit(db, ev)
        self.assertEqual((found.distance, found.pos_delta, found.len_delta), (0, 0, 0))
        self.assertEqual(found.matched_by, "token")
        self.assertIsNone(found.form)

    def test_distance_is_start_difference_plus_length_difference(self):
        # 100 bp definition: start within 200 bp, length within 20 bp.
        db = SvDef("1", 1000, "DEL", 100, "raw")
        ev = self._make_event(1030, 1145, "DEL", -115)

        found = self.matcher.fit(db, ev)
        self.assertEqual(
            (found.pos_delta, found.len_delta, found.distance), (30, 15, 45)
        )

    def test_length_limit_is_a_fifth_of_the_definition(self):
        db = SvDef("1", 100, "DEL", 100, "raw")

        def fitted(end, length):
            return self.matcher.fit(db, self._make_event(100, end, "DEL", length))

        self.assertIsNotNone(fitted(220, -120))
        self.assertIsNone(fitted(221, -121))
        self.assertIsNone(fitted(400, -300))

    def test_overlap_and_reported_interval_give_no_allowance(self):
        # 10 kb definition and a row 301 bp after it, of the same length. The
        # two overlap by 97% and the row reports a wide confidence interval.
        # Neither widens the 300 bp limit on the start.
        db = SvDef("1", 100000, "DEL", 10000, "raw")
        wide = ConfidenceInterval(left=-5000, right=5000)
        said = dict(cipos=wide, ciend=wide)
        inside = self._make_event(100300, 110300, "DEL", -10000, **said)
        outside = self._make_event(100301, 110301, "DEL", -10000, **said)

        self.assertIsNotNone(self.matcher.fit(db, inside))
        self.assertIsNone(self.matcher.fit(db, outside))

    def test_a_definition_no_row_is_matched_to_has_no_entry(self):
        db = SvDef("1", 100, "DEL", 100, "raw")
        far = self._make_event(5000, 5100, "DEL", -100)

        self.assertEqual(self.matcher.match([db], [far]), [])


class TestReader(unittest.TestCase):
    def test_sniffles_reader_basic(self):
        # Mock DataFrame
        data = {
            "CHROM": ["1", "1"],
            "POS": [100, 200],
            "ID": [".", "."],
            "REF": ["A", "A"],
            "ALT": ["<DEL>", "<INS>"],
            "QUAL": [".", "."],
            "INFO": ["SVTYPE=DEL;SVLEN=-50;END=150", "SVTYPE=INS;SVLEN=30"],
            "FORMAT": [".", "."],
            "SAMPLE": [".", "."],
            "variant": ["var1", "var2"],
        }
        df = pd.DataFrame(data)
        reader = SvReader(df)
        events = list(reader.events())

        self.assertEqual(len(events), 2)
        self.assertEqual(events[0].svtype, "DEL")
        self.assertEqual(events[0].size, 50)
        self.assertEqual(events[1].svtype, "INS")
        self.assertEqual(events[1].size, 30)

    def test_sniffles_reader_inferred_indel(self):
        # No SVTYPE, but huge ref/alt difference
        data = {
            "CHROM": ["1"],
            "POS": [100],
            "ID": ["."],
            "REF": ["A"],
            "ALT": ["A" * 51],  # +50bp INS
            "QUAL": ["."],
            "INFO": ["."],
            "FORMAT": ["."],
            "SAMPLE": ["."],
            "variant": ["var1"],
        }
        df = pd.DataFrame(data)
        reader = SvReader(df, min_size=10)
        events = list(reader.events())

        self.assertEqual(len(events), 1)
        self.assertEqual(events[0].svtype, "INS")
        self.assertEqual(events[0].svlen, 50)

    def test_bnd_cache_pairing(self):
        # BNDs usually come in pairs. The reader tries to yield them together.
        data = {
            "CHROM": ["1", "2"],
            "POS": [100, 500],
            "ID": ["bnd1", "bnd2"],
            "REF": ["N", "N"],
            "ALT": ["N]2:500]", "N]1:100]"],
            "QUAL": [".", "."],
            "INFO": ["SVTYPE=BND;MATEID=bnd2", "SVTYPE=BND;MATEID=bnd1"],
            "FORMAT": [".", "."],
            "SAMPLE": [".", "."],
            "variant": ["v1", "v2"],
        }
        df = pd.DataFrame(data)
        reader = SvReader(df)
        events = list(reader.events())

        # It should cache bnd1, then when bnd2 appears, yield both.
        self.assertEqual(len(events), 2)
        ids = {e.id for e in events}
        self.assertEqual(ids, {"bnd1", "bnd2"})

    def test_bnd_orphan(self):
        # TODO If a BND has no mate in the file (or logic fails), currently it is lost
        # (based on the code review bug). This test confirms current behavior
        # so if you fix it, this test will need updating (to expect 1 event).
        data = {
            "CHROM": ["1"],
            "POS": [100],
            "ID": ["bnd1"],
            "REF": ["N"],
            "ALT": ["N[2:500["],
            "QUAL": ["."],
            "INFO": ["SVTYPE=BND;MATEID=bnd2"], # bnd2 missing
            "FORMAT": ["."], # FIXED: length 1
            "SAMPLE": ["."], # FIXED: length 1
            "variant": ["v1"]
        }
        df = pd.DataFrame(data)
        reader = SvReader(df)
        events = list(reader.events())
        
        # CURRENT BEHAVIOR: Orphan BNDs sitting in cache are lost on exit
        self.assertEqual(len(events), 0) 


class TestSelection(unittest.TestCase):
    def test_select_best_per_vcf(self):
        near = SvDef("1", 100, "DEL", 100, "raw", id="allele1")
        far = SvDef("1", 110, "DEL", 110, "raw2", id="allele2")
        ev = SvEvent("1", 100, 200, "DEL", -100, "", "", "", "v1", {})

        # The same row matched to two definitions: one at its position and
        # length, one 10 bp away and 10 bp longer.
        m1 = MatchResult(near, ev, distance=0, pos_delta=0, len_delta=0, variant="v1")
        m2 = MatchResult(far, ev, distance=20, pos_delta=10, len_delta=10, variant="v1")

        for matches in ([m1, m2], [m2, m1]):
            best = select_best_per_vcf(matches)
            self.assertEqual(len(best), 1)
            self.assertEqual(best[0], m1)

    def test_select_best_equal_distance_goes_by_allele_name(self):
        db1 = SvDef("1", 100, "DEL", 100, "raw", id="A")
        db2 = SvDef("1", 100, "DEL", 100, "raw", id="B")
        ev = SvEvent("1", 100, 200, "DEL", -100, "", "", "", "v1", {})

        # Equal distance, made of start on one and of length on the other.
        # Neither start nor length is preferred; the allele name decides.
        m1 = MatchResult(db1, ev, distance=22, pos_delta=2, len_delta=20, variant="v1")
        m2 = MatchResult(db2, ev, distance=22, pos_delta=20, len_delta=2, variant="v1")

        for matches in ([m2, m1], [m1, m2]):
            best = select_best_per_vcf(matches)
            self.assertEqual(len(best), 1)
            self.assertEqual(best[0].db.id, "A")

    def test_each_row_keeps_its_own_match(self):
        db = SvDef("1", 100, "DEL", 100, "raw", id="A")
        first = SvEvent("1", 100, 200, "DEL", -100, "", "", "", "v1", {})
        second = SvEvent("1", 900, 1000, "DEL", -100, "", "", "", "v2", {})
        m1 = MatchResult(db, first, distance=0, pos_delta=0, len_delta=0, variant="v1")
        m2 = MatchResult(db, second, distance=5, pos_delta=5, len_delta=0, variant="v2")

        best = select_best_per_vcf([m2, m1])
        self.assertEqual([m.variant for m in best], ["v1", "v2"])


if __name__ == "__main__":
    unittest.main()
