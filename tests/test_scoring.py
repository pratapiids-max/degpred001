import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from helpers import FakeStructuralContext, make_records
from degron_finder.knowledge_base import DEGRON_DB
from degron_finder.scanning import SequenceScanner
from degron_finder.scoring import DegronScorer


def motif_by_key(key):
    return next(m for m in DEGRON_DB if m.key == key)


def score_first(seq, key, ctx=None, **scan_kwargs):
    scanner = SequenceScanner()
    hits = scanner.scan_records(make_records(seq), motifs=[motif_by_key(key)], **scan_kwargs)
    assert hits, f"no raw hits for {key} in {seq}"
    scorer = DegronScorer()
    return scorer.score(hits[0], ctx)


class TestScoringNoContext(unittest.TestCase):
    def test_no_ctx_score_uses_motif_weight_plus_ptm_bonus(self):
        hit = score_first("AAAADEETGEAAAA", "keap1_etge")
        self.assertEqual(hit.score_breakdown["motif_specificity"], 45.0)
        self.assertEqual(hit.score_breakdown["ptm_context"], 0.0)
        self.assertEqual(hit.total_score, 55.0)  # 45 + 0 + 10 no-ctx bonus
        self.assertEqual(hit.confidence, "Medium")

    def test_missing_required_ptm_penalized(self):
        hit = score_first("AAALLAALAPA", "vhl_hyp")
        self.assertEqual(hit.score_breakdown["ptm_context"], -10.0)
        self.assertIn("Missing", hit.ptm_status)

    def test_verified_ptm_rewarded(self):
        recs = make_records("AAALLAALAPA", ptms={6: "HYDROXY"})
        scanner = SequenceScanner()
        raw = scanner.scan_records(recs, motifs=[motif_by_key("vhl_hyp")])
        assert raw
        hit = DegronScorer().score(raw[0], None)
        self.assertEqual(hit.score_breakdown["ptm_context"], 18.0)
        self.assertIn("Verified", hit.ptm_status)


class TestScoringWithContext(unittest.TestCase):
    def test_full_score_with_fake_context(self):
        ctx = FakeStructuralContext()
        hit = score_first("AAAADEETGEAAAA", "keap1_etge", ctx=ctx)
        b = hit.score_breakdown
        self.assertEqual(b["solvent_exposure"], 11.8)
        self.assertEqual(b["ubiquitin_acceptor_lys"], -4.0)  # no lysine in span, needs_lysine
        self.assertEqual(b["geometry_3d"], -4.0)  # beta_turn_surface check fails
        self.assertEqual(b["electrostatics"], 0.0)
        expected = round(sum(b.values()), 1)
        self.assertEqual(hit.total_score, expected)
        self.assertTrue(0.0 <= hit.total_score <= 100.0)

    def test_confidence_tiers(self):
        self.assertEqual(DegronScorer._tier(80.0), "High")
        self.assertEqual(DegronScorer._tier(50.0), "Medium")
        self.assertEqual(DegronScorer._tier(10.0), "Low")

    def test_score_clamped_to_100(self):
        hit = score_first("AAAADEETGEAAAA", "keap1_etge", ctx=FakeStructuralContext())
        self.assertLessEqual(hit.total_score, 100.0)


class TestCooperativeSynergy(unittest.TestCase):
    def test_keap1_two_site_synergy(self):
        scanner = SequenceScanner()
        motifs = [motif_by_key("keap1_etge"), motif_by_key("keap1_dlg")]
        recs = make_records("DEETGE" + "A" * 20 + "DLG" + "A" * 5)
        raw = scanner.scan_records(recs, motifs=motifs)
        scorer = DegronScorer()
        hits = [scorer.score(r, None) for r in raw]
        hits = scorer.apply_cooperative_synergy(hits)
        dlg = next(h for h in hits if h.motif.key == "keap1_dlg")
        etge = next(h for h in hits if h.motif.key == "keap1_etge")
        self.assertTrue(any("KEAP1 two-site tether" in p for p in dlg.cooperative_partners))
        self.assertTrue(any("KEAP1 latch" in p for p in etge.cooperative_partners))
        self.assertGreater(dlg.score_breakdown.get("cooperative_synergy", 0.0), 0.0)

    def test_synergy_not_applied_when_too_far(self):
        scanner = SequenceScanner()
        motifs = [motif_by_key("keap1_etge"), motif_by_key("keap1_dlg")]
        recs = make_records("DEETGE" + "A" * 200 + "DLG")
        raw = scanner.scan_records(recs, motifs=motifs)
        scorer = DegronScorer()
        hits = [scorer.score(r, None) for r in raw]
        hits = scorer.apply_cooperative_synergy(hits)
        dlg = next(h for h in hits if h.motif.key == "keap1_dlg")
        self.assertEqual(dlg.cooperative_partners, [])

    def test_hits_sorted_by_score(self):
        scanner = SequenceScanner()
        motifs = [m for m in DEGRON_DB if m.key in ("keap1_etge", "apc_ken")]
        recs = make_records("KENAADEETGE")
        raw = scanner.scan_records(recs, motifs=motifs)
        scorer = DegronScorer()
        hits = scorer.apply_cooperative_synergy([scorer.score(r, None) for r in raw])
        scores = [h.total_score for h in hits]
        self.assertEqual(scores, sorted(scores, reverse=True))


if __name__ == "__main__":
    unittest.main(verbosity=2)
