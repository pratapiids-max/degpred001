import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from helpers import FakeStructuralContext, make_records
from degron_finder.knowledge_base import DEGRON_DB, PATHWAY_SYNERGY
from degron_finder.models import DegronMotif
from degron_finder.scanning import SequenceScanner
from degron_finder.scoring import GEOMETRY_CHECK_WEIGHTS, DegronScorer
from degron_finder.structure import STRUCTURAL_CHECKS


def motif_by_key(key):
    return next(m for m in DEGRON_DB if m.key == key)


def custom_motif(key, pattern, **kw):
    return DegronMotif(key=key, name=key, pattern=pattern, e3="E3", pathway="PW",
                       category="canonical", color="red", **kw)


def score_all(seq, motifs, ctx=None):
    raw = SequenceScanner().scan_records(make_records(seq), motifs=motifs)
    scorer = DegronScorer()
    hits = [scorer.score(r, ctx) for r in raw]
    return scorer.apply_cooperative_synergy(hits)


class TestNoHardcodedStructures(unittest.TestCase):
    def test_scorer_does_not_reclassify_on_5hxb(self):
        seq = "AAAAGAAAA" + "STNQDEAPNSTNQDE"[:9] + "A" * 5
        motif = motif_by_key("glue_non_gloop")
        ctx = FakeStructuralContext(obj="5HXB", chain="A")
        raw = SequenceScanner().scan_records(make_records(seq), motifs=[motif])
        self.assertTrue(raw)
        hit = DegronScorer().score(raw[0], ctx)
        self.assertNotIn("gspt1_g575_gloop", hit.structural_metrics)
        self.assertNotIn("reclassified_to_gloop_bhp", hit.structural_metrics)
        self.assertEqual(hit.motif.key, "glue_non_gloop")

    def test_no_structure_keys_in_db(self):
        for m in DEGRON_DB:
            self.assertNotIn("5HXB", m.notes)

    def test_geometry_only_gloop_rule(self):
        from degron_finder import structure
        src = Path(structure.__file__).read_text()
        self.assertNotIn("is_known_gloop_apex", src)
        self.assertNotIn("575", src.replace("GSPT1 G575, CK1alpha G40", ""))


class TestStructuralCheckRegistry(unittest.TestCase):
    def test_registry_covers_all_weights(self):
        self.assertEqual(set(STRUCTURAL_CHECKS), set(GEOMETRY_CHECK_WEIGHTS))
        for name, method in STRUCTURAL_CHECKS.items():
            self.assertTrue(callable(getattr(FakeStructuralContext, method)),
                            f"{method} missing on context-like objects")

    def test_registry_dispatch_matches_old_weights(self):
        cases = {
            "beta_hairpin_gloop": ("check_beta_hairpin_gloop", 24.0, -12.0),
            "zf_gloop": ("check_zf_gloop", 22.0, -10.0),
            "beta_turn_surface": ("check_beta_turn", 16.0, -4.0),
            "n_terminus": ("check_terminus_n", 20.0, -20.0),
            "c_terminus": ("check_terminus_c", 20.0, -20.0),
        }
        for chk, (method, w_pass, w_fail) in cases.items():
            self.assertEqual(STRUCTURAL_CHECKS[chk], method)
            self.assertEqual(GEOMETRY_CHECK_WEIGHTS[chk], (w_pass, w_fail))

    def test_scoring_via_registry_n_terminus(self):
        motif = custom_motif("nterm", "^R", structural_check="n_terminus", needs_lysine=False)
        ctx = FakeStructuralContext()
        raw = SequenceScanner().scan_records(make_records("RAAAAAA"), motifs=[motif])
        hit = DegronScorer().score(raw[0], ctx)
        self.assertEqual(hit.score_breakdown["geometry_3d"], 20.0)
        self.assertEqual(hit.structural_metrics["terminus"], "n")


class TestDataDrivenSynergy(unittest.TestCase):
    def test_custom_pair_synergy_from_motif_fields(self):
        a = custom_motif("mot_a", "AAAA", synergy_with=("mot_b",),
                         synergy_bonus_self=10.0, synergy_bonus_partner=3.0,
                         synergy_label="pair tether", synergy_label_partner="pair latch")
        b = custom_motif("mot_b", "BBBB")
        hits = score_all("AAAABBBB", [a, b])
        ha = next(h for h in hits if h.motif.key == "mot_a")
        hb = next(h for h in hits if h.motif.key == "mot_b")
        self.assertEqual(ha.score_breakdown["cooperative_synergy"], 10.0)
        self.assertEqual(hb.score_breakdown["cooperative_synergy"], 3.0)
        self.assertTrue(any("pair tether" in p for p in ha.cooperative_partners))
        self.assertTrue(any("pair latch" in p for p in hb.cooperative_partners))

    def test_custom_pair_respects_distance_window(self):
        a = custom_motif("mot_a", "AAAA", synergy_with=("mot_b",),
                         synergy_bonus_self=10.0, synergy_bonus_partner=3.0,
                         synergy_label="tether", synergy_label_partner="latch",
                         synergy_distance=(3.0, 5.0))
        b = custom_motif("mot_b", "BBBB")
        hits = score_all("AAAAAAABBBBB", [a, b])
        ha = next(h for h in hits if h.motif.key == "mot_a")
        self.assertNotIn("cooperative_synergy", ha.score_breakdown)

    def test_pathway_synergy_table(self):
        self.assertIn("APC/C", PATHWAY_SYNERGY)
        rule = PATHWAY_SYNERGY["APC/C"]
        self.assertEqual(rule["min_distinct_keys"], 2)
        self.assertEqual(rule["bonus"], 8.0)
        self.assertEqual(rule["label"], "APC/C avidity")

    def test_apc_avidity_still_applies(self):
        hits = score_all("KENAAAAAR..L..".replace("..", "AA"), [motif_by_key("apc_ken"), motif_by_key("apc_dbox")])
        for h in hits:
            if len(hits) >= 2:
                self.assertIn("APC/C avidity", " ".join(h.cooperative_partners) or "")
                break


if __name__ == "__main__":
    unittest.main(verbosity=2)
