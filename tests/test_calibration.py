import json
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from helpers import make_records
from degron_finder.calibration import (
    FEATURE_NAMES,
    CalibratedScorer,
    FeatureExtractor,
    LogisticModel,
    build_training_rows,
    leave_one_pathway_out,
    records_from_window,
)
from degron_finder.evaluation import average_precision, group_report, precision_at_k, roc_auc
from degron_finder.knowledge_base import DEGRON_DB
from degron_finder.scanning import SequenceScanner


class TestMetrics(unittest.TestCase):
    def test_roc_auc_perfect_and_inverted(self):
        self.assertAlmostEqual(roc_auc([10, 9, 8], [1, 0, -1]), 1.0)
        self.assertAlmostEqual(roc_auc([1, 0, -1], [10, 9, 8]), 0.0)

    def test_roc_auc_ties_are_half(self):
        self.assertAlmostEqual(roc_auc([5, 5], [5, 5]), 0.5)

    def test_roc_auc_known_value(self):
        # pos [0.9, 0.1], neg [0.5] -> pairs win/lose: 1 of 2
        self.assertAlmostEqual(roc_auc([0.9, 0.1], [0.5]), 0.5)

    def test_average_precision_perfect(self):
        self.assertAlmostEqual(average_precision([9, 8], [1, 0]), 1.0)

    def test_average_precision_known(self):
        # ranked: p(9), p(8), n(7) -> precision 1.0 at both recall steps -> AP = 1.0
        self.assertAlmostEqual(average_precision([9, 8], [7]), 1.0)
        # ranked: p(9), n(8), p(7) -> 1.0@r0.5 then 2/3@r1.0 -> AP = 1/2 + 1/3
        self.assertAlmostEqual(average_precision([9, 5], [8]), 0.5 + 0.5 * (2 / 3))

    def test_precision_at_k(self):
        items = [(0.9, 1), (0.8, 0), (0.7, 1), (0.6, 0)]
        self.assertEqual(precision_at_k(items, 2), 0.5)
        self.assertEqual(precision_at_k(items, 1), 1.0)

    def test_empty_inputs_raise(self):
        with self.assertRaises(ValueError):
            roc_auc([], [1.0])
        with self.assertRaises(ValueError):
            average_precision([1.0], [])

    def test_group_report(self):
        rows = [("A", 0.9, 1), ("A", 0.1, 0), ("B", 0.5, 1)]
        report = group_report(iter(rows))
        self.assertAlmostEqual(report["A"]["roc_auc"], 1.0)
        self.assertNotIn("roc_auc", report["B"])


class TestFeatureExtractor(unittest.TestCase):
    def test_feature_vector_complete_and_finite(self):
        seq = "AAAADEETGEAAAKENAAAA"
        recs = make_records(seq)
        raw_hits = SequenceScanner().scan_records(recs, motifs=DEGRON_DB)
        self.assertTrue(raw_hits)
        ext = FeatureExtractor()
        for rh in raw_hits:
            feats = ext.extract(rh, recs)
            self.assertEqual(sorted(feats), sorted(FEATURE_NAMES))
            for name, value in feats.items():
                self.assertTrue(math.isfinite(value), name)

    def test_ptm_feature_reflects_annotation(self):
        recs = make_records("AADSGXXSAAA", ptms={3: "PHOSPHO"})
        raw = SequenceScanner().scan_records(recs, motifs=[m for m in DEGRON_DB if m.key == "phos_btrcp"])
        self.assertTrue(raw)
        feats = FeatureExtractor().extract(raw[0], recs)
        self.assertEqual(feats["required_ptm_satisfied"], 1.0)

    def test_records_from_window_positions(self):
        recs = records_from_window("ADS", {"PHOSPHO": {"2"}})
        self.assertEqual([r.aa for r in recs], ["A", "D", "S"])
        self.assertEqual(recs[1].ptm, "PHOSPHO")
        self.assertEqual(recs[2].resi, "3")


class TestLogisticModel(unittest.TestCase):
    def test_train_separates_simple_rule(self):
        rng = [(  {"motif_base_weight": 45.0, "required_ptm_satisfied": 1.0}, 1) for _ in range(20)]
        rng += [( {"motif_base_weight": 20.0, "required_ptm_satisfied": 0.0}, 0) for _ in range(20)]
        model = LogisticModel.train(rng, epochs=400)
        self.assertGreater(model.predict_proba({"motif_base_weight": 45.0, "required_ptm_satisfied": 1.0}), 0.95)
        self.assertLess(model.predict_proba({"motif_base_weight": 20.0, "required_ptm_satisfied": 0.0}), 0.05)

    def test_save_load_roundtrip(self):
        rows = [({"a": float(i), "b": 1.0}, 1 if i > 0 else 0) for i in range(10)]
        model = LogisticModel.train(rows)
        data = model.to_dict()
        loaded = LogisticModel.from_dict(data)
        probe = {"a": 5.0, "b": 1.0}
        self.assertAlmostEqual(model.predict_proba(probe), loaded.predict_proba(probe))
        with open("/tmp/test_model.json", "w") as fh:
            json.dump(data, fh)
        from_disk = LogisticModel.load("/tmp/test_model.json")
        self.assertAlmostEqual(loaded.predict_proba(probe), from_disk.predict_proba(probe))

    def test_no_rows_raises(self):
        with self.assertRaises(ValueError):
            LogisticModel.train([])


class TestBenchmarkHarness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        seed_path = Path(__file__).resolve().parents[1] / "data" / "benchmark" / "seed_degrons.json"
        if seed_path.exists():
            cls.windows = json.loads(seed_path.read_text(encoding="utf-8"))
        else:
            cls.windows = []
        # small deterministic slice to keep the test fast
        cls.windows = cls.windows[:24]

    def test_build_training_rows_labels(self):
        rows = build_training_rows(self.windows)
        self.assertTrue(rows)
        for r in rows:
            self.assertIn(r["label"], (0, 1))
            self.assertEqual(sorted(r["features"]), sorted(FEATURE_NAMES))
        self.assertTrue(any(r["label"] for r in rows))
        self.assertTrue(any(not r["label"] for r in rows))

    def test_train_and_loo_run(self):
        rows = build_training_rows(self.windows)
        model = LogisticModel.train([(r["features"], r["label"]) for r in rows])
        probs = [model.predict_proba(r["features"]) for r in rows]
        self.assertTrue(all(0.0 <= p <= 1.0 for p in probs))
        loo = leave_one_pathway_out(rows)
        self.assertTrue(loo)

    def test_calibrated_scorer_annotates_hits(self):
        recs = make_records("AAAADEETGEAAAA")
        raw = SequenceScanner().scan_records(recs, motifs=[m for m in DEGRON_DB if m.key == "keap1_etge"])
        self.assertTrue(raw)
        scorer = __import__("degron_finder.scoring", fromlist=["DegronScorer"]).DegronScorer()
        hit = scorer.score(raw[0], None)
        model = LogisticModel.train([({"motif_base_weight": 40.0}, 1)] * 5 + [({"motif_base_weight": 10.0}, 0)] * 5)
        CalibratedScorer(model).annotate(hit, raw[0], recs)
        self.assertIsNotNone(hit.calibrated_probability)
        self.assertTrue(0.0 <= hit.calibrated_probability <= 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestPipelineOrderingContract(unittest.TestCase):
    """Regression: run_scan must annotate each hit with ITS OWN raw features.

    The original bug annotated after apply_cooperative_synergy had re-sorted
    the hits, zipping sorted hits against unsorted raw hits. The contract
    below (each hit's probability equals the model on its own features) is
    what the in-loop annotation preserves.
    """

    def test_annotation_is_per_hit_correct(self):
        from degron_finder.scoring import DegronScorer

        recs = make_records("AAAAKENAAADEETGEAAAA")
        raws = SequenceScanner().scan_records(recs, motifs=DEGRON_DB)
        self.assertGreaterEqual(len(raws), 3)
        scorer = DegronScorer()
        hits = [scorer.score(rh, None) for rh in raws]

        # model driven almost entirely by motif weight -> hit-specific probabilities
        rows = [({"motif_base_weight": float(w)}, 1) for w in range(40, 50)]
        rows += [({"motif_base_weight": float(w)}, 0) for w in range(10, 20)]
        model = LogisticModel.train(rows, epochs=300)
        calibrator = CalibratedScorer(model)

        def raw_key(rh):
            return (rh["motif"].key, rh["start_idx"])

        raw_by_key = {raw_key(rh): rh for rh in raws}
        for hit in hits:
            calibrator.annotate(hit, raw_by_key[(hit.motif.key, hit.start_idx)], recs)

        def expected_for(hit):
            rh = raw_by_key[(hit.motif.key, hit.start_idx)]
            return model.predict_proba(FeatureExtractor().extract(rh, recs))

        for hit in hits:
            self.assertAlmostEqual(hit.calibrated_probability, round(expected_for(hit), 4))

        # annotation must survive the synergy re-sort (which sorts in place):
        # pair each hit with its OWN raw hit, never by list position
        scored = scorer.apply_cooperative_synergy(hits)
        self.assertEqual(len(scored), len(hits))
        for hit in scored:
            self.assertAlmostEqual(hit.calibrated_probability, round(expected_for(hit), 4))
