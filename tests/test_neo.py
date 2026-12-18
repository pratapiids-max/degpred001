import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from degron_finder.knowledge_base import DEGRON_DB
from degron_finder.neo import apply_mutations, diff_degrons, neo_degron_report


class TestApplyMutations(unittest.TestCase):
    def test_single_substitution(self):
        seq, warns = apply_mutations("MKTAYIAK", ["K2W"])
        self.assertEqual(seq, "MWTAYIAK")
        self.assertEqual(warns, [])

    def test_multiple(self):
        seq, warns = apply_mutations("MKTAYIAK", ["K2W", "T3A"])
        self.assertEqual(seq, "MWAAYIAK")
        self.assertEqual(warns, [])

    def test_reference_mismatch(self):
        seq, warns = apply_mutations("MKTAYIAK", ["W2K"])
        self.assertEqual(seq, "MKTAYIAK")
        self.assertTrue(any("reference mismatch" in w for w in warns))

    def test_out_of_range(self):
        seq, warns = apply_mutations("MKTAYIAK", ["K99W"])
        self.assertEqual(seq, "MKTAYIAK")
        self.assertTrue(any("out of range" in w for w in warns))

    def test_bad_format(self):
        seq, warns = apply_mutations("MKTAYIAK", ["T4", "del1", "K2W"])
        self.assertEqual(seq, "MWTAYIAK")
        self.assertEqual(len(warns), 2)

    def test_lowercase_mutation_matches_upper(self):
        seq, warns = apply_mutations("MKTAYIAK", ["k2w"])
        self.assertEqual(seq, "MWTAYIAK")
        self.assertEqual(warns, [])


class TestDiffDegrons(unittest.TestCase):
    def test_neo_degron_created(self):
        rep = neo_degron_report("AAAADEATGEAAAA", ["A7E"])
        keys = {h["motif_key"] for h in rep["neo_degrons"]}
        self.assertIn("keap1_etge", keys)
        hit = next(h for h in rep["neo_degrons"] if h["motif_key"] == "keap1_etge")
        self.assertEqual(hit["matched_seq"], "EETGE")
        self.assertEqual(hit["e3"], "CRL3(KEAP1)")
        self.assertNotIn("keap1_etge", {h["motif_key"] for h in rep["lost_degrons"]})

    def test_degron_destroyed(self):
        rep = neo_degron_report("PETFSDLWKLLPENLSQETFSQ", ["W8R"])
        self.assertEqual([h["motif_key"] for h in rep["lost_degrons"]], ["mdm2_p53"])
        self.assertEqual(rep["neo_degrons"], [])

    def test_untouched_motif_retained(self):
        rep = neo_degron_report("AAAAKENAAADEETGEAAAA", ["A2R"])
        retained_keys = {h["motif_key"] for h in rep["retained_degrons"]}
        self.assertIn("apc_ken", retained_keys)
        self.assertIn("keap1_etge", retained_keys)

    def test_report_includes_mut_seq(self):
        rep = neo_degron_report("MKTAYIAK", ["K2W"])
        self.assertEqual(rep["mut_seq"], "MWTAYIAK")
        self.assertEqual(rep["wt_length"], 8)

    def test_ptm_map_passthrough(self):
        phos = next(m for m in DEGRON_DB if m.key == "phos_btrcp")
        # WT: DSGXXS with S phospho -> hit; MUT: S->A destroys it
        wt, mut = "AADSGXXSAAA", "AADSGXXAAAA"
        diff = diff_degrons(wt, mut, motifs=[phos], ptm_map={"PHOSPHO": {"7"}})
        self.assertEqual(len(diff["lost"]), 1)
        self.assertEqual(diff["lost"][0]["detected_ptms"], ["PHOSPHO"])

    def test_gained_hits_have_fields(self):
        rep = neo_degron_report("AAAADEATGEAAAA", ["A7E"])
        for h in rep["neo_degrons"] + rep["lost_degrons"] + rep["retained_degrons"]:
            self.assertIn("motif_name", h)
            self.assertIn("pathway", h)
            self.assertIn("start", h)
            self.assertIn("end", h)

    def test_synonymous_mutation_no_diff(self):
        # mutate a position outside every motif
        rep = neo_degron_report("AAAADEETGEAAAA", ["A1S"])
        self.assertEqual(rep["neo_degrons"], [])
        self.assertEqual(rep["lost_degrons"], [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
