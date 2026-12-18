import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).parent))

from degron_finder import annotations as ann


class _Resp:
    def __init__(self, payload):
        self._payload = payload

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self):
        return json.dumps(self._payload).encode()


FIXTURE = {
    "features": [
        {"type": "Modified residue", "description": "Phosphoserine; by CDK5", "location": {"start": {"value": 9}, "end": {"value": 9}}},
        {"type": "Modified residue", "description": "Phosphothreonine; by CK1", "location": {"start": {"value": 18}, "end": {"value": 18}}},
        {"type": "Modified residue", "description": "N-acetylalanine", "location": {"start": {"value": 2}, "end": {"value": 2}}},
        {"type": "Modified residue", "description": "(3S)-3-hydroxyproline", "location": {"start": {"value": 7}, "end": {"value": 7}}},
        {"type": "Modified residue", "description": "Phosphoserine", "location": {"start": {"value": 3}, "end": {"value": 6}}},
        {"type": "Cross-link", "description": "Glycyl lysine isopeptide (Lys-Gly) (interchain with G-Cter in ubiquitin)", "location": {"start": {"value": 24}, "end": {"value": 24}}},
        {"type": "Helix", "description": "", "location": {"start": {"value": 5}, "end": {"value": 12}}},
        {"type": "Modified residue", "description": "Phosphoserine", "location": {"start": {"value": None}, "end": {"value": None}}},
    ]
}


class TestParseUniprot(unittest.TestCase):
    def test_tags_mapped(self):
        ptm = ann.parse_uniprot_ptms(FIXTURE)
        self.assertEqual(ptm["PHOSPHO"], {"9", "18"})
        self.assertEqual(ptm["ACETYL"], {"2"})
        self.assertEqual(ptm["HYDROXY"], {"7"})
        self.assertEqual(ptm["UBIQUITINATION"], {"24"})

    def test_spanning_and_missing_locations_skipped(self):
        ptm = ann.parse_uniprot_ptms(FIXTURE)
        self.assertNotIn("3", ptm["PHOSPHO"])
        self.assertNotIn("6", ptm["PHOSPHO"])

    def test_none_data(self):
        self.assertEqual(ann.parse_uniprot_ptms(None), {})


class TestFetch(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self._env = mock.patch.dict(os.environ, {"DEGRONFINDER_CACHE": self.tmp})
        self._env.start()
        self.addCleanup(self._env.stop)

    def test_fetch_uses_cache(self):
        with mock.patch.object(ann, "_http_json", return_value=FIXTURE) as m:
            first, warn1 = ann.fetch_ptm_map("P04637")
            second, warn2 = ann.fetch_ptm_map("P04637")
        self.assertEqual(m.call_count, 1)
        self.assertEqual(first, second)
        self.assertEqual(warn1, "")
        self.assertIn("PHOSPHO", first)
        os.remove(os.path.join(self.tmp, "uniprot", "P04637.json"))

    def test_fetch_failure_warns(self):
        with mock.patch.object(ann, "_http_json", return_value=None):
            ptm, warn = ann.fetch_ptm_map("Z99999")
        self.assertEqual(ptm, {})
        self.assertIn("failed", warn)

    def test_pdb_to_uniprot_maps_auth_chains(self):
        entry = {"rcsb_entry_container_identifiers": {"polymer_entity_ids": ["1"]}}
        entity = {
            "rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["A", "B"]},
            "rcsb_polymer_entity_align": [{"reference_database_name": "UniProt", "reference_database_accession": "P04637"}],
        }

        def fake_http(url, timeout=ann.DEFAULT_TIMEOUT):
            return entry if "/entry/" in url else entity

        with mock.patch.object(ann, "_http_json", side_effect=fake_http):
            mapping, warn = ann.pdb_to_uniprot("1TUP")
        self.assertEqual(mapping, {"A": "P04637", "B": "P04637"})
        self.assertEqual(warn, "")
        os.remove(os.path.join(self.tmp, "uniprot", "pdb_1tup.json"))

    def test_pdb_to_uniprot_rejects_non_ids(self):
        mapping, warn = ann.pdb_to_uniprot("not_a_pdb")
        self.assertEqual(mapping, {})
        self.assertIn("PDB", warn)

    def test_annotate_object_prefers_explicit_acc(self):
        with mock.patch.object(ann, "fetch_uniprot_json", return_value=FIXTURE):
            ptm, ubi, warns = ann.annotate_object("some_object", uniprot_acc="P04637")
        self.assertEqual(ptm["PHOSPHO"], {"9", "18"})
        self.assertEqual(ubi, {"24"})
        self.assertEqual(warns, [])

    def test_annotate_object_ambiguity_warns(self):
        with mock.patch.object(ann, "pdb_to_uniprot", return_value=({"A": "P111", "B": "P222"}, "")):
            ptm, ubi, warns = ann.annotate_object("1ABC", chain="ALL")
        self.assertEqual(ptm, {})
        self.assertTrue(any("Multiple chains" in w for w in warns))

    def test_merge_ptm_maps(self):
        merged = ann.merge_ptm_maps({"PHOSPHO": {"1"}}, {"PHOSPHO": {"2"}, "ACETYL": {"3"}})
        self.assertEqual(merged["PHOSPHO"], {"1", "2"})
        self.assertEqual(merged["ACETYL"], {"3"})


if __name__ == "__main__":
    unittest.main(verbosity=2)
