import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from degron_finder.knowledge_base import DEGRON_DB, load_degronopedia_pack
from degron_finder.config import DEFAULT_APBS_EXE, _resolve_binary, resolve_binary


class TestKnowledgeBase(unittest.TestCase):
    def test_builtin_db_wellformed(self):
        self.assertGreaterEqual(len(DEGRON_DB), 16)
        keys = [m.key for m in DEGRON_DB]
        self.assertEqual(len(keys), len(set(keys)))
        for m in DEGRON_DB:
            self.assertTrue(m.pattern)
            self.assertTrue(m.name)
            self.assertTrue(m.e3)

    def test_all_builtin_patterns_compile(self):
        import re
        for m in DEGRON_DB:
            re.compile(m.pattern)

    def test_load_pack_roundtrip(self):
        rows = [
            {"key": "x1", "name": "Motif X", "pattern": "K[ST]X", "e3": "E3X",
             "pathway": "PW", "base_weight": 30, "doi": "10.1000/x"},
            {"key": "x2", "pattern": "R.{2}L", "location": "C-terminus"},
            {"pattern": "[unclosed"},            # invalid regex -> skipped
            {"key": "x3", "pattern": ""},        # empty pattern -> skipped
            "not-a-dict",                        # wrong type -> skipped
        ]
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump(rows, fh)
            path = fh.name
        try:
            out = load_degronopedia_pack(path)
            self.assertEqual([m.key for m in out], ["x1", "x2"])
            self.assertEqual(out[0].base_weight, 30.0)
            self.assertEqual(out[1].structural_check, "c_terminus")
            self.assertEqual(out[0].reference, "10.1000/x")
        finally:
            os.unlink(path)

    def test_load_pack_pattern_normalization(self):
        rows = [{"key": "n1", "pattern": "G{2-4}S"}]
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump(rows, fh)
            path = fh.name
        try:
            out = load_degronopedia_pack(path)
            self.assertEqual(out[0].pattern, "G{2,4}S")
        finally:
            os.unlink(path)

    def test_load_pack_non_list_returns_empty(self):
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump({"not": "a list"}, fh)
            path = fh.name
        try:
            self.assertEqual(load_degronopedia_pack(path), [])
        finally:
            os.unlink(path)


class TestConfig(unittest.TestCase):
    def test_resolve_binary_path(self):
        found = _resolve_binary(["python3"], "/nonexistent")
        self.assertTrue(found and found.endswith("python3"))

    def test_resolve_binary_missing(self):
        self.assertIsNone(_resolve_binary(["definitely-not-a-real-bin-xyz"], "/nonexistent"))

    def test_alias(self):
        self.assertEqual(
            resolve_binary(["python3"], "/nonexistent"),
            _resolve_binary(["python3"], "/nonexistent"),
        )

    def test_defaults_present(self):
        self.assertTrue(DEFAULT_APBS_EXE)


if __name__ == "__main__":
    unittest.main(verbosity=2)
