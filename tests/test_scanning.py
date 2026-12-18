import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from helpers import make_records
from degron_finder.knowledge_base import DEGRON_DB
from degron_finder.models import DegronMotif
from degron_finder.scanning import SequenceScanner, decode_residue, load_ptms_from_file


def motif_by_key(key):
    return next(m for m in DEGRON_DB if m.key == key)


class TestDecodeResidue(unittest.TestCase):
    def test_standard(self):
        self.assertEqual(decode_residue("ALA"), ("A", None))
        self.assertEqual(decode_residue("SEP"), ("S", "PHOSPHO"))
        self.assertEqual(decode_residue("HYP"), ("P", "HYDROXY"))
        self.assertEqual(decode_residue("MSE"), ("M", None))

    def test_unknown(self):
        self.assertEqual(decode_residue("XYZ"), ("X", None))
        self.assertEqual(decode_residue("A"), ("A", None))


class TestSequenceScanner(unittest.TestCase):
    def setUp(self):
        self.scanner = SequenceScanner()

    def test_keap1_etge_found(self):
        recs = make_records("AAAADEETGEAAAA")
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("keap1_etge")])
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["matched_seq"], "EETGE")
        self.assertEqual(hits[0]["motif"].e3, "CRL3(KEAP1)")

    def test_location_gate_n_terminus(self):
        recs = make_records("AAAAARK" + "A" * 10)
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("ndeg_primary")])
        self.assertEqual(hits, [])

    def test_n_degron_at_start(self):
        recs = make_records("RKAAAAAA")
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("ndeg_primary")])
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["matched_seq"], "R")

    def test_c_degron_at_end(self):
        recs = make_records("AAAAAAAG")
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("cdeg_gly_end")])
        self.assertEqual(len(hits), 1)

    def test_c_degron_gate_rejects_internal_gly(self):
        recs = make_records("AGAAAAAA")
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("cdeg_gly_end")])
        self.assertEqual(hits, [])

    def test_chain_break_skips_hit(self):
        recs_broken = make_records("ADEETGE")
        recs_broken[2] = type(recs_broken[2])(
            **{**{f: getattr(recs_broken[2], f) for f in recs_broken[2].__dataclass_fields__},
               "ca_coord": (100.0, 0.0, 0.0)}
        )
        hits = self.scanner.scan_records(recs_broken, motifs=[motif_by_key("keap1_etge")])
        self.assertEqual(hits, [])

    def test_external_ptms_detected(self):
        recs = make_records("AADSGXXSAAA", ptms={3: "PHOSPHO"})
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("phos_btrcp")])
        self.assertEqual(len(hits), 1)
        self.assertIn("PHOSPHO", hits[0]["detected_ptms"])

    def test_flank_expands_span(self):
        recs = make_records("AAAAKENAAAA")
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("apc_ken")], flank_residues=2)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["matched_seq"], "AAKENAA")

    def test_min_max_span_len_filters(self):
        recs = make_records("AAAKENAA")
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("apc_ken")], flank_residues=3, min_span_len=9)
        self.assertEqual(hits, [])
        hits = self.scanner.scan_records(recs, motifs=[motif_by_key("apc_ken")], flank_residues=3, max_span_len=8)
        self.assertEqual(len(hits), 1)

    def test_invalid_pattern_skipped(self):
        bad = DegronMotif(key="bad", name="bad", pattern=r"[unclosed", e3="x", pathway="x",
                          category="canonical", color="red")
        hits = self.scanner.scan_records(make_records("AAA"), motifs=[bad])
        self.assertEqual(hits, [])


class TestLoadPtms(unittest.TestCase):
    def test_text_format(self):
        import tempfile, os
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
            fh.write("# comment\nPHOSPHO:1,2\nACETYL: 5\n")
            path = fh.name
        try:
            ptms = load_ptms_from_file(path)
            self.assertEqual(ptms["PHOSPHO"], {"1", "2"})
            self.assertEqual(ptms["ACETYL"], {"5"})
        finally:
            os.unlink(path)

    def test_json_format(self):
        import tempfile, os, json
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump({"PHOSPHO": ["10"]}, fh)
            path = fh.name
        try:
            self.assertEqual(load_ptms_from_file(path)["PHOSPHO"], {"10"})
        finally:
            os.unlink(path)


if __name__ == "__main__":
    unittest.main(verbosity=2)
