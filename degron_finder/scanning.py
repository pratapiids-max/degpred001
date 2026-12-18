"""Sequence decoding, PTM loading, and motif scanning (pure; no PyMOL dependency)."""
from __future__ import annotations

import json
import math
import os
import re
from typing import Any, Dict, List, Optional, Set, Tuple

from .knowledge_base import DEGRON_DB
from .models import DegronMotif, ResidueRecord

# --------------------------------------------------------------------------
# [3] Sequence & PTM Extraction + Scanner
# --------------------------------------------------------------------------
AA3_TO_1: Dict[str, Tuple[str, Optional[str]]] = {
    "ALA": ("A", None), "ARG": ("R", None), "ASN": ("N", None), "ASP": ("D", None),
    "CYS": ("C", None), "GLN": ("Q", None), "GLU": ("E", None), "GLY": ("G", None),
    "HIS": ("H", None), "HID": ("H", None), "HIE": ("H", None), "HIP": ("H", None),
    "ILE": ("I", None), "LEU": ("L", None), "LYS": ("K", None), "MET": ("M", None),
    "PHE": ("F", None), "PRO": ("P", None), "SER": ("S", None), "THR": ("T", None),
    "TRP": ("W", None), "TYR": ("Y", None), "VAL": ("V", None),
    "SEC": ("U", None), "PYL": ("O", None), "MSE": ("M", None),
    "SEP": ("S", "PHOSPHO"), "TPO": ("T", "PHOSPHO"), "PTR": ("Y", "PHOSPHO"),
    "HYP": ("P", "HYDROXY"), "ALY": ("K", "ACETYL"),
}


def decode_residue(resn: str) -> Tuple[str, Optional[str]]:
    """Step 3a: Convert 3-letter residue name into (1-letter AA, PTM tag)."""
    key = resn.strip().upper()
    if key in AA3_TO_1:
        return AA3_TO_1[key]
    if len(key) == 1 and key.isalpha():
        return key, None
    return "X", None


def load_ptms_from_file(path: str) -> Dict[str, Set[str]]:
    """Step 3b: Load PTM annotations from JSON or 'TAG:1,2' text."""
    out: Dict[str, Set[str]] = {}
    ext = os.path.splitext(path)[1].lower()
    if ext == ".json":
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        if isinstance(data, dict):
            for tag, items in data.items():
                out.setdefault(str(tag).upper(), set()).update(str(x).strip() for x in items)
        return out

    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if ":" in line and not line.startswith("#"):
                tag, resis = line.split(":", 1)
                out.setdefault(tag.strip().upper(), set()).update(
                    r.strip() for r in resis.split(",") if r.strip()
                )
    return out


class SequenceScanner:
    """Step 3c: Scans ResidueRecord sequences for degron motifs, location gates, and flanks."""

    def scan_records(
        self,
        records: List[ResidueRecord],
        motifs: Optional[List[DegronMotif]] = None,
        external_ptms: Optional[Dict[str, Set[str]]] = None,
        min_span_len: int = 0,
        max_span_len: int = 0,
        flank_residues: int = 0,
    ) -> List[Dict[str, Any]]:
        motifs = motifs or DEGRON_DB
        external_ptms = external_ptms or {}
        seq = "".join(r.aa for r in records)
        n_recs = len(records)
        raw_hits: List[Dict[str, Any]] = []
        min_len_bound = max(0, int(min_span_len or 0))
        max_len_bound = max(0, int(max_span_len or 0))
        flank_pad = max(0, int(flank_residues or 0))

        for m in motifs:
            pat = m.pattern.replace(" ", "")
            try:
                regex = re.compile(pat)
            except re.error:
                continue
            loc_l = (m.location or "Internal").lower()
            for match in regex.finditer(seq):
                raw_s_idx = match.start()
                raw_e_idx = match.end() - 1
                if raw_e_idx < raw_s_idx:
                    continue
                if loc_l.startswith("n") and raw_s_idx > 2:
                    continue
                if loc_l.startswith("c") and (n_recs - 1 - raw_e_idx) > 2:
                    continue

                core_recs = records[raw_s_idx : raw_e_idx + 1]
                if self._has_chain_break(core_recs):
                    continue

                s_idx = max(0, raw_s_idx - flank_pad)
                e_idx = min(n_recs - 1, raw_e_idx + flank_pad)
                while s_idx < raw_s_idx and (
                    records[s_idx].chain != records[raw_s_idx].chain
                    or self._has_chain_break(records[s_idx : raw_s_idx + 1])
                ):
                    s_idx += 1
                while e_idx > raw_e_idx and (
                    records[e_idx].chain != records[raw_e_idx].chain
                    or self._has_chain_break(records[raw_e_idx : e_idx + 1])
                ):
                    e_idx -= 1

                span_recs = records[s_idx : e_idx + 1]
                if min_len_bound > 0 and len(span_recs) < min_len_bound:
                    continue
                if max_len_bound > 0 and len(span_recs) > max_len_bound:
                    continue

                detected_ptms: Set[str] = set()
                for rec in span_recs:
                    if rec.ptm:
                        detected_ptms.add(rec.ptm)
                    for ptm_tag, resi_set in external_ptms.items():
                        if rec.resi in resi_set or str(rec.resseq) in resi_set:
                            detected_ptms.add(ptm_tag)

                has_phosphomimetic = bool(
                    m.allow_phosphomimetic
                    and "PHOSPHO" not in detected_ptms
                    and any(r.aa in ("D", "E") for r in span_recs[1:])
                )

                raw_hits.append({
                    "motif": m,
                    "start_idx": s_idx,
                    "end_idx": e_idx,
                    "core_start_idx": raw_s_idx,
                    "core_end_idx": raw_e_idx,
                    "residues": span_recs,
                    "matched_seq": "".join(r.aa for r in span_recs),
                    "core_seq": match.group(),
                    "detected_ptms": detected_ptms,
                    "has_phosphomimetic": has_phosphomimetic,
                })

        raw_hits.sort(key=lambda h: (h["start_idx"], -h["motif"].base_weight))
        deduped: List[Dict[str, Any]] = []
        last_end_by_key: Dict[str, int] = {}
        for h in raw_hits:
            k = h["motif"].key
            if k in last_end_by_key and h["start_idx"] <= last_end_by_key[k]:
                continue
            last_end_by_key[k] = h["end_idx"]
            deduped.append(h)
        return deduped

    @staticmethod
    def _has_chain_break(span_recs: List[ResidueRecord], max_ca_dist: float = 4.6) -> bool:
        for a, b in zip(span_recs, span_recs[1:]):
            dx = a.ca_coord[0] - b.ca_coord[0]
            dy = a.ca_coord[1] - b.ca_coord[1]
            dz = a.ca_coord[2] - b.ca_coord[2]
            if math.sqrt(dx * dx + dy * dy + dz * dz) > max_ca_dist:
                return True
        return False
