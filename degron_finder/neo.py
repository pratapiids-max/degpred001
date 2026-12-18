"""Neo-degron discovery: degrons gained or lost by protein mutations.

Scans wild-type and mutant sequences with the same scanner used for
structures, then diffs the hit sets. A *gained* hit (present in the mutant,
absent in the wild type) is a candidate neo-degron; a *lost* hit is a
candidate loss-of-degron event. Hits are compared by (motif key, matched
sequence, alignment position) so point mutations that create or destroy a
motif are reported even when the motif family is permissive.
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .knowledge_base import DEGRON_DB
from .models import DegronMotif
from .scanning import SequenceScanner
from .calibration import records_from_window

MUTATION_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def apply_mutations(wt_seq: str, mutations: Sequence[str]) -> Tuple[str, List[str]]:
    """Apply HGVS-style protein mutations ('R175H', 'T284R') to a sequence.

    Returns (mutant_sequence, warnings). Unknown-format or inconsistent
    mutations are collected as warnings and skipped.
    """
    seq = list(wt_seq)
    warnings: List[str] = []
    for raw in mutations:
        m = MUTATION_RE.match(raw.strip().upper())
        if not m:
            warnings.append(f"unrecognized mutation format: '{raw}'")
            continue
        aa_from, pos_str, aa_to = m.groups()
        pos = int(pos_str)
        if pos < 1 or pos > len(wt_seq):
            warnings.append(f"position out of range: '{raw}' (length {len(wt_seq)})")
            continue
        if seq[pos - 1] != aa_from:
            warnings.append(f"reference mismatch at {pos}: expected {seq[pos-1]}, mutation says {aa_from} ('{raw}')")
            continue
        seq[pos - 1] = aa_to
    return "".join(seq), warnings


def _scan_hits(seq: str, motifs: List[DegronMotif], ptm_map: Optional[Dict[str, Set[str]]]) -> List[Dict[str, Any]]:
    records = records_from_window(seq, ptm_map or {})
    return SequenceScanner().scan_records(records, motifs=motifs)


def _hit_key(hit: Dict[str, Any]) -> Tuple[str, str, int]:
    return (hit["motif"].key, hit["matched_seq"], hit["core_start_idx"] if "core_start_idx" in hit else hit["start_idx"])


def diff_degrons(
    wt_seq: str,
    mut_seq: str,
    motifs: Optional[List[DegronMotif]] = None,
    ptm_map: Optional[Dict[str, Set[str]]] = None,
    ptm_map_mut: Optional[Dict[str, Set[str]]] = None,
) -> Dict[str, List[Dict[str, Any]]]:
    """Scan both sequences and classify hits as gained, lost, or retained.

    Each reported hit carries its scoring-relevant fields (motif key/name,
    E3, pathway, matched sequence, span, PTM tags detected).
    """
    motifs = motifs or DEGRON_DB
    wt_hits = _scan_hits(wt_seq, motifs, ptm_map)
    mut_hits = _scan_hits(mut_seq, motifs, ptm_map_mut if ptm_map_mut is not None else ptm_map)

    def summarize(hit: Dict[str, Any]) -> Dict[str, Any]:
        m = hit["motif"]
        return {
            "motif_key": m.key,
            "motif_name": m.name,
            "e3": m.e3,
            "pathway": m.pathway,
            "matched_seq": hit["matched_seq"],
            "start": hit["start_idx"] + 1,
            "end": hit["end_idx"] + 1,
            "detected_ptms": sorted(hit.get("detected_ptms") or []),
        }

    wt_keys = {_hit_key(h) for h in wt_hits}
    mut_keys = {_hit_key(h) for h in mut_hits}
    return {
        "gained": [summarize(h) for h in mut_hits if _hit_key(h) not in wt_keys],
        "lost": [summarize(h) for h in wt_hits if _hit_key(h) not in mut_keys],
        "retained": [summarize(h) for h in mut_hits if _hit_key(h) in wt_keys],
    }


def neo_degron_report(
    wt_seq: str,
    mutations: List[str],
    motifs: Optional[List[DegronMotif]] = None,
    ptm_map: Optional[Dict[str, Set[str]]] = None,
) -> Dict[str, Any]:
    """Full report: applied mutations, warnings, and gained/lost/retained hits.

    A gained hit is reported as a candidate neo-degron; a lost hit as a
    candidate loss-of-degron event.
    """
    mut_seq, warnings = apply_mutations(wt_seq, mutations)
    diff = diff_degrons(wt_seq, mut_seq, motifs=motifs, ptm_map=ptm_map)
    return {
        "wt_length": len(wt_seq),
        "mutations_applied": [m for m in mutations if not any(m.strip().upper() in w or w.endswith(f"('{m}')") for w in warnings)],
        "mutations_failed": warnings,
        "mut_seq": mut_seq,
        "neo_degrons": diff["gained"],
        "lost_degrons": diff["lost"],
        "retained_degrons": diff["retained"],
    }
