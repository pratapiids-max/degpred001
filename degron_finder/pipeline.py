"""Scan orchestration shared by the PyMOL command, the GUI, and headless callers.

pymol is imported lazily so this module can be imported without PyMOL.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Set

from .knowledge_base import DEGRON_DB, load_degronopedia_pack
from .models import DegronHit, DegronMotif
from .scanning import SequenceScanner, load_ptms_from_file
from .scoring import DegronScorer


def _parse_external_ptms_str(raw: str) -> Dict[str, Set[str]]:
    out: Dict[str, Set[str]] = {}
    if not raw.strip():
        return out
    for block in raw.split(";"):
        if ":" not in block:
            continue
        tag, resis = block.split(":", 1)
        tag_clean = tag.strip().upper()
        res_set = {r.strip() for r in resis.split(",") if r.strip()}
        if tag_clean and res_set:
            out.setdefault(tag_clean, set()).update(res_set)
    return out


def run_scan(
    obj: str,
    chain: str = "ALL",
    min_score: Optional[float] = None,
    ptms: str = "",
    ptm_map: Optional[Dict[str, Set[str]]] = None,
    ptm_file: str = "",
    pack_file: str = "",
    extra_motifs: Optional[List[DegronMotif]] = None,
    use_apbs: bool = False,
    force_field: str = "AMBER",
    min_len: int = 0,
    max_len: int = 0,
    flank: int = 0,
    visualize: bool = True,
    print_summary: bool = True,
    calibrator_path: Optional[str] = None,
    auto_annotate: bool = False,
    uniprot_acc: str = "",
) -> List[DegronHit]:
    """Scan an object (optionally one chain) for degrons and return scored hits, sorted.

    Shared pipeline for the PyMOL command (scan_degrons_v8) and the GUI dialog.
    When min_score is None no score filtering is applied and all hits are returned.
    With auto_annotate=True, PTM and K-GlyGly ubiquitination evidence is fetched
    from UniProt (cached; PDB-ID object names are resolved via RCSB) and merged
    with any user-supplied PTMs.
    """
    from pymol import cmd

    chains = cmd.get_chains(obj) if chain.upper() == "ALL" else [chain]
    ext_ptms: Dict[str, Set[str]] = {}
    if ptm_file:
        ext_ptms.update(load_ptms_from_file(ptm_file))
    if ptm_map:
        for k, v in ptm_map.items():
            ext_ptms.setdefault(k, set()).update(v)
    for k, v in _parse_external_ptms_str(ptms).items():
        ext_ptms.setdefault(k, set()).update(v)

    ubi_sites: Set[str] = set()
    if auto_annotate:
        from .annotations import annotate_object

        first_chain = chains[0] if len(chains) == 1 else ""
        auto_ptms, ubi_sites, annotate_warnings = annotate_object(obj, chain=first_chain, uniprot_acc=uniprot_acc)
        for k, v in auto_ptms.items():
            ext_ptms.setdefault(k, set()).update(v)
        for w in annotate_warnings:
            print(f"[Degron Finder] annotate: {w}")

    motifs = DEGRON_DB + list(extra_motifs or []) + (load_degronopedia_pack(pack_file) if pack_file else [])
    scanner, scorer = SequenceScanner(), DegronScorer()
    from .electrostatics import ElectrostaticMapper
    from .structure import StructuralContext

    mapper = ElectrostaticMapper(cmd, force_field=force_field)
    apbs_flag = str(use_apbs).lower() in ("1", "true", "yes")
    viz = None
    if visualize:
        from .visualization import DegronVisualizer

        viz = DegronVisualizer()
        viz.clear_previous()

    if apbs_flag and mapper.is_available and viz is not None:
        all_obj_chains = [c for c in cmd.get_chains(obj) if c]
        if all_obj_chains:
            chain_maps: Dict[str, str] = {}
            for ch in all_obj_chains:
                m_name = mapper.run_pdb2pqr_apbs(obj, ch)
                if m_name:
                    chain_maps[ch] = m_name
            target_ref = chains[0] if len(chains) == 1 else ""
            viz.map_potential_surfaces(obj, target_ref, None, chain_maps=chain_maps)

    results: List[DegronHit] = []
    raw_by_index: List[Any] = []
    for ch in chains:
        ctx = StructuralContext(obj, ch)
        if not ctx.records:
            continue
        for rh in scanner.scan_records(
            ctx.records,
            motifs=motifs,
            external_ptms=ext_ptms,
            min_span_len=int(min_len or 0),
            max_span_len=int(max_len or 0),
            flank_residues=int(flank or 0),
        ):
            results.append(scorer.score(rh, ctx, electro_mapper=mapper, use_apbs=apbs_flag))
            raw_by_index.append((rh, ctx.records))

    results = scorer.apply_cooperative_synergy(results)
    if ubi_sites:
        for hit in results:
            known = [r.resi for r in hit.residues if r.resi in ubi_sites]
            if known:
                hit.structural_metrics["known_ubiquitination_site"] = known
                hit.score_breakdown["ubiquitination_evidence"] = 8.0
                hit.total_score = round(max(0.0, min(100.0, sum(hit.score_breakdown.values()))), 1)
                hit.confidence = scorer._tier(hit.total_score)
    if calibrator_path:
        from .calibration import CalibratedScorer, LogisticModel

        calibrator = CalibratedScorer(LogisticModel.load(calibrator_path))
        for hit, (rh, records) in zip(results, raw_by_index):
            calibrator.annotate(hit, rh, records)
    filtered = [h for h in results if min_score is None or h.total_score >= float(min_score)]
    if visualize and viz is not None:
        for idx, h in enumerate(filtered):
            viz.highlight_hit(obj, h, idx, zoom=False)
    if print_summary:
        for h in filtered:
            print(
                f"[{h.confidence:6s} | {h.total_score:5.1f}] Chain {h.chain or '-'} "
                f"{h.span_label:10s} {h.matched_seq:15s} -> {h.motif.name} ({h.motif.e3})"
            )
    return filtered


def scan_degrons_v8(
    obj: str,
    chain: str = "ALL",
    min_score: float = 40.0,
    ptms: str = "",
    ptm_file: str = "",
    pack_file: str = "",
    use_apbs: bool = False,
    force_field: str = "AMBER",
    min_len: int = 0,
    max_len: int = 0,
    flank: int = 0,
) -> List[DegronHit]:
    """Backward-compatible PyMOL command: scan, visualize, filter, and print hits."""
    return run_scan(
        obj=obj,
        chain=chain,
        min_score=min_score,
        ptms=ptms,
        ptm_file=ptm_file,
        pack_file=pack_file,
        use_apbs=use_apbs,
        force_field=force_field,
        min_len=min_len,
        max_len=max_len,
        flank=flank,
        visualize=True,
        print_summary=True,
    )


def scan_degrons_cli(
    obj: str,
    chain: str = "ALL",
    min_score: float = 40.0,
    ptms: str = "",
    ptm_file: str = "",
    use_apbs: bool = False,
    min_len: int = 0,
    max_len: int = 0,
    flank: int = 0,
) -> List[DegronHit]:
    """Backward-compatible alias for scan_degrons_v8."""
    return scan_degrons_v8(
        obj=obj,
        chain=chain,
        min_score=min_score,
        ptms=ptms,
        ptm_file=ptm_file,
        use_apbs=use_apbs,
        min_len=min_len,
        max_len=max_len,
        flank=flank,
    )
