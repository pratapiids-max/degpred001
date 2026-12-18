"""Hit scoring, synergy rules, and confidence tiering (pure logic; context objects are duck-typed)."""
from __future__ import annotations

from typing import TYPE_CHECKING, Any, Dict, List, Optional, Set, Tuple

from .knowledge_base import DEGRON_DB, PATHWAY_SYNERGY
from .models import DegronHit, DegronMotif, ResidueRecord
from .structure import STRUCTURAL_CHECKS

if TYPE_CHECKING:
    from .electrostatics import ElectrostaticMapper
    from .structure import StructuralContext

# --------------------------------------------------------------------------
# [5] Scorer + G-Loop / Ternary Glue Proximity Guard + Cooperative Pairing
# --------------------------------------------------------------------------
MOTIF_BY_KEY: Dict[str, DegronMotif] = {m.key: m for m in DEGRON_DB}

GEOMETRY_CHECK_WEIGHTS: Dict[str, Tuple[float, float]] = {
    "beta_hairpin_gloop": (24.0, -12.0),
    "zf_gloop": (22.0, -10.0),
    "glue_interface_loop": (20.0, -8.0),
    "amphipathic_helix": (18.0, -10.0),
    "beta_turn_surface": (16.0, -4.0),
    "n_terminus": (20.0, -20.0),
    "c_terminus": (20.0, -20.0),
}


class DegronScorer:
    """Step 5a: Scores hits, prioritizes beta-hairpin G-loops, and rewards ternary glue/CRBN geometry."""

    def score(
        self,
        raw_hit: Dict[str, Any],
        ctx: Optional[StructuralContext],
        electro_mapper: Optional[ElectrostaticMapper] = None,
        use_apbs: bool = False,
    ) -> DegronHit:
        m: DegronMotif = raw_hit["motif"]
        span_recs: List[ResidueRecord] = raw_hit["residues"]
        detected_ptms: Set[str] = raw_hit["detected_ptms"]
        has_mimetic: bool = raw_hit.get("has_phosphomimetic", False)
        warnings: List[str] = []
        breakdown: Dict[str, float] = {}
        metrics: Dict[str, Any] = {}

        if m.doi:
            metrics["doi"] = m.doi
        if m.pmid:
            metrics["pmid"] = m.pmid
        if m.license:
            metrics["license"] = m.license
        if m.mean_psi is not None:
            metrics["degronopedia_mean_psi"] = m.mean_psi
        if m.crl_substrate_pct is not None:
            metrics["degronopedia_crl_pct"] = m.crl_substrate_pct

        if ctx:
            hp_ok, hp_info = ctx.check_beta_hairpin_gloop(span_recs)
            if m.key == "glue_non_gloop" and hp_ok and any(r.aa == "G" for r in span_recs):
                m = MOTIF_BY_KEY["gloop_bhp"]
                metrics["reclassified_to_gloop_bhp"] = True
                metrics.update(hp_info)

        w_motif = m.base_weight
        breakdown["motif_specificity"] = round(w_motif, 1)

        ptm_status = "Not required"
        w_ptm = 0.0
        if m.requires_ptm:
            if m.requires_ptm in detected_ptms:
                w_ptm = 18.0
                ptm_status = f"Verified ({m.requires_ptm})"
            elif has_mimetic:
                w_ptm = 6.0
                ptm_status = "Phosphomimetic (D/E)"
            else:
                w_ptm = -10.0
                ptm_status = f"Missing ({m.requires_ptm} required)"
        elif detected_ptms:
            w_ptm = 4.0
            ptm_status = f"Present ({','.join(sorted(detected_ptms))})"
        breakdown["ptm_context"] = round(w_ptm, 1)

        if not ctx:
            total = max(0.0, min(100.0, w_motif + w_ptm + 10.0))
            return DegronHit(
                motif=m,
                chain=span_recs[0].chain if span_recs else "",
                start_idx=raw_hit["start_idx"],
                end_idx=raw_hit["end_idx"],
                residues=span_recs,
                matched_seq=raw_hit["matched_seq"],
                total_score=round(total, 1),
                confidence=self._tier(total),
                score_breakdown=breakdown,
                structural_metrics=metrics,
                ptm_status=ptm_status,
                warnings=warnings,
            )

        sasa = ctx.span_sasa(span_recs)
        metrics["mean_rel_sasa"] = round(sasa, 3)
        w_sasa = min(14.0, 8.0 + (sasa - 0.35) * 15.0) if sasa >= 0.35 else (2.0 if sasa >= 0.20 else -18.0)
        breakdown["solvent_exposure"] = round(w_sasa, 1)

        flex, flex_desc = ctx.span_disorder_score(span_recs)
        metrics["flexibility"] = flex_desc
        w_flex = max(-6.0, min(10.0, (flex - 0.35) * 15.0 if m.prefers_disorder else (0.65 - flex) * 12.0))
        breakdown["conformational_context"] = round(w_flex, 1)

        w_geom = 0.0
        chk = m.structural_check
        method_name = STRUCTURAL_CHECKS.get(chk or "")
        if method_name is not None:
            ok, info = getattr(ctx, method_name)(span_recs)
            metrics.update(info)
            w_pass, w_fail = GEOMETRY_CHECK_WEIGHTS.get(chk or "", (0.0, 0.0))
            w_geom = w_pass if ok else w_fail
        elif chk == "surface_idr":
            w_geom = 10.0 if (sasa >= 0.30 and flex >= 0.45) else 0.0

        iface_info = ctx.check_complex_interface(span_recs)
        metrics.update({
            k: v for k, v in iface_info.items()
            if v is not False and v is not None
        })
        if iface_info.get("ternary_bridge_confirmed"):
            w_geom += 16.0
        elif iface_info.get("near_glue_ligand"):
            w_geom += 12.0
        elif iface_info.get("near_ligand"):
            w_geom += 8.0
        if iface_info.get("near_crbn_or_partner"):
            w_geom += 8.0
        elif iface_info.get("near_partner_chain"):
            w_geom += 4.0
        breakdown["geometry_3d"] = round(w_geom, 1)

        lysines = ctx.find_ubiquitination_lysines(span_recs) if m.needs_lysine else []
        w_lys = 10.0 if len(lysines) >= 2 else (6.0 if len(lysines) == 1 else (-4.0 if m.needs_lysine else 0.0))
        breakdown["ubiquitin_acceptor_lys"] = round(w_lys, 1)

        w_elec = 0.0
        if use_apbs and electro_mapper is not None:
            motif_coords = [r.sc_coord or r.ca_coord for r in span_recs]
            pot = electro_mapper.sample_potential_kt(motif_coords, obj=ctx.obj, chain=ctx.chain)
            if pot is not None:
                metrics["apbs_potential_kt"] = pot
                w_elec = max(-5.0, min(6.0, -pot * 0.5))
            partner_by_chain = ctx.find_nearby_partner_coords_by_chain(span_recs, cutoff=12.0)
            partner_coords = [c for coords in partner_by_chain.values() for c in coords]
            comp = electro_mapper.sample_interface_complementarity(
                motif_coords,
                partner_coords,
                obj=ctx.obj,
                target_chain=ctx.chain,
                partner_coords_by_chain=partner_by_chain,
            )
            if comp:
                metrics.update(comp)
                w_elec = max(-6.0, min(8.0, round(w_elec + float(comp["complementarity_delta"]), 1)))
        breakdown["electrostatics"] = round(w_elec, 1)

        total = round(max(0.0, min(100.0, sum(breakdown.values()))), 1)
        return DegronHit(
            motif=m,
            chain=span_recs[0].chain,
            start_idx=raw_hit["start_idx"],
            end_idx=raw_hit["end_idx"],
            residues=span_recs,
            matched_seq=raw_hit["matched_seq"],
            total_score=total,
            confidence=self._tier(total),
            score_breakdown=breakdown,
            structural_metrics=metrics,
            nearby_lysines=lysines,
            ptm_status=ptm_status,
            warnings=warnings,
        )

    def apply_cooperative_synergy(self, hits: List[DegronHit]) -> List[DegronHit]:
        by_chain: Dict[str, List[DegronHit]] = {}
        for h in hits:
            by_chain.setdefault(h.chain, []).append(h)

        for chain_hits in by_chain.values():
            for hit in chain_hits:
                for partner in chain_hits:
                    if partner is hit or partner.motif.key not in hit.motif.synergy_with:
                        continue
                    dist = abs(partner.start_idx - hit.start_idx)
                    lo, hi = hit.motif.synergy_distance
                    if lo <= dist <= hi:
                        self._add_synergy(
                            hit,
                            hit.motif.synergy_bonus_self,
                            f"{partner.motif.key}@{partner.span_label} ({hit.motif.synergy_label})",
                        )
                        self._add_synergy(
                            partner,
                            hit.motif.synergy_bonus_partner,
                            f"{hit.motif.key}@{hit.span_label} ({hit.motif.synergy_label_partner})",
                        )

            for pathway, rule in PATHWAY_SYNERGY.items():
                ph = [h for h in chain_hits if h.motif.pathway == pathway]
                if len(ph) >= rule["min_hits"] and len({h.motif.key for h in ph}) >= rule["min_distinct_keys"]:
                    for h in ph:
                        others = [f"{o.motif.key}@{o.span_label}" for o in ph if o is not h]
                        self._add_synergy(h, rule["bonus"], f"{rule['label']} with {', '.join(others[:3])}")

        hits.sort(key=lambda h: h.total_score, reverse=True)
        return hits

    def _add_synergy(self, hit: DegronHit, bonus: float, partner_label: str) -> None:
        if partner_label in hit.cooperative_partners:
            return
        hit.cooperative_partners.append(partner_label)
        prev = hit.score_breakdown.get("cooperative_synergy", 0.0)
        hit.score_breakdown["cooperative_synergy"] = round(prev + bonus, 1)
        hit.total_score = round(max(0.0, min(100.0, sum(hit.score_breakdown.values()))), 1)
        hit.confidence = self._tier(hit.total_score)

    @staticmethod
    def _tier(score: float) -> str:
        if score >= 72.0:
            return "High"
        if score >= 48.0:
            return "Medium"
        return "Low"
