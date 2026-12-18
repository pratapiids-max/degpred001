"""3D structural context engine (PyMOL-dependent; pymol imported lazily)."""
from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Set, Tuple

from .models import ResidueRecord
from .scanning import AA3_TO_1, decode_residue

# --------------------------------------------------------------------------
# [4] 3D Structural Context Engine (PyMOL-dependent)
# --------------------------------------------------------------------------
class StructuralContext:
    """Step 4a: Computes 3D geometry, SASA, disorder, ternary glue/CRBN distance, and Lysines."""

    def __init__(self, obj: str, chain: str):
        from pymol import cmd
        self.cmd = cmd
        self.obj = obj
        self.chain = chain
        self.records: List[ResidueRecord] = []
        self._idx_by_resi: Dict[str, int] = {}
        self._ss_by_idx: Dict[int, str] = {}
        self._sasa_by_idx: Dict[int, float] = {}
        self._is_alphafold: bool = False
        self._build_context()

    def _chain_sele(self) -> str:
        return f"({self.obj} and chain '{self.chain}')" if self.chain else f"({self.obj})"

    def _build_context(self) -> None:
        cmd = self.cmd
        sele = self._chain_sele()
        cmd.dss(sele)

        model = cmd.get_model(sele + " and polymer.protein")
        ca_atoms = [a for a in model.atom if a.name == "CA"]
        if not ca_atoms:
            ca_atoms = [a for a in model.atom if a.name == "CA" or a.resn in AA3_TO_1]

        sc_coords_by_resi: Dict[str, Tuple[float, float, float]] = {}
        for a in model.atom:
            if a.name == "NZ":
                sc_coords_by_resi[a.resi] = (float(a.coord[0]), float(a.coord[1]), float(a.coord[2]))
            elif a.name == "CB" and a.resi not in sc_coords_by_resi:
                sc_coords_by_resi[a.resi] = (float(a.coord[0]), float(a.coord[1]), float(a.coord[2]))

        oxt_resis: Set[str] = {a.resi for a in model.atom if a.name == "OXT"}
        seen_resi: Set[str] = set()
        unique_cas = []
        for a in ca_atoms:
            if a.resi not in seen_resi:
                seen_resi.add(a.resi)
                unique_cas.append(a)

        def resi_sort_key(atom):
            m = re.match(r"^(-?\d+)(.*)$", str(atom.resi).strip())
            return (int(m.group(1)), m.group(2)) if m else (0, str(atom.resi))

        unique_cas.sort(key=resi_sort_key)

        b_vals = [float(a.b) for a in unique_cas]
        if b_vals and max(b_vals) <= 100.0 and min(b_vals) >= 0.0:
            high_frac = sum(1 for b in b_vals if b >= 50.0) / len(b_vals)
            self._is_alphafold = high_frac > 0.65 and (sum(b_vals) / len(b_vals)) > 55.0

        for idx, a in enumerate(unique_cas):
            resi_str = str(a.resi).strip()
            m = re.match(r"^(-?\d+)(.*)$", resi_str)
            resseq = int(m.group(1)) if m else idx + 1
            icode = m.group(2) if m else ""
            aa, ptm = decode_residue(a.resn)
            ss_val = a.ss if a.ss else "L"

            rec = ResidueRecord(
                seq_idx=idx,
                chain=self.chain,
                resi=resi_str,
                resseq=resseq,
                icode=icode,
                resn=a.resn.strip().upper(),
                aa=aa,
                ptm=ptm,
                b_factor=float(a.b),
                ca_coord=(float(a.coord[0]), float(a.coord[1]), float(a.coord[2])),
                sc_coord=sc_coords_by_resi.get(a.resi),
                ss=ss_val,
                is_chain_nterm=(idx == 0),
                is_chain_cterm=(idx == len(unique_cas) - 1 or resi_str in oxt_resis),
            )
            self.records.append(rec)
            self._idx_by_resi[resi_str] = idx
            self._ss_by_idx[idx] = ss_val

        self._precompute_sasa()

    def _precompute_sasa(self) -> None:
        cmd = self.cmd
        sele = self._chain_sele() + " and polymer.protein"
        old_dot = None
        try:
            old_dot = cmd.get("dot_solvent")
            cmd.set("dot_solvent", 1)
            rel_dict = cmd.get_sasa_relative(sele, quiet=1)
            if isinstance(rel_dict, dict):
                for key_tuple, val in rel_dict.items():
                    resi_str = str(key_tuple[3]).strip()
                    if resi_str in self._idx_by_resi:
                        self._sasa_by_idx[self._idx_by_resi[resi_str]] = float(val)
        except Exception:
            pass
        finally:
            if old_dot is not None:
                try:
                    cmd.set("dot_solvent", old_dot)
                except Exception:
                    pass

    @staticmethod
    def _dist(c1: Tuple[float, float, float], c2: Tuple[float, float, float]) -> float:
        return math.sqrt(
            (c1[0] - c2[0]) ** 2 + (c1[1] - c2[1]) ** 2 + (c1[2] - c2[2]) ** 2
        )

    @staticmethod
    def _centroid(coords: List[Tuple[float, float, float]]) -> Tuple[float, float, float]:
        n = max(1, len(coords))
        return (
            sum(c[0] for c in coords) / n,
            sum(c[1] for c in coords) / n,
            sum(c[2] for c in coords) / n,
        )

    def span_sasa(self, span_recs: List[ResidueRecord]) -> float:
        vals = [self._sasa_by_idx[r.seq_idx] for r in span_recs if r.seq_idx in self._sasa_by_idx]
        return (sum(vals) / len(vals)) if vals else 0.5

    def span_disorder_score(self, span_recs: List[ResidueRecord]) -> Tuple[float, str]:
        if not span_recs:
            return 0.5, "unknown"
        pack_scores = []
        for r in span_recs:
            neighbors = sum(
                1
                for other in self.records
                if abs(other.seq_idx - r.seq_idx) > 2
                and self._dist(r.ca_coord, other.ca_coord) <= 10.0
            )
            pack_scores.append(max(0.0, min(1.0, (14.0 - neighbors) / 10.0)))
        mean_pack_flex = sum(pack_scores) / len(pack_scores)

        if self._is_alphafold:
            mean_plddt = sum(r.b_factor for r in span_recs) / len(span_recs)
            plddt_flex = max(0.0, min(1.0, (90.0 - mean_plddt) / 45.0))
            return 0.65 * plddt_flex + 0.35 * mean_pack_flex, f"pLDDT={mean_plddt:.1f}"

        all_b = [r.b_factor for r in self.records]
        mean_b = sum(all_b) / len(all_b) if all_b else 20.0
        sd_b = math.sqrt(sum((b - mean_b) ** 2 for b in all_b) / max(1, len(all_b))) or 1.0
        span_b = sum(r.b_factor for r in span_recs) / len(span_recs)
        z_b = (span_b - mean_b) / sd_b
        b_flex = max(0.0, min(1.0, 0.5 + 0.25 * z_b))
        return 0.45 * b_flex + 0.55 * mean_pack_flex, f"B={span_b:.1f}"

    def find_nearby_partner_coords_by_chain(
        self, span_recs: List[ResidueRecord], cutoff: float = 12.0
    ) -> Dict[str, List[Tuple[float, float, float]]]:
        """Step 4b-i: Collect nearby partner/CRBN coordinates grouped by partner chain ID."""
        if not self.chain or not span_recs:
            return {}
        motif_coords = [r.sc_coord or r.ca_coord for r in span_recs]
        partner_sele = f"({self.obj} and polymer.protein and not chain '{self.chain}')"
        grouped: Dict[str, List[Tuple[float, float, float]]] = {}
        try:
            p_model = self.cmd.get_model(partner_sele)
            for pa in p_model.atom:
                pc = (float(pa.coord[0]), float(pa.coord[1]), float(pa.coord[2]))
                if any(self._dist(mc, pc) <= cutoff for mc in motif_coords):
                    p_chain = str(pa.chain or "").strip()
                    grouped.setdefault(p_chain, []).append(pc)
            return grouped
        except Exception:
            return {}

    def find_nearby_partner_coords(
        self, span_recs: List[ResidueRecord], cutoff: float = 12.0
    ) -> List[Tuple[float, float, float]]:
        """Step 4b-ia: Flattened partner/CRBN coordinate list for backward compatibility."""
        grouped = self.find_nearby_partner_coords_by_chain(span_recs, cutoff=cutoff)
        out: List[Tuple[float, float, float]] = []
        for coords in grouped.values():
            out.extend(coords)
        return out

    def check_complex_interface(self, span_recs: List[ResidueRecord]) -> Dict[str, Any]:
        """Step 4b-ii: True ternary glue-interface distance check between degron, glue/ligand, and CRBN/partner."""
        resi_list = "+".join(r.sele_resi for r in span_recs)
        chain_expr = f"chain '{self.chain}' and " if self.chain else ""
        motif_sele = f"({self.obj} and {chain_expr}resi {resi_list})"
        info: Dict[str, Any] = {
            "near_ligand": False,
            "near_glue_ligand": False,
            "near_crbn_or_partner": False,
            "near_partner_chain": False,
            "min_glue_dist_A": None,
            "min_crbn_partner_dist_A": None,
            "glue_to_partner_dist_A": None,
            "ternary_bridge_confirmed": False,
        }
        try:
            lig_sele = f"({self.obj} and organic and not solvent)"
            motif_coords = [r.sc_coord or r.ca_coord for r in span_recs]
            motif_c = self._centroid(motif_coords) if motif_coords else (0.0, 0.0, 0.0)

            lig_model = self.cmd.get_model(lig_sele)
            lig_coords = [(float(la.coord[0]), float(la.coord[1]), float(la.coord[2])) for la in lig_model.atom]
            min_ld: Optional[float] = None
            nearest_glue_c: Optional[Tuple[float, float, float]] = None
            for mc in motif_coords:
                for lc in lig_coords:
                    d = self._dist(mc, lc)
                    if min_ld is None or d < min_ld:
                        min_ld = d
                        nearest_glue_c = lc
            if min_ld is not None:
                info["min_glue_dist_A"] = round(min_ld, 2)
                info["near_glue_ligand"] = min_ld <= 12.0
                info["near_ligand"] = min_ld <= 14.0

            min_pd: Optional[float] = None
            nearest_partner_c: Optional[Tuple[float, float, float]] = None
            partner_coords: List[Tuple[float, float, float]] = []
            if self.chain:
                partner_sele = f"({self.obj} and polymer.protein and not chain '{self.chain}')"
                p_model = self.cmd.get_model(partner_sele)
                partner_coords = [(float(pa.coord[0]), float(pa.coord[1]), float(pa.coord[2])) for pa in p_model.atom]
                for mc in motif_coords:
                    for pc in partner_coords:
                        d = self._dist(mc, pc)
                        if min_pd is None or d < min_pd:
                            min_pd = d
                            nearest_partner_c = pc
                if min_pd is not None:
                    info["min_crbn_partner_dist_A"] = round(min_pd, 2)
                    info["near_partner_chain"] = min_pd <= 12.0
                    info["near_crbn_or_partner"] = min_pd <= 14.0

            if nearest_glue_c is not None and partner_coords:
                glue_to_partner = min(self._dist(nearest_glue_c, pc) for pc in partner_coords)
                info["glue_to_partner_dist_A"] = round(glue_to_partner, 2)
                if min_ld is not None and min_pd is not None:
                    deg_to_partner = self._dist(motif_c, nearest_partner_c) if nearest_partner_c else 99.0
                    if min_ld <= 7.5 and glue_to_partner <= 7.5 and deg_to_partner <= 16.0:
                        info["ternary_bridge_confirmed"] = True
        except Exception:
            pass
        return info

    def check_beta_hairpin_gloop(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        """Step 4c: Broadened check for beta-hairpin Gly turn geometry (GSPT1 G575, CK1alpha G40, ZF/non-ZF)."""
        gly_recs = [r for r in span_recs if r.aa == "G"]
        if not gly_recs:
            return False, {"reason": "no_glycine"}

        g_rec = gly_recs[len(gly_recs) // 2]
        idx = g_rec.seq_idx
        ss_center = self._ss_by_idx.get(idx, "L")
        up_strands = [self.records[i] for i in range(max(0, idx - 8), idx) if self._ss_by_idx.get(i) in ("S", "H")]
        dn_strands = [self.records[i] for i in range(idx + 1, min(len(self.records), idx + 9)) if self._ss_by_idx.get(i) in ("S", "H")]

        min_strand_dist = 99.9
        for u in up_strands:
            for d in dn_strands:
                dist = self._dist(u.ca_coord, d.ca_coord)
                if dist < min_strand_dist:
                    min_strand_dist = dist

        iface = self.check_complex_interface(span_recs)
        hairpin_by_geom = (len(up_strands) >= 1 and len(dn_strands) >= 1 and min_strand_dist <= 11.5)
        turn_near_complex = (ss_center in ("L", "T", "S")) and (iface["near_glue_ligand"] or iface["near_crbn_or_partner"])
        passed = (ss_center in ("L", "T", "S")) and (hairpin_by_geom or turn_near_complex)
        return passed, {
            "gly_resi": g_rec.resi,
            "center_ss": ss_center,
            "strand_pair_min_dist": round(min_strand_dist, 2) if min_strand_dist < 90 else None,
            "near_glue_or_crbn": bool(iface["near_glue_ligand"] or iface["near_crbn_or_partner"]),
        }

    def check_zf_gloop(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        is_hairpin, hp_info = self.check_beta_hairpin_gloop(span_recs)
        return is_hairpin, hp_info

    def check_glue_interface_loop(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        iface = self.check_complex_interface(span_recs)
        ss_list = [self._ss_by_idx.get(r.seq_idx, "L") for r in span_recs]
        loop_frac = sum(1 for s in ss_list if s in ("L", "T")) / max(1, len(ss_list))
        sasa = self.span_sasa(span_recs)
        passed = iface["near_glue_ligand"] or iface["near_crbn_or_partner"] or (loop_frac >= 0.5 and sasa >= 0.35)
        return passed, {"loop_fraction": round(loop_frac, 2), **iface}

    def check_amphipathic_helix(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        ss_list = [self._ss_by_idx.get(r.seq_idx, "L") for r in span_recs]
        h_frac = sum(1 for s in ss_list if s == "H") / max(1, len(ss_list))
        return h_frac >= 0.5, {"helix_fraction": round(h_frac, 2)}

    def check_beta_turn(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        if len(span_recs) < 4:
            return False, {}
        d = self._dist(span_recs[0].ca_coord, span_recs[-1].ca_coord)
        return d <= 8.5, {"end_to_end_ca_dist": round(d, 2)}

    def check_terminus(self, span_recs: List[ResidueRecord], which: str) -> Tuple[bool, Dict[str, Any]]:
        if not self.records or not span_recs:
            return False, {}
        if which == "n":
            offset = span_recs[0].seq_idx
            return (self.records[0].is_chain_nterm and offset <= 3), {"terminal_offset": offset}
        offset = (len(self.records) - 1) - span_recs[-1].seq_idx
        return (self.records[-1].is_chain_cterm and offset <= 2), {"terminal_offset": offset}

    def check_terminus_n(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        return self.check_terminus(span_recs, "n")

    def check_terminus_c(self, span_recs: List[ResidueRecord]) -> Tuple[bool, Dict[str, Any]]:
        return self.check_terminus(span_recs, "c")

    def find_ubiquitination_lysines(
        self,
        span_recs: List[ResidueRecord],
        min_dist: float = 5.0,
        max_dist: float = 35.0,
        min_sasa: float = 0.25,
    ) -> List[str]:
        span_indices = {r.seq_idx for r in span_recs}
        center = (
            sum(r.ca_coord[0] for r in span_recs) / len(span_recs),
            sum(r.ca_coord[1] for r in span_recs) / len(span_recs),
            sum(r.ca_coord[2] for r in span_recs) / len(span_recs),
        )
        candidates: List[Tuple[float, str]] = []
        for r in self.records:
            if r.aa != "K" or r.seq_idx in span_indices or r.ptm in ("ACETYL", "METHYL"):
                continue
            if self._sasa_by_idx.get(r.seq_idx, 0.4) < min_sasa:
                continue
            d = self._dist(center, r.ca_coord)
            if min_dist <= d <= max_dist:
                candidates.append((d, f"K{r.resi}({d:.1f}A)"))
        candidates.sort(key=lambda x: x[0])
        return [label for _, label in candidates[:6]]


STRUCTURAL_CHECKS: Dict[str, str] = {
    "beta_hairpin_gloop": "check_beta_hairpin_gloop",
    "zf_gloop": "check_zf_gloop",
    "glue_interface_loop": "check_glue_interface_loop",
    "amphipathic_helix": "check_amphipathic_helix",
    "beta_turn_surface": "check_beta_turn",
    "n_terminus": "check_terminus_n",
    "c_terminus": "check_terminus_c",
}
