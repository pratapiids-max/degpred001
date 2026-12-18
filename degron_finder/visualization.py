"""PyMOL visualization: highlights, labels, zoom, and APBS surface ramps (pymol imported lazily)."""
from __future__ import annotations

from typing import Dict, List, Optional

from .models import DegronHit

# --------------------------------------------------------------------------
# [6] PyMOL Visualizer & Electrostatic Surface Mapping
# --------------------------------------------------------------------------
class DegronVisualizer:
    """Step 6a: Highlights, labels, zooms, and maps per-chain APBS electrostatic surfaces in PyMOL."""

    def __init__(self):
        from pymol import cmd
        self.cmd = cmd

    def clear_previous(self, prefix: str = "deg_") -> None:
        for name in self.cmd.get_names("selections"):
            if name.startswith(prefix):
                self.cmd.delete(name)
        self.cmd.label("all", "")

    def highlight_hit(self, obj: str, hit: DegronHit, index: int, zoom: bool = False) -> str:
        cmd = self.cmd
        resi_list = "+".join(r.sele_resi for r in hit.residues)
        chain_expr = f"chain '{hit.chain}' and " if hit.chain else ""
        sele = f"deg_{index + 1}_{hit.motif.key}_{hit.start_resi}"
        cmd.select(sele, f"({obj} and {chain_expr}resi {resi_list})")
        cmd.color(hit.motif.color, sele)
        cmd.show("sticks", f"({sele} and not name C+N+O)")
        mid_rec = hit.residues[len(hit.residues) // 2]
        cmd.label(
            f"({obj} and {chain_expr}resi {mid_rec.sele_resi} and name CA)",
            f"'{hit.motif.key} ({hit.total_score:.0f})'",
        )
        if zoom:
            cmd.zoom(sele, buffer=6.0, animate=0)
        return sele

    def focus_hit(self, obj: str, hit: DegronHit, index: int) -> None:
        sele = self.highlight_hit(obj, hit, index, zoom=True)
        try:
            self.cmd.center(sele, animate=0)
            self.cmd.zoom(sele, buffer=7.0, animate=0)
        except Exception:
            pass

    def map_potential_surfaces(
        self,
        obj: str,
        target_chain: str,
        target_map: Optional[str],
        partner_map: Optional[str] = None,
        chain_maps: Optional[Dict[str, str]] = None,
        vmin: float = -5.0,
        vmax: float = 5.0,
    ) -> List[str]:
        """Step 6b: Apply per-chain red-white-blue APBS surface color ramps to target and partner chains."""
        cmd = self.cmd
        created: List[str] = []
        levels = [vmin, 0.0, vmax]
        colors = ["red", "white", "blue"]
        public_names = set(cmd.get_names("public"))

        resolved_maps: Dict[str, str] = dict(chain_maps or {})
        if target_map and target_map in public_names:
            resolved_maps.setdefault(target_chain or "ALL", target_map)
        if partner_map and partner_map in public_names:
            other_chains = [c for c in cmd.get_chains(obj) if c and c != target_chain] if target_chain else []
            if len(other_chains) == 1:
                resolved_maps.setdefault(other_chains[0], partner_map)

        for ch, map_name in resolved_maps.items():
            if not map_name or map_name not in public_names:
                continue
            if ch and ch != "ALL":
                sele = f"({obj} and chain '{ch}' and polymer.protein)"
                ramp_name = f"deg_ramp_{obj}_{ch}"
                transparency = 0.15 if ch == target_chain else 0.30
            else:
                sele = f"({obj} and polymer.protein)"
                ramp_name = f"deg_ramp_{obj}_ALL"
                transparency = 0.20

            if ramp_name in public_names:
                cmd.delete(ramp_name)
            cmd.ramp_new(ramp_name, map_name, levels, colors)
            cmd.show("surface", sele)
            cmd.set("surface_color", ramp_name, sele)
            cmd.set("transparency", transparency, sele)
            created.append(ramp_name)

        return created
