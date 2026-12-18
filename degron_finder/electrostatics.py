"""OpenDX grid parsing and per-chain PDB2PQR/APBS electrostatic mapping."""
from __future__ import annotations

import math
import os
import subprocess
import sys
import tempfile
from typing import Any, Dict, List, Optional, Tuple

from .config import DEFAULT_APBS_EXE, DEFAULT_PDB2PQR_EXE, _resolve_binary

# --------------------------------------------------------------------------
# [4b] Per-Chain Electrostatic Surface Mapping Bridge (OpenDX + APBS)
# --------------------------------------------------------------------------
class DxGrid:
    """Step 4d-i: Holds parsed OpenDX grid metadata and potential array."""

    def __init__(
        self,
        counts: Tuple[int, int, int],
        origin: Tuple[float, float, float],
        spacing: Tuple[float, float, float],
        values: List[float],
    ):
        self.counts = counts
        self.origin = origin
        self.spacing = spacing
        self.values = values

    def _grid_val(self, ix: int, iy: int, iz: int) -> float:
        nx, ny, nz = self.counts
        ix = max(0, min(nx - 1, ix))
        iy = max(0, min(ny - 1, iy))
        iz = max(0, min(nz - 1, iz))
        return self.values[(ix * ny + iy) * nz + iz]

    def interpolate_at(self, coord: Tuple[float, float, float]) -> Optional[float]:
        nx, ny, nz = self.counts
        ox, oy, oz = self.origin
        hx, hy, hz = self.spacing
        x, y, z = coord
        gx = (x - ox) / hx if hx else 0.0
        gy = (y - oy) / hy if hy else 0.0
        gz = (z - oz) / hz if hz else 0.0
        if not (0.0 <= gx <= nx - 1 and 0.0 <= gy <= ny - 1 and 0.0 <= gz <= nz - 1):
            return None
        x0, y0, z0 = int(math.floor(gx)), int(math.floor(gy)), int(math.floor(gz))
        x1, y1, z1 = min(nx - 1, x0 + 1), min(ny - 1, y0 + 1), min(nz - 1, z0 + 1)
        tx, ty, tz = gx - x0, gy - y0, gz - z0

        c000 = self._grid_val(x0, y0, z0)
        c100 = self._grid_val(x1, y0, z0)
        c010 = self._grid_val(x0, y1, z0)
        c110 = self._grid_val(x1, y1, z0)
        c001 = self._grid_val(x0, y0, z1)
        c101 = self._grid_val(x1, y0, z1)
        c011 = self._grid_val(x0, y1, z1)
        c111 = self._grid_val(x1, y1, z1)

        c00 = c000 * (1.0 - tx) + c100 * tx
        c10 = c010 * (1.0 - tx) + c110 * tx
        c01 = c001 * (1.0 - tx) + c101 * tx
        c11 = c011 * (1.0 - tx) + c111 * tx

        c0 = c00 * (1.0 - ty) + c10 * ty
        c1 = c01 * (1.0 - ty) + c11 * ty
        return c0 * (1.0 - tz) + c1 * tz


class ElectrostaticMapper:
    """Step 4d-ii: Runs per-chain PDB2PQR + APBS with caching and chain-matched complementarity."""

    def __init__(self, cmd=None, force_field: str = "AMBER"):
        if cmd is None and "pymol" in sys.modules:
            from pymol import cmd as pymol_cmd
            cmd = pymol_cmd
        self.cmd = cmd
        self.force_field = (force_field or "AMBER").strip().upper()
        self.pdb2pqr_bin = _resolve_binary(["pdb2pqr", "pdb2pqr.exe"], DEFAULT_PDB2PQR_EXE)
        self.apbs_bin = _resolve_binary(["apbs", "apbs.exe"], DEFAULT_APBS_EXE)
        self.last_error: str = ""
        self._grid_meta: Optional[Dict[str, Any]] = None
        self._grid_values: Optional[List[float]] = None
        self.target_grid: Optional[DxGrid] = None
        self.partner_grid: Optional[DxGrid] = None
        self.grids_by_chain: Dict[Tuple[str, str, str], DxGrid] = {}
        self.maps_by_chain: Dict[Tuple[str, str, str], str] = {}

    @property
    def is_available(self) -> bool:
        return bool(self.pdb2pqr_bin and self.apbs_bin)

    @staticmethod
    def parse_dx_file(dx_path: str) -> Optional[DxGrid]:
        if not os.path.exists(dx_path):
            return None
        nx = ny = nz = 0
        ox = oy = oz = 0.0
        hx = hy = hz = 1.0
        values: List[float] = []
        reading_data = False

        with open(dx_path, "r", encoding="utf-8", errors="ignore") as fh:
            for raw_line in fh:
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                if line.startswith("object 1 class gridpositions counts"):
                    parts = line.split()
                    nx, ny, nz = int(parts[-3]), int(parts[-2]), int(parts[-1])
                elif line.startswith("origin"):
                    parts = line.split()
                    ox, oy, oz = float(parts[-3]), float(parts[-2]), float(parts[-1])
                elif line.startswith("delta") and not reading_data:
                    parts = line.split()
                    dx_v, dy_v, dz_v = float(parts[-3]), float(parts[-2]), float(parts[-1])
                    if dx_v > 0 and dy_v == 0 and dz_v == 0:
                        hx = dx_v
                    elif dy_v > 0 and dx_v == 0 and dz_v == 0:
                        hy = dy_v
                    elif dz_v > 0 and dx_v == 0 and dy_v == 0:
                        hz = dz_v
                elif line.startswith("object 3 class array"):
                    reading_data = True
                elif reading_data and not line.startswith("attribute") and not line.startswith("object"):
                    for tok in line.split():
                        try:
                            values.append(float(tok))
                        except ValueError:
                            pass

        if nx > 1 and ny > 1 and nz > 1 and len(values) >= nx * ny * nz:
            return DxGrid((nx, ny, nz), (ox, oy, oz), (hx, hy, hz), values[: nx * ny * nz])
        return None

    def _cache_key(self, obj: str, chain: str) -> Tuple[str, str, str]:
        return (obj, chain or "ALL", self.force_field)

    def get_chain_grid(self, obj: str, chain: str) -> Optional[DxGrid]:
        key = self._cache_key(obj, chain)
        if key in self.grids_by_chain:
            return self.grids_by_chain[key]
        if not chain:
            return self.target_grid
        return None

    def load_dx_grid(self, dx_path: str, role: str = "target", obj: str = "", chain: str = "") -> bool:
        grid = self.parse_dx_file(dx_path)
        if not grid:
            return False
        self._grid_meta = {"counts": grid.counts, "origin": grid.origin, "spacing": grid.spacing}
        self._grid_values = grid.values
        if obj:
            self.grids_by_chain[self._cache_key(obj, chain)] = grid
        if role == "partner":
            self.partner_grid = grid
        else:
            self.target_grid = grid
        return True

    def _run_apbs_for_sele(
        self,
        sele: str,
        map_name: str,
        role: str,
        obj: str = "",
        chain: str = "",
        force_recompute: bool = False,
    ) -> Optional[DxGrid]:
        cache_key = self._cache_key(obj, chain) if obj else None
        if (
            cache_key
            and not force_recompute
            and cache_key in self.grids_by_chain
            and cache_key in self.maps_by_chain
            and self.cmd
            and self.maps_by_chain[cache_key] in self.cmd.get_names("public")
        ):
            cached_grid = self.grids_by_chain[cache_key]
            if role == "partner":
                self.partner_grid = cached_grid
            else:
                self.target_grid = cached_grid
            return cached_grid

        if not self.is_available or not self.cmd:
            self.last_error = "pdb2pqr or apbs executable not found."
            return None
        n_atoms = self.cmd.count_atoms(sele)
        if n_atoms == 0:
            self.last_error = f"Empty selection for {role}: {sele}"
            return None

        tmpdir = tempfile.mkdtemp(prefix=f"degron_apbs_{role}_")
        pdb_path = os.path.join(tmpdir, "input.pdb")
        pqr_path = os.path.join(tmpdir, "input.pqr")
        dx_prefix = os.path.join(tmpdir, "pot")
        dx_path = dx_prefix + ".dx"

        env = os.environ.copy()
        extra_dirs = [
            os.path.dirname(self.apbs_bin),
            os.path.dirname(self.pdb2pqr_bin),
            os.path.dirname(DEFAULT_APBS_EXE),
            os.path.dirname(DEFAULT_PDB2PQR_EXE),
        ]
        env["PATH"] = os.pathsep.join([d for d in extra_dirs if d and os.path.isdir(d)] + [env.get("PATH", "")])

        try:
            self.cmd.save(pdb_path, sele)
            res1 = subprocess.run(
                [self.pdb2pqr_bin, f"--ff={self.force_field}", pdb_path, pqr_path],
                capture_output=True,
                text=True,
                timeout=120,
                env=env,
            )
            if res1.returncode != 0 or not os.path.exists(pqr_path):
                err = (res1.stderr or res1.stdout or "").strip()
                self.last_error = f"pdb2pqr ({role}) failed: {err[:240]}"
                print(f"[Degron Finder v8] {self.last_error}")
                return None

            in_path = dx_prefix + ".in"
            with open(in_path, "w", encoding="utf-8") as fh:
                fh.write(
                    f"read\n    mol pqr {pqr_path}\nend\nelec\n    mg-auto\n    dime 65 65 65\n"
                    f"    cglen 64 64 64\n    fglen 40 40 40\n    cgcent mol 1\n    fgcent mol 1\n"
                    f"    mol 1\n    lpbe\n    bcfl sdh\n    chgm spl2\n    srfm smol\n"
                    f"    srad 1.4\n    swin 0.3\n    sdens 10.0\n    temp 298.15\n"
                    f"    calcenergy total\n    calcforce no\n    pdie 2.0\n    sdie 78.54\n"
                    f"    write pot dx {dx_prefix}\nend\nquit\n"
                )
            res2 = subprocess.run(
                [self.apbs_bin, in_path],
                capture_output=True,
                text=True,
                timeout=180,
                env=env,
            )
            if res2.returncode != 0 or not os.path.exists(dx_path):
                err = (res2.stderr or res2.stdout or "").strip()
                self.last_error = f"apbs ({role}) failed: {err[:240]}"
                print(f"[Degron Finder v8] {self.last_error}")
                return None

            if not self.load_dx_grid(dx_path, role=role, obj=obj, chain=chain):
                self.last_error = f"Failed to parse OpenDX grid for {role}: {dx_path}"
                print(f"[Degron Finder v8] {self.last_error}")
                return None

            if map_name in self.cmd.get_names("public"):
                self.cmd.delete(map_name)
            self.cmd.load(dx_path, map_name, format="dx")
            if cache_key:
                self.maps_by_chain[cache_key] = map_name
            self.last_error = ""
            return self.partner_grid if role == "partner" else self.target_grid
        except Exception as exc:
            self.last_error = f"APBS error ({role}): {exc}"
            print(f"[Degron Finder v8] {self.last_error}")
            return None

    def run_pdb2pqr_apbs(self, obj: str, chain: str = "", force_recompute: bool = False) -> Optional[str]:
        sele = f"({obj} and chain '{chain}' and polymer.protein)" if chain else f"({obj} and polymer.protein)"
        map_name = f"deg_apbs_{obj}_{chain or 'ALL'}"
        grid = self._run_apbs_for_sele(
            sele, map_name, role="target", obj=obj, chain=chain, force_recompute=force_recompute
        )
        return self.maps_by_chain.get(self._cache_key(obj, chain), map_name) if grid else None

    def run_per_chain_apbs(
        self,
        obj: str,
        target_chain: str = "",
        partner_chains: Optional[List[str]] = None,
        force_recompute: bool = False,
    ) -> Dict[str, Any]:
        """Step 4d-iii: Compute and cache separate APBS maps for target chain and each partner chain."""
        chain_maps: Dict[str, str] = {}
        target_map = self.run_pdb2pqr_apbs(obj, target_chain, force_recompute=force_recompute)
        if target_map:
            chain_maps[target_chain or "ALL"] = target_map

        if self.cmd:
            all_chains = self.cmd.get_chains(obj)
            if partner_chains is None:
                partners = [c for c in all_chains if c and c != target_chain] if target_chain else []
            else:
                partners = [c for c in partner_chains if c and c != target_chain]

            for p_ch in partners:
                p_map = self.run_pdb2pqr_apbs(obj, p_ch, force_recompute=force_recompute)
                if p_map:
                    chain_maps[p_ch] = p_map

        first_partner_map = next(
            (m for ch, m in chain_maps.items() if ch != (target_chain or "ALL")),
            None,
        )
        return {
            "target_map": target_map,
            "partner_map": first_partner_map,
            "chain_maps": chain_maps,
        }

    def run_dual_apbs(
        self, obj: str, target_chain: str = "", force_recompute: bool = False
    ) -> Dict[str, Optional[str]]:
        """Step 4d-iii-compat: Backward-compatible wrapper around run_per_chain_apbs."""
        res = self.run_per_chain_apbs(obj, target_chain, force_recompute=force_recompute)
        return {"target_map": res.get("target_map"), "partner_map": res.get("partner_map")}

    def sample_potential_kt(
        self,
        coords: List[Tuple[float, float, float]],
        grid: Optional[DxGrid] = None,
        obj: str = "",
        chain: str = "",
    ) -> Optional[float]:
        g = grid
        if g is None and obj:
            g = self.get_chain_grid(obj, chain)
        if g is None:
            g = self.target_grid
        if g is None and self._grid_meta and self._grid_values:
            g = DxGrid(self._grid_meta["counts"], self._grid_meta["origin"], self._grid_meta["spacing"], self._grid_values)
        if not g or not coords:
            return None
        vals = [v for c in coords if (v := g.interpolate_at(c)) is not None]
        return round(sum(vals) / len(vals), 3) if vals else None

    def sample_interface_complementarity(
        self,
        motif_coords: List[Tuple[float, float, float]],
        partner_coords: List[Tuple[float, float, float]],
        obj: str = "",
        target_chain: str = "",
        partner_coords_by_chain: Optional[Dict[str, List[Tuple[float, float, float]]]] = None,
    ) -> Dict[str, Any]:
        """Step 4d-iv: Compare electrostatic potentials using per-chain grids when available."""
        t_grid = self.get_chain_grid(obj, target_chain) if obj else self.target_grid
        t_grid = t_grid or self.target_grid
        if not t_grid or not motif_coords:
            return {}

        t_vals = [v for c in motif_coords if (v := t_grid.interpolate_at(c)) is not None]
        if not t_vals:
            return {}

        p_vals: List[float] = []
        matched_chains: List[str] = []
        if partner_coords_by_chain:
            for p_ch, p_coords in partner_coords_by_chain.items():
                p_grid = self.get_chain_grid(obj, p_ch) if obj else None
                if p_grid is None:
                    p_grid = self.partner_grid or t_grid
                vals = [v for c in p_coords if (v := p_grid.interpolate_at(c)) is not None]
                if vals:
                    p_vals.extend(vals)
                    if p_ch:
                        matched_chains.append(p_ch)
        elif partner_coords:
            p_grid = self.partner_grid or t_grid
            p_vals = [v for c in partner_coords if (v := p_grid.interpolate_at(c)) is not None]

        if not p_vals:
            return {}

        mean_t = sum(t_vals) / len(t_vals)
        mean_p = sum(p_vals) / len(p_vals)
        product = mean_t * mean_p
        if abs(mean_t) < 0.25 or abs(mean_p) < 0.25:
            status = "neutral_or_polar"
            score_delta = 1.5
        elif product < 0.0:
            status = "complementary"
            score_delta = min(6.0, round(2.0 + math.sqrt(abs(product)) * 1.2, 1))
        else:
            status = "same_sign_repulsion"
            score_delta = max(-5.0, round(-1.5 - math.sqrt(abs(product)) * 1.0, 1))

        out: Dict[str, Any] = {
            "target_iface_pot_kt": round(mean_t, 3),
            "partner_iface_pot_kt": round(mean_p, 3),
            "complementarity_status": status,
            "complementarity_delta": score_delta,
        }
        if matched_chains:
            out["partner_chains_sampled"] = sorted(set(matched_chains))
        return out
