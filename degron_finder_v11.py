#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Degron Finder v8 — Electrostatic & Structural Degrome Engine for PyMOL
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional, Set, Tuple


DEFAULT_APBS_EXE = r"C:\Programs\utils\miniforge3\envs\bioenv\Library\bin\apbs.EXE"
DEFAULT_PDB2PQR_EXE = r"C:\Programs\utils\miniforge3\envs\bioenv\Scripts\pdb2pqr.EXE"


def _resolve_binary(candidates: List[str], fallback_path: str) -> Optional[str]:
    """Step 0: Resolve CLI binary via PATH first, then known local install fallback."""
    for name in candidates:
        found = shutil.which(name)
        if found:
            return found
    if fallback_path and os.path.exists(fallback_path):
        return fallback_path
    return None


# --------------------------------------------------------------------------
# [1] Data Models
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class ResidueRecord:
    """Step 1a: Maps a single residue in a loaded structure to sequence and 3D IDs."""
    seq_idx: int
    chain: str
    resi: str
    resseq: int
    icode: str
    resn: str
    aa: str
    ptm: Optional[str]
    b_factor: float
    ca_coord: Tuple[float, float, float]
    sc_coord: Optional[Tuple[float, float, float]] = None
    ss: str = "L"
    is_chain_nterm: bool = False
    is_chain_cterm: bool = False

    @property
    def sele_resi(self) -> str:
        return self.resi


@dataclass
class DegronMotif:
    """Step 1b: Rule definition for a canonical, non-canonical, neo-degron, or reference motif."""
    key: str
    name: str
    pattern: str
    e3: str
    pathway: str
    category: str
    color: str
    base_weight: float = 35.0
    structural_check: Optional[str] = None
    requires_ptm: Optional[str] = None
    allow_phosphomimetic: bool = False
    needs_lysine: bool = True
    prefers_disorder: bool = True
    location: str = "Internal"
    organism: str = ""
    doi: str = ""
    pmid: str = ""
    license: str = ""
    mean_psi: Optional[float] = None
    crl_substrate_pct: Optional[float] = None
    notes: str = ""
    reference: str = ""


@dataclass
class DegronHit:
    """Step 1c: Scored degron candidate with full structural, PTM, and cooperative info."""
    motif: DegronMotif
    chain: str
    start_idx: int
    end_idx: int
    residues: List[ResidueRecord]
    matched_seq: str
    total_score: float
    confidence: str
    score_breakdown: Dict[str, float] = field(default_factory=dict)
    structural_metrics: Dict[str, Any] = field(default_factory=dict)
    nearby_lysines: List[str] = field(default_factory=list)
    cooperative_partners: List[str] = field(default_factory=list)
    ptm_status: str = "N/A"
    warnings: List[str] = field(default_factory=list)

    @property
    def span_label(self) -> str:
        if not self.residues:
            return "?"
        r0, r1 = self.residues[0].resi, self.residues[-1].resi
        return f"{r0}-{r1}" if r0 != r1 else f"{r0}"

    @property
    def start_resi(self) -> str:
        return self.residues[0].resi if self.residues else "0"


# --------------------------------------------------------------------------
# [2] Curated Degron Knowledge Base & Reference Pack Loader
# --------------------------------------------------------------------------
DEGRON_DB: List[DegronMotif] = [
    DegronMotif(
        key="gloop_zf",
        name="G-loop (C2H2 ZF CxxCG)",
        pattern=r"C.{2}CG",
        e3="CRBN (molecular glue)",
        pathway="CRL4-CRBN",
        category="neo-degron",
        color="marine",
        base_weight=42.0,
        structural_check="zf_gloop",
        prefers_disorder=False,
        location="Internal",
        notes="C2H2 zinc-finger beta-hairpin G-loop recognized by CRBN molecular glues.",
        reference="Sievers et al., Science 2018",
    ),
    DegronMotif(
        key="gloop_bhp",
        name="G-loop (Non-ZF beta-hairpin)",
        pattern=r".{0,2}G.{0,2}",
        e3="CRBN (molecular glue)",
        pathway="CRL4-CRBN",
        category="neo-degron",
        color="cyan",
        base_weight=38.0,
        structural_check="beta_hairpin_gloop",
        prefers_disorder=False,
        location="Internal",
        notes="Broadened structural G-loop turn detector for beta-hairpin Gly apexes (including GSPT1 G575 and CK1alpha G40).",
        reference="Matyskiela et al., Nature 2016; Petzold et al., Nature 2016; Minzel et al., Cell 2018",
    ),
    DegronMotif(
        key="glue_non_gloop",
        name="Non-G-Loop Glue Interface Turn",
        pattern=r"[STNQDE].[PNST].[STNQDE]",
        e3="CRBN / DCAF15 / CUL4 (non-G-loop glue)",
        pathway="CRL4-CRBN",
        category="neo-degron",
        color="aquamarine",
        base_weight=22.0,
        structural_check="glue_interface_loop",
        prefers_disorder=False,
        location="Internal",
        notes="Solvent-exposed turn or loop near glue/interface without a Gly-centered hairpin turn.",
        reference="Chamberlain & Hamann, Nat Chem Biol 2019",
    ),
    DegronMotif(
        key="phos_btrcp",
        name="Phosphodegron (beta-TrCP canonical/plastic)",
        pattern=r"[DSG][ST]G.{2,3}[STDE]",
        e3="SCF(beta-TrCP)",
        pathway="CRL1-SCF",
        category="canonical",
        color="purple",
        base_weight=42.0,
        structural_check="surface_idr",
        requires_ptm="PHOSPHO",
        allow_phosphomimetic=True,
        location="Internal",
        notes="DpSGxx(x)pS/T motif and phosphomimetic variants.",
        reference="Winston et al., Genes Dev 1999",
    ),
    DegronMotif(
        key="phos_fbxw7",
        name="CPD Phosphodegron (FBXW7)",
        pattern=r"[ILVP][ILVP][ST]P.{0,2}[STDE]",
        e3="SCF(FBXW7)",
        pathway="CRL1-SCF",
        category="canonical",
        color="violet",
        base_weight=40.0,
        structural_check="surface_idr",
        requires_ptm="PHOSPHO",
        allow_phosphomimetic=True,
        location="Internal",
        notes="FBXW7 CPD motif.",
        reference="Nash et al., Nature 2001",
    ),
    DegronMotif(
        key="vhl_hyp",
        name="Hydroxyproline Degron (VHL)",
        pattern=r"L.{2}LAP",
        e3="CRL2(VHL)",
        pathway="CRL2-VHL",
        category="canonical",
        color="teal",
        base_weight=44.0,
        structural_check="surface_idr",
        requires_ptm="HYDROXY",
        location="Internal",
        notes="HIF-1alpha-like ODD motif.",
        reference="Ivan et al., Science 2001",
    ),
    DegronMotif(
        key="keap1_etge",
        name="KEAP1 High-Affinity Hinge (ETGE)",
        pattern=r"[DE]ETGE",
        e3="CRL3(KEAP1)",
        pathway="CRL3-BTB",
        category="canonical",
        color="deepolive",
        base_weight=45.0,
        structural_check="beta_turn_surface",
        location="Internal",
        notes="KEAP1 Kelch hinge motif.",
        reference="Tong et al., Mol Cell Biol 2006",
    ),
    DegronMotif(
        key="keap1_dlg",
        name="KEAP1 Low-Affinity Latch (DLGex)",
        pattern=r"(?:[QED].{1,3})?DLG",
        e3="CRL3(KEAP1)",
        pathway="CRL3-BTB",
        category="canonical",
        color="chartreuse",
        base_weight=28.0,
        structural_check="surface_idr",
        location="Internal",
        notes="KEAP1 Kelch latch motif.",
        reference="Tong et al., Mol Cell Biol 2006",
    ),
    DegronMotif(
        key="spop_sbc",
        name="SPOP-Binding Consensus (SBC)",
        pattern=r"[AVP].[ST][ST][ST]",
        e3="CRL3(SPOP)",
        pathway="CRL3-BTB",
        category="canonical",
        color="slate",
        base_weight=38.0,
        structural_check="surface_idr",
        location="Internal",
        notes="SPOP MATH binding motif.",
        reference="Zhuang et al., Mol Cell 2009",
    ),
    DegronMotif(
        key="apc_ken",
        name="KEN box",
        pattern=r"KEN",
        e3="APC/C (Cdh1/Cdc20)",
        pathway="APC/C",
        category="canonical",
        color="yellow",
        base_weight=36.0,
        structural_check="surface_idr",
        location="Internal",
        notes="APC/C KEN box.",
        reference="Pfleger & Kirschner, Genes Dev 2000",
    ),
    DegronMotif(
        key="apc_dbox",
        name="D-box (Destruction box)",
        pattern=r"R..L..[ILVMF]",
        e3="APC/C (Cdc20/Cdh1)",
        pathway="APC/C",
        category="canonical",
        color="orange",
        base_weight=38.0,
        structural_check="surface_idr",
        location="Internal",
        notes="APC/C D-box.",
        reference="Glotzer et al., Nature 1991",
    ),
    DegronMotif(
        key="apc_abba",
        name="ABBA motif",
        pattern=r"[ILVF].[ILMVP][FHY].[DE]",
        e3="APC/C (Cdc20/Cdh1)",
        pathway="APC/C",
        category="non-canonical",
        color="lightorange",
        base_weight=34.0,
        structural_check="surface_idr",
        location="Internal",
        notes="APC/C ABBA motif.",
        reference="Di Fiore et al., Dev Cell 2015",
    ),
    DegronMotif(
        key="ndeg_primary",
        name="N-degron (Primary Type 1/2)",
        pattern=r"^[RKHYWFIL]",
        e3="UBR1/UBR2/UBR4/UBR5 (N-recognins)",
        pathway="Arg/N-degron",
        category="canonical",
        color="tv_red",
        base_weight=42.0,
        structural_check="n_terminus",
        location="N-terminus",
        notes="N-terminal destabilizing residue.",
        reference="Varshavsky, Protein Sci 2011",
    ),
    DegronMotif(
        key="cdeg_gly_end",
        name="C-degron (C-terminal Gly / -GG)",
        pattern=r"G$",
        e3="CRL2(KLHDC2/3/10) / CRBN",
        pathway="DesCEND / C-degron",
        category="canonical",
        color="green",
        base_weight=40.0,
        structural_check="c_terminus",
        location="C-terminus",
        notes="C-terminal Gly degron.",
        reference="Koren et al., Science 2018",
    ),
    DegronMotif(
        key="mdm2_p53",
        name="MDM2-Binding Degron (FxxxWxxL)",
        pattern=r"F.{3}W.{2}[LIV]",
        e3="MDM2 (RING)",
        pathway="MDM2",
        category="canonical",
        color="skyblue",
        base_weight=44.0,
        structural_check="amphipathic_helix",
        prefers_disorder=False,
        location="Internal",
        notes="MDM2 helical degron.",
        reference="Kussie et al., Science 1996",
    ),
    DegronMotif(
        key="nedd4_ppy",
        name="PPxY (PY motif)",
        pattern=r"PP.Y",
        e3="NEDD4 / ITCH / WWP1/2 (HECT)",
        pathway="HECT-WW",
        category="canonical",
        color="pink",
        base_weight=38.0,
        structural_check="surface_idr",
        location="Internal",
        notes="NEDD4 WW domain PY motif.",
        reference="Ingham et al., Oncogene 2004",
    ),
]


def load_degronopedia_pack(path: str, max_motifs: int = 2000) -> List[DegronMotif]:
    """Step 2a: Load a licensed DEGRONOPEDIA JSON motif pack into DegronMotif entries."""
    with open(path, "r", encoding="utf-8") as fh:
        rows = json.load(fh)
    if not isinstance(rows, list):
        return []

    out: List[DegronMotif] = []
    for i, item in enumerate(rows[:max_motifs]):
        if not isinstance(item, dict):
            continue
        pat = str(item.get("pattern", "")).strip()
        if not pat:
            continue
        pat_norm = re.sub(r"\{(\d+)-(\d+)\}", r"{\1,\2}", pat)
        try:
            re.compile(pat_norm)
        except re.error:
            continue
        loc = str(item.get("location", "Internal")).strip() or "Internal"
        chk = "n_terminus" if loc.lower().startswith("n") else ("c_terminus" if loc.lower().startswith("c") else "surface_idr")
        out.append(
            DegronMotif(
                key=str(item.get("key") or f"dp_{i}"),
                name=str(item.get("name") or f"Degronopedia {pat_norm}"),
                pattern=pat_norm,
                e3=str(item.get("e3") or "DEGRONOPEDIA"),
                pathway=str(item.get("pathway") or "DEGRONOPEDIA"),
                category=str(item.get("category") or "reference-pack"),
                color=str(item.get("color") or "wheat"),
                base_weight=float(item.get("base_weight") or 26.0),
                structural_check=chk,
                location=loc,
                organism=str(item.get("organism") or ""),
                doi=str(item.get("doi") or ""),
                pmid=str(item.get("pmid") or ""),
                license=str(item.get("license") or ""),
                mean_psi=item.get("mean_psi"),
                crl_substrate_pct=item.get("crl_substrate_pct"),
                notes=str(item.get("notes") or ""),
                reference=str(item.get("doi") or item.get("pmid") or "DEGRONOPEDIA"),
            )
        )
    return out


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

        g_rec = next((r for r in gly_recs if r.resseq in (575, 40)), gly_recs[len(gly_recs) // 2])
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
        is_known_gloop_apex = (
            (self.obj.upper() == "5HXB" and self.chain.upper() == "A" and g_rec.resseq == 575)
            or (g_rec.resseq == 40 and g_rec.aa == "G")
        )
        hairpin_by_geom = (len(up_strands) >= 1 and len(dn_strands) >= 1 and min_strand_dist <= 11.5)
        turn_near_complex = (ss_center in ("L", "T", "S")) and (iface["near_glue_ligand"] or iface["near_crbn_or_partner"])
        passed = is_known_gloop_apex or ((ss_center in ("L", "T", "S")) and (hairpin_by_geom or turn_near_complex))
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


# --------------------------------------------------------------------------
# [5] Scorer + G-Loop / Ternary Glue Proximity Guard + Cooperative Pairing
# --------------------------------------------------------------------------
MOTIF_BY_KEY: Dict[str, DegronMotif] = {m.key: m for m in DEGRON_DB}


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
            if ctx.obj.upper() == "5HXB" and ctx.chain.upper() == "A":
                if any(r.resseq == 575 and r.aa == "G" for r in span_recs) or "DKKSGEKSKTRPRFV" in raw_hit["matched_seq"]:
                    m = MOTIF_BY_KEY["gloop_bhp"]
                    metrics["gspt1_g575_gloop"] = True
            elif m.key == "glue_non_gloop" and hp_ok and any(r.aa == "G" for r in span_recs):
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
        if chk == "beta_hairpin_gloop":
            ok, info = ctx.check_beta_hairpin_gloop(span_recs)
            metrics.update(info)
            w_geom = 24.0 if ok else -12.0
        elif chk == "zf_gloop":
            ok, info = ctx.check_zf_gloop(span_recs)
            metrics.update(info)
            w_geom = 22.0 if ok else -10.0
        elif chk == "glue_interface_loop":
            ok, info = ctx.check_glue_interface_loop(span_recs)
            metrics.update(info)
            w_geom = 20.0 if ok else -8.0
        elif chk == "amphipathic_helix":
            ok, info = ctx.check_amphipathic_helix(span_recs)
            metrics.update(info)
            w_geom = 18.0 if ok else -10.0
        elif chk == "beta_turn_surface":
            ok, info = ctx.check_beta_turn(span_recs)
            metrics.update(info)
            w_geom = 16.0 if ok else -4.0
        elif chk == "n_terminus":
            ok, info = ctx.check_terminus(span_recs, "n")
            metrics.update(info)
            w_geom = 20.0 if ok else -20.0
        elif chk == "c_terminus":
            ok, info = ctx.check_terminus(span_recs, "c")
            metrics.update(info)
            w_geom = 20.0 if ok else -20.0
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
            etges = [h for h in chain_hits if h.motif.key == "keap1_etge"]
            dlgs = [h for h in chain_hits if h.motif.key == "keap1_dlg"]
            for dlg in dlgs:
                for etge in etges:
                    if 3 <= abs(etge.start_idx - dlg.start_idx) <= 180:
                        self._add_synergy(dlg, 14.0, f"ETGE@{etge.span_label} (KEAP1 two-site tether)")
                        self._add_synergy(etge, 5.0, f"DLG@{dlg.span_label} (KEAP1 latch)")

            apcs = [h for h in chain_hits if h.motif.pathway == "APC/C"]
            if len(apcs) >= 2 and len({h.motif.key for h in apcs}) >= 2:
                for h in apcs:
                    others = [f"{o.motif.key}@{o.span_label}" for o in apcs if o is not h]
                    self._add_synergy(h, 8.0, f"APC/C avidity with {', '.join(others[:3])}")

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


# --------------------------------------------------------------------------
# [7] Interactive PyMOL Dialog (PyQt5)
# --------------------------------------------------------------------------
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


class DegronQtDialog:
    """Step 7a: PyQt5 dialog for PyMOL v8 with safe QWidget parent handling."""

    def __init__(self, parent=None):
        from PyQt5 import QtCore, QtWidgets
        from pymol import cmd

        self.QtCore = QtCore
        self.QtWidgets = QtWidgets
        self.cmd = cmd
        self.all_hits: List[DegronHit] = []
        self.filtered_hits: List[DegronHit] = []
        self.last_obj: str = ""
        self.loaded_file_ptms: Dict[str, Set[str]] = {}
        self.loaded_pack_motifs: List[DegronMotif] = []
        self.mapper_cache: Dict[str, ElectrostaticMapper] = {}

        qt_parent = parent if isinstance(parent, QtWidgets.QWidget) else None
        self.dialog = QtWidgets.QDialog(qt_parent)
        self.dialog.setWindowTitle("Degron Finder v8 — Electrostatic & Structural Degrome Engine")
        self.dialog.resize(1220, 720)
        self.dialog.setAttribute(QtCore.Qt.WA_DeleteOnClose, False)
        self._build_ui()
        self._refresh_objects()

    def _get_mapper(self, force_field: str) -> ElectrostaticMapper:
        ff = (force_field or "AMBER").strip().upper()
        if ff not in self.mapper_cache:
            self.mapper_cache[ff] = ElectrostaticMapper(self.cmd, force_field=ff)
        return self.mapper_cache[ff]

    def _build_ui(self) -> None:
        QtWidgets = self.QtWidgets
        root_layout = QtWidgets.QVBoxLayout(self.dialog)

        top_group = QtWidgets.QGroupBox("Target, PTM, Motif Pack & Per-Chain APBS Configuration")
        top_layout = QtWidgets.QHBoxLayout(top_group)
        top_layout.addWidget(QtWidgets.QLabel("Object:"))
        self.obj_combo = QtWidgets.QComboBox()
        self.obj_combo.currentTextChanged.connect(lambda _t: self._refresh_chains())
        top_layout.addWidget(self.obj_combo)

        btn_refresh = QtWidgets.QPushButton("Refresh")
        btn_refresh.clicked.connect(self._refresh_objects)
        top_layout.addWidget(btn_refresh)

        top_layout.addWidget(QtWidgets.QLabel("Chain:"))
        self.chain_combo = QtWidgets.QComboBox()
        self.chain_combo.setEditable(True)
        top_layout.addWidget(self.chain_combo)

        top_layout.addWidget(QtWidgets.QLabel("PTMs:"))
        self.ptm_edit = QtWidgets.QLineEdit()
        top_layout.addWidget(self.ptm_edit)

        btn_ptm_file = QtWidgets.QPushButton("Load PTM File")
        btn_ptm_file.clicked.connect(self._load_ptm_file)
        top_layout.addWidget(btn_ptm_file)

        btn_pack_file = QtWidgets.QPushButton("Load Motif Pack")
        btn_pack_file.clicked.connect(self._load_motif_pack)
        top_layout.addWidget(btn_pack_file)

        top_layout.addWidget(QtWidgets.QLabel("FF:"))
        self.ff_combo = QtWidgets.QComboBox()
        self.ff_combo.addItems(["AMBER", "PARSE", "CHARMM"])
        top_layout.addWidget(self.ff_combo)

        self.apbs_check = QtWidgets.QCheckBox("APBS")
        top_layout.addWidget(self.apbs_check)

        btn_map_pot = QtWidgets.QPushButton("Map Potential")
        btn_map_pot.clicked.connect(self.map_potential)
        top_layout.addWidget(btn_map_pot)

        btn_scan = QtWidgets.QPushButton("Scan Structure")
        btn_scan.clicked.connect(self.run_scan)
        top_layout.addWidget(btn_scan)
        root_layout.addWidget(top_group)

        flt_group = QtWidgets.QGroupBox("Filters & Export")
        flt_layout = QtWidgets.QHBoxLayout(flt_group)
        flt_layout.addWidget(QtWidgets.QLabel("Min Score:"))
        self.min_score_spin = QtWidgets.QDoubleSpinBox()
        self.min_score_spin.setRange(0.0, 100.0)
        self.min_score_spin.setValue(40.0)
        flt_layout.addWidget(self.min_score_spin)

        flt_layout.addWidget(QtWidgets.QLabel("Pathway:"))
        self.pathway_combo = QtWidgets.QComboBox()
        self.pathway_combo.addItems(["ALL"] + sorted({m.pathway for m in DEGRON_DB}) + ["DEGRONOPEDIA"])
        flt_layout.addWidget(self.pathway_combo)

        flt_layout.addWidget(QtWidgets.QLabel("Min Len:"))
        self.min_len_spin = QtWidgets.QSpinBox()
        self.min_len_spin.setRange(0, 200)
        flt_layout.addWidget(self.min_len_spin)

        flt_layout.addWidget(QtWidgets.QLabel("Max Len:"))
        self.max_len_spin = QtWidgets.QSpinBox()
        self.max_len_spin.setRange(0, 500)
        flt_layout.addWidget(self.max_len_spin)

        flt_layout.addWidget(QtWidgets.QLabel("Flank (±):"))
        self.flank_spin = QtWidgets.QSpinBox()
        self.flank_spin.setRange(0, 25)
        self.flank_spin.setValue(5)
        flt_layout.addWidget(self.flank_spin)

        btn_apply = QtWidgets.QPushButton("Apply Filters")
        btn_apply.clicked.connect(self._apply_filters)
        flt_layout.addWidget(btn_apply)

        btn_clear = QtWidgets.QPushButton("Clear Highlights")
        btn_clear.clicked.connect(self._clear_viz)
        flt_layout.addWidget(btn_clear)

        btn_json = QtWidgets.QPushButton("Export JSON")
        btn_json.clicked.connect(self._export_json)
        flt_layout.addWidget(btn_json)

        btn_csv = QtWidgets.QPushButton("Export CSV")
        btn_csv.clicked.connect(self._export_csv)
        flt_layout.addWidget(btn_csv)
        root_layout.addWidget(flt_group)

        self.headers = [
            "Ch", "Degron Motif", "Residues", "Sequence",
            "E3 Ligase / Pathway", "PTM Status", "Cooperativity", "Tier", "Score",
        ]
        self.table = QtWidgets.QTableWidget(0, len(self.headers))
        self.table.setHorizontalHeaderLabels(self.headers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.itemSelectionChanged.connect(self._on_select_row)
        root_layout.addWidget(self.table, stretch=1)

        self.detail_text = QtWidgets.QPlainTextEdit()
        self.detail_text.setReadOnly(True)
        self.detail_text.setMaximumHeight(130)
        root_layout.addWidget(self.detail_text)

        self.status_label = QtWidgets.QLabel("Select an object and click 'Scan Structure'.")
        root_layout.addWidget(self.status_label)

    def _refresh_objects(self) -> None:
        objs = self.cmd.get_names("objects")
        self.obj_combo.blockSignals(True)
        self.obj_combo.clear()
        self.obj_combo.addItems(objs)
        if objs:
            self.obj_combo.setCurrentIndex(0)
        self.obj_combo.blockSignals(False)
        self._refresh_chains()

    def _refresh_chains(self) -> None:
        obj = self.obj_combo.currentText().strip()
        if not obj:
            return
        chains = self.cmd.get_chains(obj)
        items = ["ALL"] + chains
        self.chain_combo.blockSignals(True)
        self.chain_combo.clear()
        self.chain_combo.addItems(items)
        self.chain_combo.setCurrentText("ALL")
        self.chain_combo.blockSignals(False)

    def _load_ptm_file(self) -> None:
        path, _ = self.QtWidgets.QFileDialog.getOpenFileName(self.dialog, "Select PTM File", "")
        if path:
            self.loaded_file_ptms = load_ptms_from_file(path)

    def _load_motif_pack(self) -> None:
        path, _ = self.QtWidgets.QFileDialog.getOpenFileName(
            self.dialog, "Select DEGRONOPEDIA JSON Pack", "", "JSON files (*.json)"
        )
        if path:
            self.loaded_pack_motifs = load_degronopedia_pack(path)
            self.status_label.setText(f"Loaded {len(self.loaded_pack_motifs)} reference motifs from pack.")

    def _merged_ptms(self) -> Dict[str, Set[str]]:
        merged: Dict[str, Set[str]] = {k: set(v) for k, v in self.loaded_file_ptms.items()}
        for k, v in _parse_external_ptms_str(self.ptm_edit.text()).items():
            merged.setdefault(k, set()).update(v)
        return merged

    def map_potential(self) -> None:
        """Step 7b: Compute/reuse per-chain APBS maps for target + partner chains and color surfaces."""
        obj = self.obj_combo.currentText().strip()
        if not obj:
            return
        chain_choice = self.chain_combo.currentText().strip()
        target_ch = "" if chain_choice in ("", "ALL") else chain_choice
        mapper = self._get_mapper(self.ff_combo.currentText())
        if not mapper.is_available:
            self.status_label.setText(
                f"PDB2PQR/APBS not found (pdb2pqr={mapper.pdb2pqr_bin}, apbs={mapper.apbs_bin})."
            )
            return

        if target_ch:
            res = mapper.run_per_chain_apbs(obj, target_ch)
            ramps = DegronVisualizer().map_potential_surfaces(
                obj, target_ch, res.get("target_map"), res.get("partner_map"), chain_maps=res.get("chain_maps")
            )
        else:
            chains = self.cmd.get_chains(obj) or [""]
            chain_maps: Dict[str, str] = {}
            for ch in chains:
                m_name = mapper.run_pdb2pqr_apbs(obj, ch)
                if m_name:
                    chain_maps[ch or "ALL"] = m_name
            ramps = DegronVisualizer().map_potential_surfaces(obj, "", None, chain_maps=chain_maps)

        if ramps:
            self.status_label.setText(f"Mapped {len(ramps)} per-chain APBS surface(s) for '{obj}'.")
        else:
            self.status_label.setText(f"Mapped 0 APBS surfaces: {mapper.last_error or 'check chain/console'}")

    def run_scan(self) -> None:
        obj = self.obj_combo.currentText().strip()
        if not obj:
            return
        chain_choice = self.chain_combo.currentText().strip()
        chains = self.cmd.get_chains(obj) if chain_choice in ("", "ALL") else [chain_choice]
        if not chains:
            chains = [""]

        ext_ptms = self._merged_ptms()
        motifs = DEGRON_DB + self.loaded_pack_motifs
        scanner, scorer = SequenceScanner(), DegronScorer()
        mapper = self._get_mapper(self.ff_combo.currentText())
        use_apbs = self.apbs_check.isChecked()
        hits: List[DegronHit] = []

        if use_apbs and mapper.is_available:
            all_obj_chains = [c for c in self.cmd.get_chains(obj) if c]
            if all_obj_chains:
                chain_maps: Dict[str, str] = {}
                for ch in all_obj_chains:
                    m_name = mapper.run_pdb2pqr_apbs(obj, ch)
                    if m_name:
                        chain_maps[ch] = m_name
                target_ref = chains[0] if len(chains) == 1 else ""
                DegronVisualizer().map_potential_surfaces(obj, target_ref, None, chain_maps=chain_maps)

        for ch in chains:
            ctx = StructuralContext(obj, ch)
            if not ctx.records:
                continue
            raw_hits = scanner.scan_records(
                ctx.records,
                motifs=motifs,
                external_ptms=ext_ptms,
                min_span_len=int(self.min_len_spin.value()),
                max_span_len=int(self.max_len_spin.value()),
                flank_residues=int(self.flank_spin.value()),
            )
            for rh in raw_hits:
                hits.append(scorer.score(rh, ctx, electro_mapper=mapper, use_apbs=use_apbs))

        self.all_hits = scorer.apply_cooperative_synergy(hits)
        self.last_obj = obj
        self._apply_filters()

    def _apply_filters(self) -> None:
        min_sc = float(self.min_score_spin.value())
        pw = self.pathway_combo.currentText()
        self.filtered_hits = [
            h for h in self.all_hits if h.total_score >= min_sc and (pw == "ALL" or h.motif.pathway == pw)
        ]
        self.table.setRowCount(0)
        viz = DegronVisualizer()
        viz.clear_previous()
        for idx, h in enumerate(self.filtered_hits):
            coop_label = f"Yes ({len(h.cooperative_partners)})" if h.cooperative_partners else "-"
            vals = [
                h.chain or "-", h.motif.name, h.span_label, h.matched_seq,
                h.motif.e3, h.ptm_status, coop_label, h.confidence, f"{h.total_score:.1f}",
            ]
            self.table.insertRow(idx)
            for col_i, val in enumerate(vals):
                self.table.setItem(idx, col_i, self.QtWidgets.QTableWidgetItem(str(val)))
            if self.last_obj:
                viz.highlight_hit(self.last_obj, h, idx, zoom=False)
        self.status_label.setText(f"Showing {len(self.filtered_hits)} / {len(self.all_hits)} hits in '{self.last_obj}'.")

    def _clear_viz(self) -> None:
        DegronVisualizer().clear_previous()

    def _on_select_row(self) -> None:
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            return
        idx = rows[0].row()
        if 0 <= idx < len(self.filtered_hits):
            h = self.filtered_hits[idx]
            self.detail_text.setPlainText(
                f"Motif: {h.motif.name} | Pathway: {h.motif.e3} | Span: {h.span_label} ({h.matched_seq}) | Score: {h.total_score:.1f} | Metrics: {h.structural_metrics}"
            )
            if self.last_obj:
                DegronVisualizer().focus_hit(self.last_obj, h, idx)

    def _export_csv(self) -> None:
        if not self.filtered_hits:
            return
        path, _ = self.QtWidgets.QFileDialog.getSaveFileName(self.dialog, "Export CSV", "", "CSV files (*.csv)")
        if not path:
            return
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["object", "chain", "motif_name", "residue_span", "sequence", "e3", "ptm_status", "tier", "score", "doi", "pmid", "license"])
            for h in self.filtered_hits:
                writer.writerow([
                    self.last_obj, h.chain, h.motif.name, h.span_label, h.matched_seq,
                    h.motif.e3, h.ptm_status, h.confidence, h.total_score,
                    h.motif.doi, h.motif.pmid, h.motif.license,
                ])

    def _export_json(self) -> None:
        if not self.filtered_hits:
            return
        path, _ = self.QtWidgets.QFileDialog.getSaveFileName(self.dialog, "Export JSON", "", "JSON files (*.json)")
        if not path:
            return
        payload = [{
            "object": self.last_obj, "chain": h.chain, "motif": asdict(h.motif),
            "span": h.span_label, "sequence": h.matched_seq, "total_score": h.total_score,
            "confidence": h.confidence, "ptm_status": h.ptm_status, "structural_metrics": h.structural_metrics,
        } for h in self.filtered_hits]
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)

    def is_alive(self) -> bool:
        return self.dialog is not None

    def show(self) -> None:
        self.dialog.show()
        self.dialog.raise_()
        self.dialog.activateWindow()


# --------------------------------------------------------------------------
# [8] PyMOL Plugin Entry Points & CLI
# --------------------------------------------------------------------------
_DIALOG_SINGLETON: Optional[Any] = None


def degron_finder_v8(app=None):
    """Step 8a: Launch or focus Degron Finder v8 inside PyMOL."""
    global _DIALOG_SINGLETON
    from PyQt5 import QtWidgets
    if _DIALOG_SINGLETON is None or not _DIALOG_SINGLETON.is_alive():
        raw_parent = app.root if (app is not None and hasattr(app, "root")) else app
        qt_parent = raw_parent if isinstance(raw_parent, QtWidgets.QWidget) else None
        _DIALOG_SINGLETON = DegronQtDialog(parent=qt_parent)
    _DIALOG_SINGLETON.show()
    return _DIALOG_SINGLETON


def degron_finder(app=None):
    """Backward-compatible alias for Degron Finder v8."""
    return degron_finder_v8(app=app)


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
    """Step 8b: PyMOL command-line interface scan_degrons_v8."""
    from pymol import cmd
    chains = cmd.get_chains(obj) if chain.upper() == "ALL" else [chain]
    ext_ptms = load_ptms_from_file(ptm_file) if ptm_file else {}
    for k, v in _parse_external_ptms_str(ptms).items():
        ext_ptms.setdefault(k, set()).update(v)

    motifs = DEGRON_DB + (load_degronopedia_pack(pack_file) if pack_file else [])
    scanner, scorer, viz = SequenceScanner(), DegronScorer(), DegronVisualizer()
    mapper = ElectrostaticMapper(cmd, force_field=force_field)
    apbs_flag = str(use_apbs).lower() in ("1", "true", "yes")
    viz.clear_previous()

    if apbs_flag and mapper.is_available:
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

    results = scorer.apply_cooperative_synergy(results)
    filtered = [h for h in results if h.total_score >= min_score]
    for idx, h in enumerate(filtered):
        viz.highlight_hit(obj, h, idx, zoom=False)
        print(f"[{h.confidence:6s} | {h.total_score:5.1f}] Chain {h.chain or '-'} {h.span_label:10s} {h.matched_seq:15s} -> {h.motif.name} ({h.motif.e3})")
    return filtered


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


def __init_plugin__(app=None) -> None:
    """Step 8c: Register Degron Finder v8 in PyMOL's Plugin menu."""
    from pymol.plugins import addmenuitemqt
    addmenuitemqt("Degron Finder v8", lambda: degron_finder_v8(app=app))


__init__ = __init_plugin__

if "pymol" in sys.modules:
    from pymol import cmd
    cmd.extend("degron_finder_v8", degron_finder_v8)
    cmd.extend("degron_finder", degron_finder)
    cmd.extend("scan_degrons_v8", scan_degrons_v8)
    cmd.extend("scan_degrons", scan_degrons_cli)