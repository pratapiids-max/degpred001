"""Curated degron knowledge base and DEGRONOPEDIA reference-pack loader (pure data + I/O)."""
from __future__ import annotations

import json
import re
from typing import List

from .models import DegronMotif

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
        synergy_with=("keap1_etge",),
        synergy_bonus_self=14.0,
        synergy_bonus_partner=5.0,
        synergy_label="KEAP1 two-site tether",
        synergy_label_partner="KEAP1 latch",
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

PATHWAY_SYNERGY = {
    "APC/C": {"min_hits": 2, "min_distinct_keys": 2, "bonus": 8.0, "label": "APC/C avidity"},
}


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
