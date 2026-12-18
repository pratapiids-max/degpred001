"""Core data models: residues, motifs, and scored hits (no external dependencies)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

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
    synergy_with: Tuple[str, ...] = ()
    synergy_distance: Tuple[float, float] = (3.0, 180.0)
    synergy_bonus_self: float = 0.0
    synergy_bonus_partner: float = 0.0
    synergy_label: str = ""
    synergy_label_partner: str = ""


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
    calibrated_probability: Optional[float] = None

    @property
    def span_label(self) -> str:
        if not self.residues:
            return "?"
        r0, r1 = self.residues[0].resi, self.residues[-1].resi
        return f"{r0}-{r1}" if r0 != r1 else f"{r0}"

    @property
    def start_resi(self) -> str:
        return self.residues[0].resi if self.residues else "0"
