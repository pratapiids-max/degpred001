"""Shared helpers for building synthetic ResidueRecord sequences in tests (no PyMOL)."""
from __future__ import annotations

from typing import List, Optional, Tuple

from degron_finder.models import ResidueRecord


def make_records(
    seq: str,
    chain: str = "A",
    start_resseq: int = 1,
    ptms: Optional[dict] = None,
) -> List[ResidueRecord]:
    """Build one ResidueRecord per amino acid, spaced as a continuous chain."""
    ptms = ptms or {}
    return [
        ResidueRecord(
            seq_idx=i,
            chain=chain,
            resi=str(start_resseq + i),
            resseq=start_resseq + i,
            icode="",
            resn={"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
                  "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
                  "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
                  "W": "TRP", "Y": "TYR"}.get(aa, "GLY"),
            aa=aa,
            ptm=ptms.get(i),
            b_factor=30.0,
            ca_coord=(float(i), 0.0, 0.0),
            sc_coord=(float(i), 1.0, 0.0),
        )
        for i, aa in enumerate(seq)
    ]


class FakeStructuralContext:
    """Duck-typed stand-in for StructuralContext covering every method DegronScorer calls."""

    def __init__(self, obj: str = "TEST", chain: str = "A"):
        self.obj = obj
        self.chain = chain

    def check_beta_hairpin_gloop(self, span_recs):
        return False, {}

    def check_zf_gloop(self, span_recs):
        return False, {}

    def check_glue_interface_loop(self, span_recs):
        return False, {}

    def check_amphipathic_helix(self, span_recs):
        return False, {}

    def check_beta_turn(self, span_recs):
        return False, {}

    def check_terminus(self, span_recs, which):
        return True, {"terminus": which}

    def check_terminus_n(self, span_recs):
        return self.check_terminus(span_recs, "n")

    def check_terminus_c(self, span_recs):
        return self.check_terminus(span_recs, "c")

    def span_sasa(self, span_recs):
        return 0.6

    def span_disorder_score(self, span_recs) -> Tuple[float, str]:
        return 0.7, "flexible"

    def find_nearby_partner_coords_by_chain(self, span_recs, cutoff=12.0):
        return {}

    def check_complex_interface(self, span_recs):
        return {}

    def find_ubiquitination_lysines(self, span_recs):
        return [r.resi for r in span_recs if r.aa == "K"]
