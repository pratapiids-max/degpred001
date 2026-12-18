"""Benchmark table construction, feature extraction, and score calibration.

The calibrator learns, from labeled (sequence window, motif hit) pairs, a
logistic model over structural/sequence features and maps hits to a calibrated
probability of being a true E3-binding degron. Pure Python; no external
dependencies.

Training data schema (JSON list of windows):

    [{"key": "ikba_btrcp", "motif_key": "phos_btrcp", "pathway": "CRL1-SCF",
      "window": "<peptide>", "ptm_tags": {"PHOSPHO": ["3"]}}, ...]

The label for a (window, hit) pair is `hit.motif.pathway == window["pathway"]`,
i.e. the model learns to identify which E3 pathway a candidate match truly
belongs to. The committed seed dataset is synthetic (consensus-derived, see
scripts/make_seed_benchmark.py); swap in curated E3<->substrate exports
(UbiBrowser, E3Atlas, BioGRID) in the same schema to train on real data.
"""
from __future__ import annotations

import json
import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .evaluation import average_precision, roc_auc
from .knowledge_base import DEGRON_DB
from .models import DegronHit, DegronMotif, ResidueRecord
from .scanning import SequenceScanner

AA3_TO_1_MIN = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL", "U": "SEC", "O": "PYL", "X": "GLY",
}


def records_from_window(window: str, ptm_tags: Optional[Dict[str, set]] = None) -> List[ResidueRecord]:
    """Build unit-spaced ResidueRecords for a peptide window (resi = 1..n)."""
    ptm_tags = ptm_tags or {}
    recs = []
    for i, aa in enumerate(window):
        resi = str(i + 1)
        ptm = next((tag for tag, resis in ptm_tags.items() if resi in resis), None)
        recs.append(ResidueRecord(
            seq_idx=i, chain="A", resi=resi, resseq=i + 1, icode="",
            resn=AA3_TO_1_MIN.get(aa, "GLY"), aa=aa, ptm=ptm, b_factor=30.0,
            ca_coord=(float(i), 0.0, 0.0), sc_coord=(float(i), 1.0, 0.0),
        ))
    return recs


FEATURE_NAMES = [
    "motif_base_weight",
    "required_ptm_satisfied",
    "unrequired_ptm_present",
    "phosphomimetic",
    "pattern_wildcards",
    "pattern_literal_len",
    "span_len",
    "lysine_in_span",
    "lysine_within_5",
    "motif_is_canonical",
    "motif_needs_lysine",
    "motif_prefers_disorder",
    "terminal_distance",
]


class FeatureExtractor:
    """Numeric features for a (raw scan hit, residue records) pair."""

    def extract(self, raw_hit: Dict[str, Any], records: List[ResidueRecord]) -> Dict[str, float]:
        m: DegronMotif = raw_hit["motif"]
        span: List[ResidueRecord] = raw_hit["residues"]
        detected = raw_hit.get("detected_ptms") or set()
        pattern = m.pattern

        lys_in_span = int(any(r.aa == "K" for r in span))
        s_idx, e_idx = raw_hit["start_idx"], raw_hit["end_idx"]
        lo, hi = max(0, s_idx - 5), min(len(records), e_idx + 6)
        lys_near = int(any(r.aa == "K" for r in records[lo:hi]))
        if m.location.lower().startswith("n"):
            terminal_distance = float(s_idx)
        elif m.location.lower().startswith("c"):
            terminal_distance = float(len(records) - 1 - e_idx)
        else:
            terminal_distance = 0.0

        required_ok = 0.0
        unrequired = 0.0
        if m.requires_ptm:
            required_ok = 1.0 if m.requires_ptm in detected else 0.0
        elif detected:
            unrequired = 1.0

        return {
            "motif_base_weight": float(m.base_weight),
            "required_ptm_satisfied": required_ok,
            "unrequired_ptm_present": unrequired,
            "phosphomimetic": 1.0 if raw_hit.get("has_phosphomimetic") else 0.0,
            "pattern_wildcards": float(len(re.findall(r"\.|\[|\{", pattern))),
            "pattern_literal_len": float(len(re.sub(r"[.\[\]{}^$]", "", pattern))),
            "span_len": float(len(span)),
            "lysine_in_span": float(lys_in_span),
            "lysine_within_5": float(lys_near),
            "motif_is_canonical": 1.0 if m.category == "canonical" else 0.0,
            "motif_needs_lysine": 1.0 if m.needs_lysine else 0.0,
            "motif_prefers_disorder": 1.0 if m.prefers_disorder else 0.0,
            "terminal_distance": terminal_distance,
        }


def _sigmoid(z: float) -> float:
    if z >= 0:
        return 1.0 / (1.0 + math.exp(-z))
    e = math.exp(z)
    return e / (1.0 + e)


class LogisticModel:
    """L2-regularized logistic regression trained with batch gradient descent."""

    def __init__(
        self,
        feature_names: List[str],
        weights: Dict[str, float],
        mean: Dict[str, float],
        std: Dict[str, float],
        intercept: float,
    ):
        self.feature_names = feature_names
        self.weights = weights
        self.mean = mean
        self.std = std
        self.intercept = intercept

    @classmethod
    def train(
        cls,
        rows: Sequence[Tuple[Dict[str, float], int]],
        feature_names: Optional[List[str]] = None,
        l2: float = 1e-3,
        epochs: int = 800,
        lr: float = 0.5,
    ) -> "LogisticModel":
        names = feature_names or FEATURE_NAMES
        if not rows:
            raise ValueError("no training rows")
        mean = {n: sum(r[0].get(n, 0.0) for r in rows) / len(rows) for n in names}
        std = {}
        for n in names:
            var = sum((r[0].get(n, 0.0) - mean[n]) ** 2 for r in rows) / len(rows)
            std[n] = math.sqrt(var) or 1.0

        def z(row: Dict[str, float]) -> List[float]:
            return [(row.get(n, 0.0) - mean[n]) / std[n] for n in names]

        weights = {n: 0.0 for n in names}
        intercept = 0.0
        for _ in range(epochs):
            grad = {n: 0.0 for n in names}
            g_int = 0.0
            for row, label in rows:
                p = _sigmoid(intercept + sum(weights[n] * v for n, v in zip(names, z(row))))
                err = p - label
                for n, v in zip(names, z(row)):
                    grad[n] += err * v
                g_int += err
            for n in names:
                weights[n] -= lr * (grad[n] / len(rows) + l2 * weights[n])
            intercept -= lr * g_int / len(rows)
        return cls(names, weights, mean, std, intercept)

    def predict_proba(self, features: Dict[str, float]) -> float:
        z = self.intercept + sum(
            self.weights[n] * ((features.get(n, 0.0) - self.mean[n]) / self.std[n])
            for n in self.feature_names
        )
        return _sigmoid(z)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "feature_names": self.feature_names,
            "weights": self.weights,
            "mean": self.mean,
            "std": self.std,
            "intercept": self.intercept,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "LogisticModel":
        return cls(
            data["feature_names"], data["weights"], data["mean"], data["std"], data["intercept"]
        )

    @classmethod
    def load(cls, path: str) -> "LogisticModel":
        with open(path, "r", encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))


def build_training_rows(
    windows: Sequence[Dict[str, Any]],
    motifs: Optional[List[DegronMotif]] = None,
) -> List[Dict[str, Any]]:
    """Scan every window with all motifs and emit labeled (features, label) pairs.

    Label 1 = the hit's motif belongs to the window's annotated pathway;
    label 0 = the window happens to match a motif from a different pathway
    (a hard cross-pathway negative).
    """
    motifs = motifs or DEGRON_DB
    scanner = SequenceScanner()
    extractor = FeatureExtractor()
    rows: List[Dict[str, Any]] = []
    for w in windows:
        records = records_from_window(w["window"], {k: set(v) for k, v in w.get("ptm_tags", {}).items()})
        hits = scanner.scan_records(records, motifs=motifs)
        for hit in hits:
            label = int(hit["motif"].pathway == w["pathway"])
            rows.append({
                "window_key": w["key"],
                "motif_key": hit["motif"].key,
                "pathway": hit["motif"].pathway,
                "labeled_pathway": w["pathway"],
                "label": label,
                "features": extractor.extract(hit, records),
            })
    return rows


def leave_one_pathway_out(rows: List[Dict[str, Any]]) -> Dict[str, Dict[str, float]]:
    """Train on all pathways except one, evaluate ranking on the held-out one."""
    pathways = sorted({r["labeled_pathway"] for r in rows})
    report: Dict[str, Dict[str, float]] = {}
    for held in pathways:
        train = [r for r in rows if r["labeled_pathway"] != held]
        test = [r for r in rows if r["labeled_pathway"] == held]
        if (
            not any(r["label"] for r in test)
            or not any(not r["label"] for r in test)
            or not any(r["label"] for r in train)
            or not any(not r["label"] for r in train)
        ):
            report[held] = {"skipped": 1.0}
            continue
        model = LogisticModel.train([(r["features"], r["label"]) for r in train])
        pos = [model.predict_proba(r["features"]) for r in test if r["label"]]
        neg = [model.predict_proba(r["features"]) for r in test if not r["label"]]
        report[held] = {
            "roc_auc": roc_auc(pos, neg),
            "pr_auc": average_precision(pos, neg),
            "n_pos": float(len(pos)),
            "n_neg": float(len(neg)),
        }
    return report


class CalibratedScorer:
    """Annotates DegronHit objects with a calibrated P(true degron)."""

    def __init__(self, model: LogisticModel):
        self.model = model
        self.extractor = FeatureExtractor()

    def annotate(self, hit: DegronHit, raw_hit: Dict[str, Any], records: List[ResidueRecord]) -> DegronHit:
        hit.calibrated_probability = round(self.model.predict_proba(self.extractor.extract(raw_hit, records)), 4)
        return hit
