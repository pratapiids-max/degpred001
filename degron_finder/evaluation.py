"""Ranking metrics in pure Python (no external dependencies).

All metrics take paired lists of (score, label) or separate positive/negative
score lists. Ties are handled with mid-ranks for ROC-AUC and with the
step-wise average-precision convention for PR-AUC.
"""
from __future__ import annotations

from typing import Dict, Iterable, List, Sequence, Tuple


def _midranks(values: Sequence[float]) -> List[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def roc_auc(pos_scores: Sequence[float], neg_scores: Sequence[float]) -> float:
    """Mann-Whitney U based AUC of ROC; 0.5 == random, 1.0 == perfect."""
    if not pos_scores or not neg_scores:
        raise ValueError("roc_auc requires at least one positive and one negative score")
    all_scores = list(pos_scores) + list(neg_scores)
    ranks = _midranks(all_scores)
    r_pos = sum(ranks[: len(pos_scores)])
    n_pos, n_neg = len(pos_scores), len(neg_scores)
    u = r_pos - n_pos * (n_pos + 1) / 2.0
    return u / (n_pos * n_neg)


def average_precision(pos_scores: Sequence[float], neg_scores: Sequence[float]) -> float:
    """Step-wise average precision (area under the precision-recall curve)."""
    if not pos_scores or not neg_scores:
        raise ValueError("average_precision requires at least one positive and one negative score")
    scored = [(s, 1) for s in pos_scores] + [(s, 0) for s in neg_scores]
    scored.sort(key=lambda t: t[0], reverse=True)
    tp = fp = 0
    ap = 0.0
    prev_recall = 0.0
    n_pos = len(pos_scores)
    for _, label in scored:
        if label:
            tp += 1
        else:
            fp += 1
        recall = tp / n_pos
        precision = tp / (tp + fp)
        ap += precision * (recall - prev_recall)
        prev_recall = recall
    return ap


def precision_at_k(items: Sequence[Tuple[float, int]], k: int) -> float:
    """Precision among the k highest-scored items; items are (score, label)."""
    if k <= 0:
        raise ValueError("k must be positive")
    top = sorted(items, key=lambda t: t[0], reverse=True)[:k]
    if not top:
        return 0.0
    return sum(label for _, label in top) / len(top)


def group_report(
    rows: Iterable[Tuple[str, float, int]],
) -> Dict[str, Dict[str, float]]:
    """Per-group AUCs. rows yield (group, score, label)."""
    by_group: Dict[str, List[Tuple[float, int]]] = {}
    for group, score, label in rows:
        by_group.setdefault(group, []).append((score, label))
    out: Dict[str, Dict[str, float]] = {}
    for group, items in by_group.items():
        pos = [s for s, y in items if y == 1]
        neg = [s for s, y in items if y == 0]
        entry: Dict[str, float] = {
            "n_pos": float(len(pos)),
            "n_neg": float(len(neg)),
        }
        if pos and neg:
            entry["roc_auc"] = roc_auc(pos, neg)
            entry["pr_auc"] = average_precision(pos, neg)
        out[group] = entry
    return out
