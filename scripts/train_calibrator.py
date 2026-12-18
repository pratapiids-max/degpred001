#!/usr/bin/env python
"""Train and evaluate the degron calibrator from a labeled window dataset.

Usage:
    python scripts/train_calibrator.py [windows.json] [model_out.json]

Reports in-sample and leave-one-pathway-out ROC/PR AUCs, then writes the
model JSON for use with CalibratedScorer / run_scan(calibrator_path=...).
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from degron_finder.calibration import LogisticModel, build_training_rows, leave_one_pathway_out
from degron_finder.evaluation import average_precision, roc_auc


def main() -> None:
    windows_path = sys.argv[1] if len(sys.argv) > 1 else "data/benchmark/seed_degrons.json"
    model_path = sys.argv[2] if len(sys.argv) > 2 else "data/calibrator_v1.json"

    windows = json.loads(Path(windows_path).read_text(encoding="utf-8"))
    rows = build_training_rows(windows)
    pos = sum(r["label"] for r in rows)
    neg = len(rows) - pos
    print(f"rows: {len(rows)} (positives {pos}, cross-pathway negatives {neg})")

    model = LogisticModel.train([(r["features"], r["label"]) for r in rows])
    in_pos = [model.predict_proba(r["features"]) for r in rows if r["label"]]
    in_neg = [model.predict_proba(r["features"]) for r in rows if not r["label"]]
    print(f"in-sample  ROC-AUC {roc_auc(in_pos, in_neg):.3f} | PR-AUC {average_precision(in_pos, in_neg):.3f}")

    loo = leave_one_pathway_out(rows)
    print("leave-one-pathway-out:")
    for pathway, metrics in sorted(loo.items()):
        if metrics.get("skipped"):
            print(f"  {pathway:24s} skipped (no cross-negatives)")
        else:
            print(
                f"  {pathway:24s} ROC-AUC {metrics['roc_auc']:.3f} | "
                f"PR-AUC {metrics['pr_auc']:.3f} | n={int(metrics['n_pos'])}+{int(metrics['n_neg'])}"
            )
    scored = [m for m in loo.values() if "roc_auc" in m]
    if scored:
        mean_roc = sum(m["roc_auc"] for m in scored) / len(scored)
        mean_pr = sum(m["pr_auc"] for m in scored) / len(scored)
        print(f"  mean LOO ROC-AUC {mean_roc:.3f} | PR-AUC {mean_pr:.3f} over {len(scored)} pathways")

    payload = model.to_dict()
    payload["trained_on"] = windows_path
    payload["n_rows"] = len(rows)
    payload["n_positives"] = pos
    payload["loo_mean_roc_auc"] = (sum(m["roc_auc"] for m in scored) / len(scored)) if scored else None
    payload["loo_mean_pr_auc"] = (sum(m["pr_auc"] for m in scored) / len(scored)) if scored else None
    out = Path(model_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"model -> {out}")


if __name__ == "__main__":
    main()
