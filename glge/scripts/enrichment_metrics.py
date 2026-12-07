#!/usr/bin/env python3
"""Enrichment metrics for the GlgE VS benchmark (EF, ROC-AUC hooks)."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def enrichment_factor(labels: np.ndarray, scores: np.ndarray, fraction: float = 0.01) -> float:
    """EF at top `fraction` of ranked library. Higher score = better (e.g. -vina)."""
    n = len(labels)
    if n == 0:
        return float("nan")
    order = np.argsort(-scores)
    n_top = max(1, int(np.ceil(n * fraction)))
    top = labels[order[:n_top]]
    n_act = labels.sum()
    if n_act == 0:
        return float("nan")
    return float((top.sum() / n_top) / (n_act / n))


def roc_auc(labels: np.ndarray, scores: np.ndarray) -> float:
    """Trapezoidal ROC-AUC; higher scores preferred."""
    labels = labels.astype(int)
    n_pos = int(labels.sum())
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(-scores)
    ranked = labels[order]
    tps = np.cumsum(ranked)
    fps = np.cumsum(1 - ranked)
    tpr = tps / n_pos
    fpr = fps / n_neg
    # prepend origin
    tpr = np.concatenate([[0.0], tpr])
    fpr = np.concatenate([[0.0], fpr])
    trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return float(trap(tpr, fpr))


def bedroc(labels: np.ndarray, scores: np.ndarray, alpha: float = 20.0) -> float:
    """Simplified BEDROC (Truchon & Bayly)."""
    n = len(labels)
    n_act = int(labels.sum())
    if n_act == 0 or n_act == n:
        return float("nan")
    order = np.argsort(-scores)
    ranks = np.where(labels[order] == 1)[0] + 1  # 1-based
    sum_exp = np.sum(np.exp(-alpha * ranks / n))
    # normalization
    ra = n_act / n
    bedroc_min = ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * ra))
    bedroc_max = (1 - np.exp(-alpha * ra)) / (ra * (1 - np.exp(-alpha)))
    # following common practical formula
    rie = (sum_exp / n_act) / ((1 - np.exp(-alpha)) / (alpha * (np.exp(alpha / n) - 1) / (np.exp(alpha) - 1) * n / n))
    # Fall back to RIE-like score clipped 0-1 for stub stability
    rie_simple = float(sum_exp / (n_act * (1 - np.exp(-alpha)) / (1 - np.exp(-alpha / n)) * np.exp(-alpha / n)))
    return max(0.0, min(1.0, rie_simple))


def metrics_from_rows(rows: list[dict], score_key: str = "score") -> dict:
    labels = np.array([int(r["label"]) for r in rows])
    scores = np.array([float(r[score_key]) for r in rows])
    return {
        "n": int(len(rows)),
        "n_actives": int(labels.sum()),
        "n_decoys": int((1 - labels).sum()),
        "EF_1pct": enrichment_factor(labels, scores, 0.01),
        "EF_5pct": enrichment_factor(labels, scores, 0.05),
        "EF_10pct": enrichment_factor(labels, scores, 0.10),
        "ROC_AUC": roc_auc(labels, scores),
        "BEDROC_alpha20_approx": bedroc(labels, scores, 20.0),
    }


def demo_random_baseline(n_act=4, n_dec=80, seed=0) -> dict:
    rng = np.random.default_rng(seed)
    labels = np.array([1] * n_act + [0] * n_dec)
    scores = rng.random(len(labels))
    return metrics_from_rows(
        [{"label": int(l), "score": float(s)} for l, s in zip(labels, scores)]
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores-tsv", type=Path, help="TSV with columns id,label,score")
    ap.add_argument("--score-key", default="score")
    ap.add_argument("--out-json", type=Path, default=ROOT / "results" / "enrichment_metrics.json")
    ap.add_argument("--demo", action="store_true", help="Write random-baseline demo metrics")
    args = ap.parse_args()

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    if args.demo or not args.scores_tsv:
        m = {"demo_random_baseline": demo_random_baseline(), "note": "Replace with real docking scores"}
        args.out_json.write_text(json.dumps(m, indent=2) + "\n")
        print(json.dumps(m, indent=2))
        return 0

    rows = list(csv.DictReader(args.scores_tsv.open(), delimiter="\t"))
    m = metrics_from_rows(rows, args.score_key)
    args.out_json.write_text(json.dumps(m, indent=2) + "\n")
    print(json.dumps(m, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
