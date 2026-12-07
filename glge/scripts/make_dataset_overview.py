#!/usr/bin/env python3
"""Simple v1 dataset overview figure (property scatter + counts)."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"


def main() -> int:
    act = json.loads((ROOT / "data/processed/ligands/actives_v1.json").read_text())
    dec = json.loads((ROOT / "data/processed/decoys/decoys_v1.json").read_text())["decoys"]
    FIG.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.6))
    ax = axes[0]
    ax.scatter([d["mw"] for d in dec], [d["logp"] for d in dec], s=18, c="#9ecae1", label=f"decoys n={len(dec)}")
    ax.scatter([a["mw"] for a in act], [a["logp"] for a in act], s=42, c="#d94801", label=f"actives n={len(act)}")
    for a in act:
        ax.annotate(a["id"], (a["mw"], a["logp"]), fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("MW")
    ax.set_ylabel("logP")
    ax.set_title("v1 property space")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    classes = {}
    for a in act:
        classes[a["activity_class"]] = classes.get(a["activity_class"], 0) + 1
    labels = list(classes.keys())
    vals = [classes[k] for k in labels]
    ax.barh(labels, vals, color="#d94801")
    ax.set_xlabel("count")
    ax.set_title("Active class composition")
    fig.suptitle("GlgE VS benchmark dataset v1 (8 actives + 100 decoys)", fontsize=11)
    fig.tight_layout()
    out = FIG / "glge_v1_dataset_overview.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print("Wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
