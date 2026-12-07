#!/usr/bin/env python3
"""Conservation figure emphasizing locked catalytic vs pocket-lining residues."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader((OUT / "catalytic_map_bacterial_refinement.tsv").open(), delimiter="\t"))
    # Focus set for display
    keep = {337, 339, 340, 420, 462, 466, 467, 471, 546, 583}
    rows = [r for r in rows if int(r["uniprot_resi"]) in keep]
    rows.sort(key=lambda r: int(r["uniprot_resi"]))

    labels = [f"{r['aa']}{r['uniprot_resi']}" for r in rows]
    vals = [float(r["conservation_frac"]) for r in rows]
    colors = []
    for r in rows:
        role = r["role"]
        if role == "lead_catalytic":
            colors.append("#d94801")
        elif role == "locked_pocket_lining":
            colors.append("#3182bd")
        elif role == "second_carboxylate_candidate":
            colors.append("#9ecae1")
        else:
            colors.append("#bdbdbd")

    fig, ax = plt.subplots(figsize=(9.5, 4.0))
    ax.bar(labels, vals, color=colors, edgecolor="white", linewidth=0.5)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Fraction identical (mycobacterial seed, n=17)")
    ax.set_title(
        "Residue conservation at catalytic / pocket positions\n"
        "Orange = Glu467 (lead catalytic hyp.); blue = Asp340/420 (pocket lining only)"
    )
    ax.tick_params(axis="x", rotation=45)
    # legend proxies
    ax.bar([], [], color="#d94801", label="Glu467 lead catalytic")
    ax.bar([], [], color="#3182bd", label="Asp340/420 pocket lining")
    ax.bar([], [], color="#9ecae1", label="Open secondary carboxylates")
    ax.bar([], [], color="#bdbdbd", label="Context / dropped map")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    out = FIG / "pocket_residue_conservation.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    print("Wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
