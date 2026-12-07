#!/usr/bin/env python3
"""Render IQ-TREE seed phylogeny as a publication-style figure (headless)."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"

OUTGROUPS = {"P13482", "P62601", "Q9I165"}


def tip_color(name: str) -> str:
    acc = name.split("|")[0]
    if acc == "P71741":
        return "#d94801"
    if acc == "A0R0W9":
        return "#e6550d"
    if acc in OUTGROUPS:
        return "#969696"
    return "#3182bd"


def pretty_label(name: str) -> str:
    parts = name.split("|")
    acc = parts[0]
    gene = parts[1] if len(parts) > 1 else ""
    org = parts[2] if len(parts) > 2 else ""
    if acc == "P71741":
        return "P71741 | Rv2402 | M. tuberculosis"
    if acc == "A0R0W9":
        return "A0R0W9 | MSMEG_4535 | M. smegmatis"
    label = acc
    if gene:
        label += f" | {gene}"
    if org:
        label += f" | {org}"
    return label


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    treefile = OUT / "orthologs_seed_iqtree.treefile"
    tree = Phylo.read(str(treefile), "newick")
    # Midpoint root for display
    tree.root_at_midpoint()

    for tip in tree.get_terminals():
        tip.name = pretty_label(tip.name)

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111)
    Phylo.draw(
        tree,
        axes=ax,
        do_show=False,
        label_func=lambda c: c.name if c.is_terminal() else "",
        branch_labels=lambda c: f"{int(c.confidence)}" if (c.confidence and not c.is_terminal() and float(c.confidence) >= 50) else None,
    )
    # Recolor tip labels
    for text in ax.texts:
        name = text.get_text()
        if not name or name.isdigit():
            continue
        # recover accession from pretty label
        acc = name.split("|")[0].strip()
        text.set_color(tip_color(acc if "|" not in name else name.split("|")[0].strip()))
        text.set_fontsize(8)
        if acc == "P71741" or name.startswith("P71741"):
            text.set_fontweight("bold")
            text.set_color("#d94801")

    ax.set_title(
        "Seed trehalase phylogeny (MAFFT + IQ-TREE2, Q.pfam+R4)\n"
        "Orange = Mtb Rv2402; blue = mycobacterial orthologs; gray = outgroups"
    )
    ax.set_xlabel("Branch length")
    fig.tight_layout()
    out = FIG / "orthologs_seed_iqtree_tree.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
