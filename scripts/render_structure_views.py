#!/usr/bin/env python3
"""Headless structure views with Bio.PDB + matplotlib (fallback when PyMOL is unavailable)."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB import PDBParser
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"


def find_af_pdb() -> Path:
    return sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))[-1]


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    pdb = find_af_pdb()
    chain = next(next(PDBParser(QUIET=True).get_structure("AF", str(pdb)).get_models()).get_chains())

    xs, ys, zs, cs, roles = [], [], [], [], []
    for res in chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        i = res.id[1]
        coord = res["CA"].coord
        plddt = float(res["CA"].get_bfactor())
        xs.append(coord[0])
        ys.append(coord[1])
        zs.append(coord[2])
        cs.append(plddt)
        if 292 <= i <= 603:
            roles.append("gh15")
        elif 52 <= i <= 128:
            roles.append("treh_n")
        elif i <= 38:
            roles.append("nterm")
        else:
            roles.append("other")

    xs, ys, zs, cs = map(np.asarray, (xs, ys, zs, cs))

    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection="3d")
    sc = ax.scatter(xs, ys, zs, c=cs, cmap="coolwarm_r", s=8, vmin=40, vmax=100)
    # Mark pocket centers if present
    pocket_pdb = OUT / "putative_pockets_centers.pdb"
    if pocket_pdb.exists():
        for line in pocket_pdb.read_text().splitlines():
            if line.startswith("HETATM"):
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                ax.scatter([x], [y], [z], c="magenta", s=120, marker="*", label="pocket")
    fig.colorbar(sc, ax=ax, shrink=0.6, label="pLDDT")
    ax.set_title("AF-P71741 Cα trace colored by pLDDT")
    ax.set_axis_off()
    # one legend entry for pockets
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles[:1], labels[:1], loc="upper left")
    fig.tight_layout()
    out = FIG / "AF-P71741_ca_plddt_3d.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)

    # Domain ribbon-style 2D projection (PCA-ish via SVD)
    pts = np.column_stack([xs, ys, zs])
    pts0 = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts0, full_matrices=False)
    proj = pts0 @ vt[:2].T
    fig, ax = plt.subplots(figsize=(7, 5.5))
    role_color = {"gh15": "#3182bd", "treh_n": "#e6550d", "nterm": "#969696", "other": "#a1d99b"}
    for role in ["other", "nterm", "treh_n", "gh15"]:
        mask = np.array([r == role for r in roles])
        ax.scatter(
            proj[mask, 0],
            proj[mask, 1],
            s=10,
            c=role_color[role],
            label=role,
            alpha=0.85,
        )
    ax.set_aspect("equal")
    ax.set_title("AF-P71741 domains (Cα projection)")
    ax.legend(frameon=False)
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    out2 = FIG / "AF-P71741_domains_projection.png"
    fig.savefig(out2, dpi=160)
    plt.close(fig)

    print("Wrote", out)
    print("Wrote", out2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
