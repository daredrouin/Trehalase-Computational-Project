#!/usr/bin/env python3
"""Headless figure: best Vina trehalose pose vs Glu467 / pocket residues."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB import PDBParser
from mpl_toolkits.mplot3d.art3d import Line3DCollection

ROOT = Path(__file__).resolve().parents[1]
DOCK = ROOT / "data" / "processed" / "docking"
RAW = ROOT / "data" / "raw"
FIG = ROOT / "figures"

POCKET = {
    467: ("Glu467", "#d94801", "primary catalytic hypothesis"),
    340: ("Asp340", "#6baed6", "pocket lining"),
    420: ("Asp420", "#6baed6", "pocket lining"),
    583: ("Asp583", "#9ecae1", "secondary acid"),
    471: ("Glu471", "#9ecae1", "secondary acid"),
    466: ("Trp466", "#31a354", "pocket aromatic"),
    337: ("Trp337", "#31a354", "pocket aromatic"),
    339: ("Arg339", "#756bb1", "pocket lining"),
}


def parse_first_pose_pdbqt(path: Path) -> tuple[np.ndarray, list[str], float]:
    atoms = []
    elems = []
    score = None
    in_model = False
    for line in path.read_text().splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break
            in_model = True
            continue
        if not in_model:
            continue
        if line.startswith("ENDMDL"):
            break
        if line.startswith("REMARK VINA RESULT:"):
            score = float(line.split()[3])
        if line.startswith(("ATOM", "HETATM")):
            # PDBQT: cols similar to PDB
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            name = line[12:16].strip()
            elem = name[0]
            if len(line) >= 79:
                tok = line[77:79].strip()
                if tok:
                    elem = tok[0]
            atoms.append([x, y, z])
            elems.append(elem)
    return np.asarray(atoms, float), elems, float(score if score is not None else 0.0)


def sidechain_coords(res):
    pts = []
    for atom in res.get_atoms():
        if atom.element == "H":
            continue
        pts.append(atom.coord.copy())
    return np.asarray(pts, float)


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    lig_xyz, lig_elem, score = parse_first_pose_pdbqt(DOCK / "alpha_alpha_trehalose_poses.pdbqt")

    af = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))[-1]
    chain = next(next(PDBParser(QUIET=True).get_structure("AF", str(af)).get_models()).get_chains())
    resmap = {r.id[1]: r for r in chain if r.id[0] == " "}

    # Local CA cloud for context
    focus = np.array([resmap[467]["CA"].coord])
    cas = []
    for r in chain:
        if r.id[0] != " " or "CA" not in r:
            continue
        if np.linalg.norm(r["CA"].coord - focus) <= 18.0:
            cas.append(r["CA"].coord.copy())
    cas = np.asarray(cas, float)

    fig = plt.figure(figsize=(8.2, 6.4))
    ax = fig.add_subplot(111, projection="3d")
    ax.scatter(cas[:, 0], cas[:, 1], cas[:, 2], c="#d9d9d9", s=8, alpha=0.35, label="nearby Cα")

    # Ligand: C dark, O red, skip H
    mask = np.array([e != "H" for e in lig_elem])
    lx, ly, lz = lig_xyz[mask].T
    colors = ["#de2d26" if e == "O" else "#252525" for e, m in zip(lig_elem, mask) if m]
    ax.scatter(lx, ly, lz, c=colors, s=36, depthshade=True, label="trehalose pose 1")

    # Crude ligand bonds: connect atoms within 1.7 Å
    heavy = lig_xyz[mask]
    segs = []
    for i in range(len(heavy)):
        for j in range(i + 1, len(heavy)):
            if np.linalg.norm(heavy[i] - heavy[j]) < 1.7:
                segs.append([heavy[i], heavy[j]])
    if segs:
        ax.add_collection3d(Line3DCollection(segs, colors="#636363", linewidths=1.2))

    legend_handles_done = set()
    for resi, (label, color, _) in POCKET.items():
        r = resmap[resi]
        pts = sidechain_coords(r)
        ax.scatter(pts[:, 0], pts[:, 1], pts[:, 2], c=color, s=28, depthshade=True)
        ca = r["CA"].coord
        ax.text(ca[0], ca[1], ca[2], label, fontsize=8, color=color)
        # stick-ish lines from CA through side chain centroid
        if len(pts) > 1:
            cent = pts.mean(axis=0)
            ax.plot([ca[0], cent[0]], [ca[1], cent[1]], [ca[2], cent[2]], color=color, lw=2)
        key = color
        if key not in legend_handles_done:
            ax.scatter([], [], [], c=color, s=40, label=label.split("4")[0] if False else None)
            legend_handles_done.add(key)

    # Explicit legend entries
    ax.scatter([], [], [], c="#d94801", s=40, label="Glu467 (catalytic hyp.)")
    ax.scatter([], [], [], c="#6baed6", s=40, label="Asp340/420 (pocket lining)")
    ax.scatter([], [], [], c="#31a354", s=40, label="Trp337/466")
    ax.scatter([], [], [], c="#756bb1", s=40, label="Arg339")

    ax.set_title(
        f"Best Vina trehalose pose near AF-P71741 pocket\n"
        f"(score {score:.2f} kcal/mol; headless render — hypothesis only)"
    )
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    ax.set_axis_off()
    # Center view on ligand + Glu467
    all_pts = np.vstack([heavy, resmap[467]["CA"].coord[None, :], resmap[340]["CA"].coord[None, :], resmap[420]["CA"].coord[None, :]])
    mid = all_pts.mean(axis=0)
    span = np.ptp(all_pts, axis=0).max() / 2 + 4
    ax.set_xlim(mid[0] - span, mid[0] + span)
    ax.set_ylim(mid[1] - span, mid[1] + span)
    ax.set_zlim(mid[2] - span, mid[2] + span)
    ax.view_init(elev=18, azim=-55)
    fig.tight_layout()
    out = FIG / "trehalose_pose_vs_pocket.png"
    fig.savefig(out, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # Also write a 2D “contact distances” panel for clarity
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    lig_cent = heavy.mean(axis=0)
    rows = []
    for resi, (label, color, role) in POCKET.items():
        d = float(np.linalg.norm(resmap[resi]["CA"].coord - lig_cent))
        # min heavy-atom distance to ligand
        sc = sidechain_coords(resmap[resi])
        dmin = float(np.linalg.norm(sc[:, None, :] - heavy[None, :, :], axis=2).min())
        rows.append((label, dmin, role, color))
    rows.sort(key=lambda x: x[1])
    ax.barh([r[0] for r in rows], [r[1] for r in rows], color=[r[3] for r in rows])
    ax.set_xlabel("Min heavy-atom distance to trehalose pose 1 (Å)")
    ax.set_title("Pocket residue proximity to best trehalose pose")
    for i, r in enumerate(rows):
        ax.text(r[1] + 0.05, i, r[2], va="center", fontsize=7, color="#555")
    fig.tight_layout()
    out2 = FIG / "trehalose_pose_residue_distances.png"
    fig.savefig(out2, dpi=160)
    plt.close(fig)

    print("Wrote", out)
    print("Wrote", out2)
    print("min distances:", {r[0]: round(r[1], 2) for r in rows})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
