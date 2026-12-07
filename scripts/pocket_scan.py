#!/usr/bin/env python3
"""Lightweight putative pocket / active-site scan on AF-P71741 (no fpocket required).

Strategy:
1. Restrict to high-confidence GH15-like domain (pLDDT >= 70, residues 292–603).
2. Grid empty voxels inside the domain bounding box that are protein-proximal but
   not occupied — classic cavity heuristic.
3. Rank cavity clusters by buriedness; report lining residues (acidic Glu/Asp highlighted).
4. Flag conserved-looking catalytic candidates: Glu/Asp with CA near the top cavity
   and high pLDDT (hypothesis only — refine with GH15 template alignment + docking).

This is intentionally simple and reproducible for a methods-note scaffold.
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"

GH15 = (292, 603)
GRID = 1.4  # Angstrom
PROBE = 1.6
OCCUPANCY_RADIUS = 2.0
PROTEIN_SHELL = 5.0


def find_af_pdb() -> Path:
    cands = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))
    if not cands:
        raise FileNotFoundError("No AF-P71741 PDB under data/raw/")
    return cands[-1]


def load_chain(pdb_path: Path):
    structure = PDBParser(QUIET=True).get_structure("AF", str(pdb_path))
    return next(next(structure.get_models()).get_chains())


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    pdb = find_af_pdb()
    chain = load_chain(pdb)

    residues = {}
    coords = []
    atom_xyz = []
    for res in chain:
        if res.id[0] != " ":
            continue
        ri = res.id[1]
        if not (GH15[0] <= ri <= GH15[1]):
            continue
        if "CA" not in res:
            continue
        ca = res["CA"]
        plddt = float(ca.get_bfactor())
        if plddt < 70:
            continue
        residues[ri] = {
            "resname": res.get_resname().title(),
            "plddt": plddt,
            "ca": ca.coord.copy(),
        }
        coords.append(ca.coord.copy())
        for atom in res.get_atoms():
            atom_xyz.append(atom.coord.copy())

    coords = np.asarray(coords, dtype=float)
    atom_xyz = np.asarray(atom_xyz, dtype=float)
    if len(coords) < 50:
        raise SystemExit("Too few high-confidence GH15 residues for pocket scan")

    mins = atom_xyz.min(axis=0) - 2.0
    maxs = atom_xyz.max(axis=0) + 2.0
    xs = np.arange(mins[0], maxs[0], GRID)
    ys = np.arange(mins[1], maxs[1], GRID)
    zs = np.arange(mins[2], maxs[2], GRID)

    # Subsample grid evaluation with KD-tree-like brute chunks
    empty = []
    atom2 = atom_xyz
    for x in xs:
        for y in ys:
            pts = np.stack([np.full_like(zs, x), np.full_like(zs, y), zs], axis=1)
            # distance to nearest protein atom
            # chunked to limit memory
            dmin = np.full(len(pts), np.inf)
            for i in range(0, len(atom2), 800):
                chunk = atom2[i : i + 800]
                d = np.linalg.norm(pts[:, None, :] - chunk[None, :, :], axis=2).min(axis=1)
                dmin = np.minimum(dmin, d)
            mask = (dmin > OCCUPANCY_RADIUS) & (dmin < PROTEIN_SHELL)
            for p, d in zip(pts[mask], dmin[mask]):
                empty.append((float(p[0]), float(p[1]), float(p[2]), float(d)))

    empty = np.asarray(empty, dtype=float) if empty else np.zeros((0, 4))
    # Cluster by grid connectivity (simple union via rounding)
    clusters: dict[tuple[int, int, int], list[np.ndarray]] = defaultdict(list)
    # First assign each point; then merge neighbors via flood fill on rounded keys
    keys = [tuple(np.round(p[:3] / GRID).astype(int)) for p in empty]
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    key_set = set(keys)
    for k in key_set:
        find(k)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    if dx == dy == dz == 0:
                        continue
                    nb = (k[0] + dx, k[1] + dy, k[2] + dz)
                    if nb in key_set:
                        union(k, nb)

    clustered: dict[tuple, list] = defaultdict(list)
    for p, k in zip(empty, keys):
        clustered[find(k)].append(p)

    ranked = sorted(clustered.values(), key=len, reverse=True)
    top = ranked[:5] if ranked else []

    pocket_report = []
    lining_rows = []
    for rank, pts in enumerate(top, start=1):
        arr = np.asarray(pts)
        center = arr[:, :3].mean(axis=0)
        # lining residues: CA within 8 A of any cavity point / center
        lining = []
        for ri, info in residues.items():
            d_center = float(np.linalg.norm(info["ca"] - center))
            # also min distance to cavity cloud (sample)
            sample = arr[:: max(1, len(arr) // 40), :3]
            d_cloud = float(np.linalg.norm(sample - info["ca"], axis=1).min())
            if d_center <= 10.0 or d_cloud <= 5.0:
                lining.append(
                    {
                        "residue": ri,
                        "resname": info["resname"],
                        "plddt": round(info["plddt"], 2),
                        "dist_to_pocket_center": round(d_center, 2),
                        "min_dist_to_cavity": round(d_cloud, 2),
                        "acidic": info["resname"] in {"Glu", "Asp"},
                    }
                )
                lining_rows.append(
                    {
                        "pocket_rank": rank,
                        "residue": ri,
                        "resname": info["resname"],
                        "plddt": info["plddt"],
                        "dist_to_pocket_center": d_center,
                        "acidic": info["resname"] in {"Glu", "Asp"},
                    }
                )
        lining.sort(key=lambda r: r["dist_to_pocket_center"])
        acidic = [r for r in lining if r["acidic"]]
        pocket_report.append(
            {
                "rank": rank,
                "n_grid_points": len(arr),
                "center_xyz": [round(float(x), 3) for x in center],
                "n_lining_residues": len(lining),
                "lining_residues": lining[:40],
                "acidic_lining": acidic,
                "putative_catalytic_candidates": [
                    r
                    for r in acidic
                    if r["plddt"] >= 80 and r["dist_to_pocket_center"] <= 8.0
                ],
            }
        )

    # Write pocket center PDB-ish markers for PyMOL
    marker_path = OUT / "putative_pockets_centers.pdb"
    lines = []
    for p in pocket_report:
        x, y, z = p["center_xyz"]
        lines.append(
            f"HETATM{p['rank']:5d}  Q   POK A{p['rank']:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 99.00           Q\n"
        )
    marker_path.write_text("".join(lines) + "END\n")

    summary = {
        "model_pdb": str(pdb.relative_to(ROOT)),
        "method": "grid cavity heuristic in high-pLDDT GH15-like domain",
        "gh15_window": {"start": GH15[0], "end": GH15[1]},
        "grid_angstrom": GRID,
        "n_highconf_gh15_residues": len(residues),
        "n_empty_voxels": int(len(empty)),
        "n_clusters": len(ranked),
        "top_pockets": pocket_report,
        "caveats": [
            "Not a substitute for fpocket/CASTp or experimental density.",
            "Catalytic Glu/Asp list is geometric + acidic filter only; confirm vs GH15 templates.",
            "AlphaFold side-chain placement near the pocket may be imperfect.",
            "No MD was run in this phase.",
        ],
    }
    (OUT / "pocket_scan_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    with (OUT / "pocket_lining_residues.csv").open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "pocket_rank",
                "residue",
                "resname",
                "plddt",
                "dist_to_pocket_center",
                "acidic",
            ],
        )
        w.writeheader()
        for row in lining_rows:
            w.writerow(row)

    # Compact residue table for methods note draft
    if pocket_report:
        top1 = pocket_report[0]
        table = OUT / "putative_active_site_residues.tsv"
        with table.open("w") as fh:
            fh.write("uniprot_residue\tresname\tplddt\tdist_to_pocket1_center\tnote\n")
            for r in top1["lining_residues"]:
                note = []
                if r["acidic"]:
                    note.append("acidic")
                if r in top1["putative_catalytic_candidates"]:
                    note.append("catalytic_candidate")
                fh.write(
                    f"{r['residue']}\t{r['resname']}\t{r['plddt']}\t"
                    f"{r['dist_to_pocket_center']}\t{';'.join(note)}\n"
                )

    print(
        json.dumps(
            {
                "n_clusters": len(ranked),
                "top_pocket_n_points": pocket_report[0]["n_grid_points"] if pocket_report else 0,
                "top_pocket_center": pocket_report[0]["center_xyz"] if pocket_report else None,
                "acidic_lining_top": pocket_report[0]["acidic_lining"] if pocket_report else [],
                "catalytic_candidates": pocket_report[0]["putative_catalytic_candidates"]
                if pocket_report
                else [],
            },
            indent=2,
        )
    )
    print("Wrote", OUT / "pocket_scan_summary.json")
    print("Wrote", marker_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
