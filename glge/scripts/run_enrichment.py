#!/usr/bin/env python3
"""GlgE enrichment: dock actives+decoys to 4U31, metrics, pose recovery, Mtb cross-check.

Supports:
  --set v0|v1
  --sf vina|vinardo   (alternate scorer baseline; GNINA not required)
  --exhaustiveness N
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from enrichment_metrics import metrics_from_rows  # noqa: E402

try:
    from meeko import MoleculePreparation, PDBQTWriterLegacy
except Exception:
    MoleculePreparation = None
    PDBQTWriterLegacy = None

REC = ROOT / "data" / "processed" / "receptors"
LIG = ROOT / "data" / "processed" / "ligands"
DEC = ROOT / "data" / "processed" / "decoys"
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results"
FIG = ROOT / "figures"


def sdf_to_pdbqt(src, pdbqt: Path) -> None:
    if isinstance(src, (str, Path)):
        mol = next((m for m in Chem.SDMolSupplier(str(src), removeHs=False) if m is not None), None)
    else:
        mol = src
    if mol is None:
        raise SystemExit(f"bad mol for {pdbqt}")
    if mol.GetNumConformers() == 0:
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        try:
            AllChem.MMFFOptimizeMolecule(mol)
        except Exception:
            pass
    if MoleculePreparation is not None:
        setup = MoleculePreparation()(mol)
        setup = setup[0] if isinstance(setup, list) else setup
        out = PDBQTWriterLegacy.write_string(setup)
        s = out[0] if isinstance(out, tuple) else out
        if "ROOT" in s:
            pdbqt.write_text(s)
            return
    tmp = pdbqt.with_suffix(".mol")
    Chem.MolToMolFile(mol, str(tmp))
    r = subprocess.run(["obabel", str(tmp), "-O", str(pdbqt)], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(r.stderr)


def ensure_rec_pdbqt(protein: Path, pdbqt: Path) -> None:
    if pdbqt.exists() and pdbqt.stat().st_size > 1000:
        return
    cmd = ["obabel", "-ipdb", str(protein), "-opdbqt", "-O", str(pdbqt), "-xr"]
    print("RUN", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(r.stderr)


def parse_pdbqt_pose(path: Path, model: int = 1) -> np.ndarray:
    coords = []
    cur = 0
    for line in path.read_text().splitlines():
        if line.startswith("MODEL"):
            cur = int(line.split()[1])
            continue
        if cur != model:
            continue
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM", "HETATM")):
            name = line[12:16].strip()
            if name.startswith("H"):
                continue
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.asarray(coords, float)


def crystal_ligand_coords(pdb_id: str, resnames: list[str], chain: str | None) -> np.ndarray:
    structure = PDBParser(QUIET=True).get_structure(pdb_id, str(RAW / f"{pdb_id}.pdb"))
    coords = []
    for model in structure:
        for ch in model:
            if chain and ch.id != chain:
                continue
            for res in ch:
                if res.get_resname().strip() in resnames and res.id[0] != " ":
                    for atom in res.get_atoms():
                        if atom.element != "H":
                            coords.append(atom.coord.copy())
            if chain:
                break
    return np.asarray(coords, float)


def rmsd_hungarian(a: np.ndarray, b: np.ndarray) -> float:
    from scipy.optimize import linear_sum_assignment

    if len(a) == 0 or len(b) == 0:
        return float("nan")
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    r, c = linear_sum_assignment(d)
    paired_a, paired_b = a[r], b[c]
    a0 = paired_a - paired_a.mean(0)
    b0 = paired_b - paired_b.mean(0)
    H = a0.T @ b0
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    b_fit = b0 @ R
    return float(np.sqrt(((a0 - b_fit) ** 2).sum(axis=1).mean()))


def dock_one(rec_pdbqt, lig_pdbqt, center, box, out_poses, exhaustiveness=8, sf_name="vina") -> float:
    v = Vina(sf_name=sf_name, cpu=2, seed=7, verbosity=0)
    v.set_receptor(str(rec_pdbqt))
    v.set_ligand_from_file(str(lig_pdbqt))
    v.compute_vina_maps(center=list(center), box_size=list(box))
    v.dock(exhaustiveness=exhaustiveness, n_poses=10)
    v.write_poses(str(out_poses), n_poses=10, overwrite=True)
    return float(v.energies(n_poses=1)[0][0])


def dock_library(receptor_key, jobs, out_dir, exhaustiveness, sf_name) -> list[dict]:
    boxes = json.loads((REC / "receptor_boxes.json").read_text())
    rec = boxes["receptors"][receptor_key]
    protein = ROOT / rec["protein_pdb"]
    out_dir.mkdir(parents=True, exist_ok=True)
    rec_pdbqt = out_dir / f"{receptor_key}_receptor.pdbqt"
    ensure_rec_pdbqt(protein, rec_pdbqt)
    rows = []
    score_key = f"{sf_name}_kcal_mol"
    for job in jobs:
        lig_pdbqt = out_dir / f"{job['id']}.pdbqt"
        if not lig_pdbqt.exists() or lig_pdbqt.stat().st_size < 50:
            if "sdf" in job:
                sdf_to_pdbqt(job["sdf"], lig_pdbqt)
            else:
                sdf_to_pdbqt(job["mol"], lig_pdbqt)
        poses = out_dir / f"{job['id']}_poses.pdbqt"
        print(f"[{receptor_key}/{sf_name}] docking {job['id']} ...", flush=True)
        aff = dock_one(
            rec_pdbqt, lig_pdbqt, rec["center_xyz"], rec["box_size"], poses, exhaustiveness, sf_name
        )
        rows.append(
            {
                "id": job["id"],
                "label": job["label"],
                "activity_class": job.get("class", ""),
                score_key: round(aff, 3),
                "vina_kcal_mol": round(aff, 3),  # keep generic column for metrics helpers
                "score": round(-aff, 3),
                "sf_name": sf_name,
                "poses_file": str(poses.relative_to(ROOT)),
            }
        )
        print(f"  {job['id']}: {aff:.2f}", flush=True)
    return rows


def roc_curve(labels, scores):
    labels = np.asarray(labels, int)
    scores = np.asarray(scores, float)
    order = np.argsort(-scores)
    ranked = labels[order]
    tps = np.cumsum(ranked)
    fps = np.cumsum(1 - ranked)
    n_pos = max(1, int(labels.sum()))
    n_neg = max(1, int((1 - labels).sum()))
    tpr = np.concatenate([[0.0], tps / n_pos])
    fpr = np.concatenate([[0.0], fps / n_neg])
    return fpr, tpr


def active_ranks(rows):
    ordered = sorted(rows, key=lambda r: float(r["vina_kcal_mol"]))
    out = {}
    for i, r in enumerate(ordered, 1):
        if int(r["label"]) == 1:
            out[r["id"]] = {"rank": i, "kcal_mol": r["vina_kcal_mol"]}
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", dest="tag", default="v1", choices=["v0", "v1"])
    ap.add_argument("--sf", default="vina", choices=["vina", "vinardo"])
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--skip-mtb", action="store_true")
    ap.add_argument("--skip-pose", action="store_true")
    args = ap.parse_args()

    FIG.mkdir(parents=True, exist_ok=True)
    actives = json.loads((LIG / f"actives_{args.tag}.json").read_text())
    decoy_meta = json.loads((DEC / f"decoys_{args.tag}.json").read_text())["decoys"]
    suppl = list(Chem.SDMolSupplier(str(DEC / f"decoys_{args.tag}.sdf"), removeHs=False))

    jobs_full = []
    for a in actives:
        jobs_full.append(
            {"id": a["id"], "label": 1, "sdf": LIG / f"{a['id']}.sdf", "class": a["activity_class"]}
        )
    for i, d in enumerate(decoy_meta):
        jobs_full.append(
            {
                "id": d["id"],
                "label": 0,
                "mol": suppl[i],
                "class": d["activity_class"],
            }
        )

    run_tag = f"{args.tag}_{args.sf}"
    out_4u31 = OUT / f"docking_4u31_{run_tag}"
    rows = dock_library("4U31", jobs_full, out_4u31, args.exhaustiveness, args.sf)
    scores_path = out_4u31 / f"scores_{run_tag}.tsv"
    with scores_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    metrics = metrics_from_rows(rows, "score")
    metrics["receptor"] = "4U31"
    metrics["n_library"] = len(rows)
    metrics["set"] = args.tag
    metrics["scoring_function"] = args.sf
    metrics["exhaustiveness"] = args.exhaustiveness
    metrics["active_ranks"] = active_ranks(rows)
    metrics["caveats"] = [
        f"n_actives={metrics['n_actives']} is small — EF/AUC are unstable and illustrative only.",
        "Published GlgE inhibitors are weak (~µM).",
        "Custom property-matched decoys (not DUD-E).",
        "Vina/Vinardo are limited for polar carbohydrates.",
        "No MD. GNINA not used in this release (not installed in environment).",
    ]

    pose_rec = {}
    if not args.skip_pose and args.sf == "vina":
        try:
            xtal_mcp = crystal_ligand_coords("4U31", ["GPM", "GLC"], "C")
            dock_mcp = parse_pdbqt_pose(out_4u31 / "MCP_poses.pdbqt", 1)
            pose_rec["MCP_vs_4U31_chainC"] = {
                "rmsd_A": round(rmsd_hungarian(xtal_mcp, dock_mcp), 3),
                "n_xtal_heavy": int(len(xtal_mcp)),
                "n_dock_heavy": int(len(dock_mcp)),
                "note": "Hungarian+Kabsch heavy-atom RMSD; MCP SMILES vs split GPM+GLC crystal",
            }
        except Exception as exc:
            pose_rec["MCP_vs_4U31_chainC"] = {"error": str(exc)}
        try:
            xtal_rzm = crystal_ligand_coords("4U2Y", ["RZM"], None)
            jobs_dd = [j for j in jobs_full if j["id"] == "DDGIM"]
            out_4u2y = OUT / f"docking_4u2y_pose_{run_tag}"
            dd_rows = dock_library("4U2Y", jobs_dd, out_4u2y, args.exhaustiveness, args.sf)
            dock_dd = parse_pdbqt_pose(out_4u2y / "DDGIM_poses.pdbqt", 1)
            c = dock_dd.mean(0)
            if len(xtal_rzm) > 40:
                seed = xtal_rzm[np.argmin(np.linalg.norm(xtal_rzm - c, axis=1))]
                xtal_rzm = xtal_rzm[np.linalg.norm(xtal_rzm - seed, axis=1) <= 10]
            pose_rec["DDGIM_vs_4U2Y"] = {
                "rmsd_A": round(rmsd_hungarian(xtal_rzm, dock_dd), 3),
                "n_xtal_heavy": int(len(xtal_rzm)),
                "n_dock_heavy": int(len(dock_dd)),
                "vina_kcal_mol": dd_rows[0]["vina_kcal_mol"],
                "note": "CCD RZM SMILES redocked to 4U2Y",
            }
        except Exception as exc:
            pose_rec["DDGIM_vs_4U2Y"] = {"error": str(exc)}
    metrics["pose_recovery"] = pose_rec
    (out_4u31 / f"metrics_{run_tag}.json").write_text(json.dumps(metrics, indent=2) + "\n")

    # Figures
    labels = [r["label"] for r in rows]
    scores = [r["score"] for r in rows]
    fpr, tpr = roc_curve(labels, scores)
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    ax.plot(fpr, tpr, color="#d94801", lw=2, label=f"ROC AUC={metrics['ROC_AUC']:.2f}")
    ax.plot([0, 1], [0, 1], ls="--", color="#999")
    ax.set_xlabel("FPR")
    ax.set_ylabel("TPR")
    ax.set_title(f"4U31 GlgE {args.tag}/{args.sf} (n_act={metrics['n_actives']}, n_dec={metrics['n_decoys']})")
    ax.legend(frameon=False)
    fig.tight_layout()
    roc_path = FIG / f"glge_4u31_roc_{run_tag}.png"
    fig.savefig(roc_path, dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.8, 3.8))
    act_s = [r["vina_kcal_mol"] for r in rows if r["label"] == 1]
    dec_s = [r["vina_kcal_mol"] for r in rows if r["label"] == 0]
    ax.hist(dec_s, bins=14, color="#9ecae1", alpha=0.85, label="decoys")
    ax.hist(act_s, bins=10, color="#d94801", alpha=0.85, label="actives")
    for r in rows:
        if r["label"] == 1:
            ax.axvline(r["vina_kcal_mol"], color="#d94801", lw=1, alpha=0.45)
            ax.text(r["vina_kcal_mol"], ax.get_ylim()[1] * 0.92, r["id"], rotation=90, fontsize=6, va="top")
    ax.set_xlabel(f"{args.sf} affinity (kcal/mol)")
    ax.set_ylabel("count")
    ax.set_title(f"4U31 score distributions ({args.tag}/{args.sf})")
    ax.legend(frameon=False)
    fig.tight_layout()
    hist_path = FIG / f"glge_4u31_score_hist_{run_tag}.png"
    fig.savefig(hist_path, dpi=160)
    plt.close(fig)

    cross = {}
    if not args.skip_mtb and args.sf == "vina":
        jobs_act = [j for j in jobs_full if j["label"] == 1]
        for pid in ("4U33", "4U3C"):
            out = OUT / f"docking_{pid.lower()}_actives_{args.tag}"
            crow = dock_library(pid, jobs_act, out, args.exhaustiveness, args.sf)
            with (out / "scores_actives.tsv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(crow[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(crow)
            cross[pid] = crow
        (OUT / f"mtb_crosscheck_actives_{args.tag}.json").write_text(json.dumps(cross, indent=2) + "\n")

    summary = {
        "enrichment_4u31": metrics,
        "mtb_crosscheck": {
            pid: {r["id"]: r["vina_kcal_mol"] for r in crow} for pid, crow in cross.items()
        },
        "paths": {
            "scores": str(scores_path.relative_to(ROOT)),
            "metrics": str((out_4u31 / f"metrics_{run_tag}.json").relative_to(ROOT)),
            "roc": str(roc_path.relative_to(ROOT)),
            "hist": str(hist_path.relative_to(ROOT)),
        },
    }
    (OUT / f"enrichment_summary_{run_tag}.json").write_text(json.dumps(summary, indent=2) + "\n")
    # Convenience alias for primary v1/vina run
    if args.tag == "v1" and args.sf == "vina":
        (OUT / "enrichment_summary_v1.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
