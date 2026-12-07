#!/usr/bin/env python3
"""Vina docking stub for GlgE actives + decoys on 4U31 (Sco GlgEI-V279S).

This turn: wire the pipeline and optionally smoke-dock a tiny subset.
Full-library enrichment is intentionally deferred — use --smoke for a quick
actives-only / few-decoy check; use --all when ready for the enrichment run.

Scores written so enrichment_metrics.py can compute EF/AUC.
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina

try:
    from meeko import MoleculePreparation, PDBQTWriterLegacy
except Exception:
    MoleculePreparation = None
    PDBQTWriterLegacy = None

ROOT = Path(__file__).resolve().parents[1]
REC = ROOT / "data" / "processed" / "receptors"
LIG = ROOT / "data" / "processed" / "ligands"
DEC = ROOT / "data" / "processed" / "decoys"
OUT = ROOT / "results" / "docking_4u31"


def sdf_to_pdbqt(sdf_or_mol, pdbqt: Path) -> None:
    if isinstance(sdf_or_mol, (str, Path)):
        mol = Chem.SDMolSupplier(str(sdf_or_mol), removeHs=False)[0]
    else:
        mol = sdf_or_mol
    if mol is None:
        raise SystemExit(f"Cannot read molecule for {pdbqt}")
    if mol.GetNumConformers() == 0:
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMolecule(mol)
    if MoleculePreparation is not None:
        prep = MoleculePreparation()
        setup = prep(mol)
        setup = setup[0] if isinstance(setup, list) else setup
        out = PDBQTWriterLegacy.write_string(setup)
        pdbqt_string = out[0] if isinstance(out, tuple) else out
        if "ROOT" in pdbqt_string:
            pdbqt.write_text(pdbqt_string)
            return
    tmp = pdbqt.with_suffix(".mol")
    Chem.MolToMolFile(Chem.AddHs(mol, addCoords=True) if mol.GetNumConformers() else mol, str(tmp))
    r = subprocess.run(["obabel", str(tmp), "-O", str(pdbqt)], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(r.stderr)


def ensure_receptor_pdbqt(protein_pdb: Path, pdbqt: Path) -> None:
    if pdbqt.exists() and pdbqt.stat().st_size > 0:
        return
    obabel = shutil.which("obabel")
    if not obabel:
        raise SystemExit("openbabel (obabel) required for receptor PDBQT")
    cmd = [obabel, "-ipdb", str(protein_pdb), "-opdbqt", "-O", str(pdbqt), "-xr"]
    print("RUN", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0 or not pdbqt.exists():
        raise SystemExit(r.stderr)


def dock_one(rec_pdbqt: Path, lig_pdbqt: Path, center, box, exhaustiveness: int) -> float:
    v = Vina(sf_name="vina", cpu=2, seed=7, verbosity=0)
    v.set_receptor(str(rec_pdbqt))
    v.set_ligand_from_file(str(lig_pdbqt))
    v.compute_vina_maps(center=list(center), box_size=list(box))
    v.dock(exhaustiveness=exhaustiveness, n_poses=5)
    return float(v.energies(n_poses=1)[0][0])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Dock actives + 5 decoys only")
    ap.add_argument("--all", action="store_true", help="Dock full actives+decoys set")
    ap.add_argument("--exhaustiveness", type=int, default=4)
    args = ap.parse_args()
    if not args.smoke and not args.all:
        args.smoke = True

    OUT.mkdir(parents=True, exist_ok=True)
    boxes = json.loads((REC / "receptor_boxes.json").read_text())
    rec = boxes["receptors"]["4U31"]
    center, box = rec["center_xyz"], rec["box_size"]
    protein = ROOT / rec["protein_pdb"]
    if not protein.exists():
        protein = ROOT / "data" / "processed" / "receptors" / "4U31_protein.pdb"
    rec_pdbqt = OUT / "4U31_receptor.pdbqt"
    ensure_receptor_pdbqt(protein, rec_pdbqt)

    actives = json.loads((LIG / "actives_v0.json").read_text())
    decoys = json.loads((DEC / "decoys_v0.json").read_text())["decoys"]
    if args.smoke:
        decoys = decoys[:5]

    jobs = []
    for a in actives:
        jobs.append({"id": a["id"], "label": 1, "sdf": LIG / f"{a['id']}.sdf", "class": a["activity_class"]})
    # decoys from combined SDF by index
    suppl = list(Chem.SDMolSupplier(str(DEC / "decoys_v0.sdf"), removeHs=False))
    for i, d in enumerate(decoys):
        mol = suppl[i] if i < len(suppl) else Chem.MolFromSmiles(d["smiles"])
        jobs.append({"id": d["id"], "label": 0, "mol": mol, "class": d["activity_class"]})

    rows = []
    for job in jobs:
        lig_pdbqt = OUT / f"{job['id']}.pdbqt"
        if "sdf" in job:
            sdf_to_pdbqt(job["sdf"], lig_pdbqt)
        else:
            sdf_to_pdbqt(job["mol"], lig_pdbqt)
        print(f"Docking {job['id']} ...")
        aff = dock_one(rec_pdbqt, lig_pdbqt, center, box, args.exhaustiveness)
        # enrichment_metrics expects higher-is-better score
        rows.append(
            {
                "id": job["id"],
                "label": job["label"],
                "activity_class": job["class"],
                "vina_kcal_mol": round(aff, 3),
                "score": round(-aff, 3),
            }
        )
        print(f"  {job['id']}: {aff:.2f} kcal/mol")

    scores_path = OUT / ("scores_smoke.tsv" if args.smoke else "scores_v0.tsv")
    with scores_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # call metrics
    from enrichment_metrics import metrics_from_rows

    metrics = metrics_from_rows(rows, "score")
    metrics["receptor"] = "4U31"
    metrics["mode"] = "smoke" if args.smoke else "full_v0"
    metrics["caveats"] = [
        "Smoke/stub run — not a published enrichment claim.",
        "Actives are weak µM inhibitors / crystallographic binders.",
        "Vina carbohydrate scoring is limited.",
    ]
    (OUT / ("metrics_smoke.json" if args.smoke else "metrics_v0.json")).write_text(
        json.dumps(metrics, indent=2) + "\n"
    )
    print(json.dumps(metrics, indent=2))
    print("Wrote", scores_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
