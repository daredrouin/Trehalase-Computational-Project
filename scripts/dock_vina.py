#!/usr/bin/env python3
"""Dock trehalose + negatives into AF-P71741 pocket with AutoDock Vina (Python API).

Honest caveats: AF side chains, glycosidase scoring limits, no MD refinement.
Box centered on pocket scan center (fallback: refined catalytic midpoint).
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select
from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina

try:
    from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, Receptor
except Exception:
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    Receptor = None
    PDBQTMolecule = None

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
DOCK = OUT / "docking"
FIG = ROOT / "figures"

LIGANDS = [
    ("alpha_alpha_trehalose", "native_substrate"),
    ("maltose", "negative_control"),
    ("glucose", "product_fragment"),
]


class ProteinSelect(Select):
    def accept_residue(self, residue):
        return residue.id[0] == " "


def write_clean_receptor_pdb(src: Path, dest: Path, drop_nterm: int = 38) -> None:
    """Write protein atoms only; optionally drop low-pLDDT UniProt-only N-terminus."""
    structure = PDBParser(QUIET=True).get_structure("AF", str(src))
    model = next(structure.get_models())
    chain = next(model.get_chains())
    # Detach low-confidence N-terminus residues
    for res in list(chain):
        if res.id[0] != " ":
            chain.detach_child(res.id)
            continue
        if res.id[1] <= drop_nterm:
            chain.detach_child(res.id)
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(dest), ProteinSelect())


def residue_ca(resi: int) -> np.ndarray:
    af = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))[-1]
    chain = next(next(PDBParser(QUIET=True).get_structure("AF", str(af)).get_models()).get_chains())
    for res in chain:
        if res.id[0] == " " and res.id[1] == resi and "CA" in res:
            return res["CA"].coord.copy()
    raise KeyError(resi)


def pocket_center() -> np.ndarray:
    """Blend cavity-scan center with Glu467 (GH15 map) so the box covers both."""
    summary = json.loads((OUT / "pocket_scan_summary.json").read_text())
    top = np.array(summary["top_pockets"][0]["center_xyz"], dtype=float)
    try:
        glu467 = residue_ca(467)
        return 0.5 * (top + glu467)
    except Exception:
        return top


def refined_center_fallback() -> np.ndarray | None:
    try:
        return residue_ca(467)
    except Exception:
        return None


def sdf_to_pdbqt(sdf: Path, pdbqt: Path) -> None:
    import shutil
    import subprocess

    mol = Chem.MolFromMolFile(str(sdf), removeHs=False)
    if mol is None:
        suppl = Chem.SDMolSupplier(str(sdf), removeHs=False)
        mol = next((m for m in suppl if m is not None), None)
    if mol is None:
        raise SystemExit(f"Cannot read {sdf}")
    if mol.GetNumConformers() == 0:
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMolecule(mol)

    try:
        preparator = MoleculePreparation()
        setups = preparator(mol)
        setup = setups[0] if isinstance(setups, list) else setups
        out = PDBQTWriterLegacy.write_string(setup)
        if isinstance(out, tuple):
            pdbqt_string, is_ok, error_msg = out
            if not is_ok:
                raise RuntimeError(error_msg)
        else:
            pdbqt_string = out
        if "ROOT" in pdbqt_string:
            pdbqt.write_text(pdbqt_string)
            return
    except Exception as exc:
        print(f"meeko ligand prep failed ({exc}); trying obabel")

    # Write intermediate mol and convert
    tmp_mol = pdbqt.with_suffix(".mol")
    Chem.MolToMolFile(mol, str(tmp_mol))
    obabel = shutil.which("obabel")
    if not obabel:
        raise SystemExit(f"Cannot prepare ligand PDBQT for {sdf}")
    r = subprocess.run(
        [obabel, str(tmp_mol), "-O", str(pdbqt)],
        capture_output=True,
        text=True,
    )
    if r.returncode != 0 or not pdbqt.exists():
        raise SystemExit(f"obabel ligand prep failed: {r.stderr}")


def receptor_to_pdbqt(pdb: Path, pdbqt: Path) -> None:
    import shutil
    import subprocess

    # Open Babel is the most portable rigid-receptor path here.
    obabel = shutil.which("obabel")
    if obabel:
        cmd = [obabel, "-ipdb", str(pdb), "-opdbqt", "-O", str(pdbqt), "-xr"]
        print("RUN", " ".join(cmd))
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0 and pdbqt.exists() and pdbqt.stat().st_size > 0:
            return
        print("obabel receptor prep failed:", r.stderr[-500:])

    if Receptor is not None:
        try:
            receptor = Receptor.from_pdb(str(pdb))
            pdbqt.write_text(receptor.write_pdbqt_string())
            return
        except Exception as exc:
            print("meeko Receptor failed:", exc)

    mk = shutil.which("mk_prepare_receptor.py") or str(Path.home() / ".local/bin/mk_prepare_receptor.py")
    out_base = pdbqt.with_suffix("")
    cmd = [mk, "-i", str(pdb), "-o", str(out_base), "-p"]
    print("RUN", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"Receptor prep failed:\n{r.stdout}\n{r.stderr}")
    produced = Path(str(out_base) + ".pdbqt")
    if not produced.exists():
        if pdbqt.exists():
            return
        raise SystemExit(f"Expected {produced}")
    if produced != pdbqt:
        pdbqt.write_text(produced.read_text())


def main() -> int:
    DOCK.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    af = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))[-1]
    rec_pdb = DOCK / "receptor_AF-P71741_noNterm.pdb"
    write_clean_receptor_pdb(af, rec_pdb)
    rec_pdbqt = DOCK / "receptor.pdbqt"
    receptor_to_pdbqt(rec_pdb, rec_pdbqt)

    center = pocket_center()
    fb = refined_center_fallback()
    box_size = np.array([22.0, 22.0, 22.0])  # Å — disaccharide-sized

    rows = []
    poses_summary = []
    for name, role in LIGANDS:
        sdf = OUT / "ligands" / f"{name}.sdf"
        lig_pdbqt = DOCK / f"{name}.pdbqt"
        sdf_to_pdbqt(sdf, lig_pdbqt)

        v = Vina(sf_name="vina", cpu=2, seed=42, verbosity=1)
        v.set_receptor(str(rec_pdbqt))
        v.set_ligand_from_file(str(lig_pdbqt))
        v.compute_vina_maps(center=center.tolist(), box_size=box_size.tolist())
        v.dock(exhaustiveness=8, n_poses=10)
        energies = v.energies(n_poses=10)
        # energies: list of [affinity, ...]
        best = float(energies[0][0])
        pose_pdbqt = DOCK / f"{name}_poses.pdbqt"
        v.write_poses(str(pose_pdbqt), n_poses=10, overwrite=True)

        rows.append(
            {
                "ligand": name,
                "role": role,
                "best_affinity_kcal_mol": round(best, 3),
                "n_poses": len(energies),
                "center_xyz": [round(float(x), 3) for x in center],
                "box_size": box_size.tolist(),
                "poses_file": str(pose_pdbqt.relative_to(ROOT)),
            }
        )
        poses_summary.append(
            {
                "ligand": name,
                "affinities": [round(float(e[0]), 3) for e in energies],
            }
        )
        print(f"{name}: best {best:.2f} kcal/mol")

    # Ranking note
    by_aff = sorted(rows, key=lambda r: r["best_affinity_kcal_mol"])
    tre = next(r for r in rows if r["ligand"] == "alpha_alpha_trehalose")
    mal = next(r for r in rows if r["ligand"] == "maltose")
    glc = next(r for r in rows if r["ligand"] == "glucose")

    interpretation = {
        "scoring_function": "vina",
        "exhaustiveness": 8,
        "receptor": "AF-P71741 v6, residues 1–38 removed",
        "box_center_source": "pocket_scan top cavity",
        "refined_catalytic_midpoint_unused_for_box": None
        if fb is None
        else [round(float(x), 3) for x in fb],
        "best_ranked_ligand": by_aff[0]["ligand"],
        "trehalose_vs_maltose_delta": round(
            tre["best_affinity_kcal_mol"] - mal["best_affinity_kcal_mol"], 3
        ),
        "trehalose_vs_glucose_delta": round(
            tre["best_affinity_kcal_mol"] - glc["best_affinity_kcal_mol"], 3
        ),
        "caveats": [
            "Docking scores are not binding affinities or enzymatic inhibition.",
            "AlphaFold side-chain placement near the pocket may be imperfect; no MD.",
            "Vina is not optimized for highly polar carbohydrate scoring.",
            "Box was defined from a geometric cavity scan, not a co-crystal pose.",
            "Use rank-order vs maltose/glucose only as a qualitative sanity check.",
        ],
    }

    (DOCK / "docking_summary.json").write_text(
        json.dumps({"results": rows, "pose_energies": poses_summary, "interpretation": interpretation}, indent=2)
        + "\n"
    )
    with (DOCK / "docking_scores.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "ligand",
                "role",
                "best_affinity_kcal_mol",
                "n_poses",
                "center_xyz",
                "box_size",
                "poses_file",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # Simple bar plot
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.5, 3.5))
    labels = [r["ligand"].replace("alpha_alpha_", "α,α-") for r in rows]
    vals = [r["best_affinity_kcal_mol"] for r in rows]
    ax.bar(labels, vals, color=["#2b8cbe", "#a6bddb", "#ece7f2"])
    ax.set_ylabel("Vina affinity (kcal/mol)")
    ax.set_title("AF-P71741 pocket docking (lower = better score)")
    ax.axhline(0, color="#333", lw=0.5)
    fig.tight_layout()
    fig.savefig(FIG / "docking_vina_scores.png", dpi=160)
    plt.close(fig)

    print(json.dumps(interpretation, indent=2))
    print("Wrote", DOCK / "docking_summary.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
