#!/usr/bin/env python3
"""Build property-matched decoys for GlgE actives (v0 scaffold).

Strategy:
- Load active physicochemical windows (MW, logP, TPSA, HBD, HBA).
- Sample public-ish unrelated SMILES (small built-in library of common
  non-glycoside chemotypes + RDKit-generated variants) and keep those inside
  expanded property windows with low ECFP4 Tanimoto to any active (<0.3).
- Target ~20 decoys per active (≈80 total) for the scaffold; enlarge later.

These are NOT DUD-E official decoys — property-matched custom set for an open
methods benchmark. Document provenance in decoys_v0.json.
"""

from __future__ import annotations

import csv
import json
import random
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, DataStructs, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
LIG = ROOT / "data" / "processed" / "ligands"
OUT = ROOT / "data" / "processed" / "decoys"

# Unrelated public chemotypes (common building blocks / drugs) — not GlgE literature actives
SEED_SMILES = [
    "CC(=O)Oc1ccccc1C(=O)O",  # aspirin
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O",  # ibuprofen
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",  # caffeine
    "CC(=O)NC1=CC=C(C=C1)O",  # acetaminophen
    "C1=CC=C(C=C1)C(=O)O",  # benzoic acid
    "CC1=CC(=NO1)C(=O)NC2=CC=C(C=C2)C(F)(F)F",
    "CCOC(=O)C1=CC=CC=C1N",
    "CC(C)NCC(O)COc1cccc2ccccc12",
    "CN(C)CCOC(c1ccccc1)c1ccccc1",
    "Clc1ccc(cc1)C(c2ccc(Cl)cc2)C(Cl)Cl",
    "O=C(O)c1ccccc1Nc2ccccc2",
    "CC1=C(C(=CC=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5",
    "C1CCC(CC1)NC2=NC=C(C=N2)C3=CC=NC=C3",
    "CCOc1ccc(cc1)Nc2ncc(s2)C(=O)N",
    "CS(=O)(=O)Nc1ccc(cc1)C2=NC(=O)C3=CC=CC=C3N2",
    "c1ccc2c(c1)ccc3c2nccc3",
    "CCN(CC)CCCC(C)Nc1ccnc2ccc(Cl)cc12",
    "COC1=CC=C(C=C1)C2=CC(=NN2C3=CC=C(C=C3)S(=O)(=O)N)C(F)(F)F",
    "CC(C)(C)NC(=O)C1CN(CCN1Cc2cccs2)C(=O)c3ccc4ccccc4c3",
    "O=C1NC(=O)C(c2ccccc2)(c2ccccc2)N1",
    "CC1=CC(=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)C",
    "c1ccc(cc1)CC(C(=O)O)N",
    "CC(C)C1=CC=C(C=C1)C(C)C(=O)O",
    "C1=CC(=CC(=C1)O)C(=O)O",
    "CC(=O)NCCC1=CNC2=C1C=C(C=C2)OC",
    "COc1ccc2nc(C)cc(=O)n2c1",
    "c1ccc2[nH]ccc2c1",
    "CC1CCCCC1C(=O)Nc2ccccc2",
    "O=C(c1ccccc1)c1ccccc1",
    "NS(=O)(=O)c1ccc(N)cc1",
]


def fps(mol):
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def props(mol):
    return {
        "mw": Descriptors.MolWt(mol),
        "logp": Descriptors.MolLogP(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
    }


def in_window(p, windows, tol):
    for k, (lo, hi) in windows.items():
        if not (lo - tol[k] <= p[k] <= hi + tol[k]):
            return False
    return True


def mutate_smiles(smiles: str, rng: random.Random) -> str | None:
    """Conservative enumeration via RDKit reaction (aromatic H → substituent)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    rxn_smarts = [
        "[cH:1]>>[c:1]C",
        "[cH:1]>>[c:1]Cl",
        "[cH:1]>>[c:1]F",
        "[cH:1]>>[c:1]OC",
        "[N;H1;!$(NC=O):1]>>[N:1]C",
    ]
    smarts = rng.choice(rxn_smarts)
    try:
        rxn = AllChem.ReactionFromSmarts(smarts)
    except Exception:
        return None
    prods = rxn.RunReactants((mol,))
    if not prods:
        return None
    cand = prods[rng.randrange(len(prods))][0]
    try:
        Chem.SanitizeMol(cand)
        return Chem.MolToSmiles(cand)
    except Exception:
        return None


def embed(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xDEC0
    AllChem.EmbedMolecule(m, params)
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=200)
    except Exception:
        pass
    return m


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    actives = json.loads((LIG / "actives_v0.json").read_text())
    active_mols = []
    for a in actives:
        m = Chem.MolFromSmiles(a["smiles"])
        active_mols.append((a["id"], m, fps(m), props(m)))

    mws = [p["mw"] for _, _, _, p in active_mols]
    logps = [p["logp"] for _, _, _, p in active_mols]
    tpsas = [p["tpsa"] for _, _, _, p in active_mols]
    hbds = [p["hbd"] for _, _, _, p in active_mols]
    hbas = [p["hba"] for _, _, _, p in active_mols]
    windows = {
        "mw": (min(mws), max(mws)),
        "logp": (min(logps), max(logps)),
        "tpsa": (min(tpsas), max(tpsas)),
        "hbd": (min(hbds), max(hbds)),
        "hba": (min(hbas), max(hbas)),
    }
    # sugars are polar — widen logP/TPSA so non-glycoside decoys can match poorly;
    # use generous tolerances so we get non-sugar decoys in a polar-active set.
    tol = {"mw": 120.0, "logp": 4.0, "tpsa": 120.0, "hbd": 6, "hba": 8}

    rng = random.Random(42)
    candidates = list(SEED_SMILES)
    for s in list(SEED_SMILES):
        for _ in range(8):
            mut = mutate_smiles(s, rng)
            if mut:
                candidates.append(mut)

    decoys = []
    seen = set()
    for smi in candidates:
        if len(decoys) >= 80:
            break
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        can = Chem.MolToSmiles(mol)
        if can in seen:
            continue
        # skip if too similar to an active
        fp = fps(mol)
        if max(DataStructs.TanimotoSimilarity(fp, afp) for _, _, afp, _ in active_mols) >= 0.30:
            continue
        p = props(mol)
        if not in_window(p, windows, tol):
            continue
        # Prefer non-glycoside: reject molecules with >2 sugar-like rings heuristic
        if rdMolDescriptors.CalcNumAliphaticRings(mol) >= 3 and p["tpsa"] > 180:
            continue
        seen.add(can)
        decoys.append({"smiles": can, **p, "label": 0, "activity_class": "property_matched_decoy"})

    # If still short, relax Tanimoto and property filters
    if len(decoys) < 40:
        for smi in candidates:
            if len(decoys) >= 60:
                break
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            can = Chem.MolToSmiles(mol)
            if can in seen:
                continue
            fp = fps(mol)
            if max(DataStructs.TanimotoSimilarity(fp, afp) for _, _, afp, _ in active_mols) >= 0.40:
                continue
            p = props(mol)
            if abs(p["mw"] - sum(mws) / len(mws)) > 200:
                continue
            seen.add(can)
            decoys.append({"smiles": can, **p, "label": 0, "activity_class": "property_matched_decoy_relaxed"})

    w_all = Chem.SDWriter(str(OUT / "decoys_v0.sdf"))
    rows = []
    for i, d in enumerate(decoys, start=1):
        mol = Chem.MolFromSmiles(d["smiles"])
        did = f"DECOY_{i:03d}"
        mol.SetProp("_Name", did)
        mol3d = embed(mol)
        w_all.write(mol3d)
        rows.append({"id": did, **d, "n_heavy": mol.GetNumHeavyAtoms()})
    w_all.close()

    with (OUT / "decoys_v0.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    meta = {
        "n_decoys": len(rows),
        "n_actives_reference": len(active_mols),
        "property_windows": windows,
        "tolerances": tol,
        "max_tanimoto_to_active": 0.3,
        "caveat": (
            "Custom property-matched decoys for an open scaffold — not DUD-E. "
            "GlgE actives are highly polar carbohydrates; decoys are intentionally "
            "non-glycoside chemotypes within expanded property windows."
        ),
        "decoys": rows,
    }
    (OUT / "decoys_v0.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("n_decoys", len(rows))
    print("Wrote", OUT / "decoys_v0.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
