#!/usr/bin/env python3
"""Curate published GlgE actives / crystallographic ligands for the v0 benchmark.

Sources (public):
- Lindenberger et al. Sci Rep 2015 (PMC4526890): MCP (4U31), DDGIM/RZM (4U2Y);
  IC50 ~237 µM class — weak anchors.
- Veleti / Sucheck Org Biomol Chem 2014 (PMC4023634): MCP synthesis / Mtb GlgE.
- 4U33 maltose complex (crystallographic binder; not a potent inhibitor).

SMILES:
- DDGIM = CCD RZM stereo SMILES (exact PDB chemical component).
- MCP = α-D-Glcp-(1→4)-GPM constructed to match 4U31 LINK (GLC C1—O4 GPM) + CCD GPM stereo.
- Maltose = PubChem CID 6255 (control / weak pocket occupant).

Honest labels: activity_class reflects µM / structural evidence — not clinical actives.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "ligands"

# CCD GPM stereo: (1S)-1,5-anhydro-1-(phosphonomethyl)-D-glucitol
# MCP: α-Glc linked 1→4 onto GPM O4 (matches 4U31 LINK record).
MCP_SMILES = (
    # alpha-D-glucopyranosyl-(1→4)-1,5-anhydro-1-(phosphonomethyl)-D-glucitol
    "OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](CP(=O)(O)O)O[C@@H]2CO)"
    "[C@H](O)[C@@H](O)[C@@H]1O"
)
# CCD RZM = DDGIM in Lindenberger 2015
DDGIM_SMILES = (
    "C([C@@H]1[C@H]([C@@H]([C@H](N1)CO)O[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O)O)O"
)
MALTOSE_SMILES = (
    "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O"
)
# Additional public-ish related sugars / fragments (labeled carefully)
GLUCOSE_SMILES = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
# 1,5-anhydro-1-(phosphonomethyl)-D-glucitol alone (GPM CCD) — fragment of MCP
GPM_SMILES = "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)CP(=O)(O)O)O)O)O)O"

ACTIVES = [
    {
        "id": "MCP",
        "name": "alpha_maltose_C_phosphonate",
        "smiles": MCP_SMILES,
        "label": 1,
        "activity_class": "published_inhibitor_uM",
        "ic50_uM_lit": 237,
        "ic50_note": "Mtb GlgE IC50 ≈237 µM (Lindenberger 2015 / Veleti 2014)",
        "pdb_ligand": "4U31 GPM+GLC (linked)",
        "refs": "PMC4526890;PMC4023634",
    },
    {
        "id": "DDGIM",
        "name": "DDGIM_RZM",
        "smiles": DDGIM_SMILES,
        "label": 1,
        "activity_class": "published_inhibitor_uM",
        "ic50_uM_lit": 237,
        "ic50_note": "~same µM class as MCP (Lindenberger 2015); CCD RZM",
        "pdb_ligand": "4U2Y RZM",
        "refs": "PMC4526890",
    },
    {
        "id": "MALTOSE",
        "name": "maltose",
        "smiles": MALTOSE_SMILES,
        "label": 1,
        "activity_class": "crystallographic_binder",
        "ic50_uM_lit": None,
        "ic50_note": "Bound in 4U33; substrate-site occupant, not a potent inhibitor claim",
        "pdb_ligand": "4U33 GLC×2",
        "refs": "PMC4526890",
    },
    {
        "id": "GPM",
        "name": "phosphonomethyl_glucitol_GPM",
        "smiles": GPM_SMILES,
        "label": 1,
        "activity_class": "active_fragment",
        "ic50_uM_lit": None,
        "ic50_note": "CCD fragment of MCP (phosphate-site piece); enrichment stress-test",
        "pdb_ligand": "4U31 GPM",
        "refs": "RCSB CCD GPM;PMC4526890",
    },
]


def embed(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0x61C6E
    AllChem.EmbedMolecule(m, params)
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=400)
    except Exception:
        pass
    return m


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    w_all = Chem.SDWriter(str(OUT / "actives_v0.sdf"))
    for a in ACTIVES:
        mol = Chem.MolFromSmiles(a["smiles"])
        if mol is None:
            raise SystemExit(f"Bad SMILES for {a['id']}: {a['smiles']}")
        mol.SetProp("_Name", a["id"])
        mol.SetProp("activity_class", a["activity_class"])
        mol3d = embed(mol)
        sdf = OUT / f"{a['id']}.sdf"
        w = Chem.SDWriter(str(sdf))
        w.write(mol3d)
        w.close()
        w_all.write(mol3d)
        rows.append(
            {
                **{k: a[k] for k in a},
                "mw": round(Descriptors.MolWt(mol), 2),
                "logp": round(Descriptors.MolLogP(mol), 3),
                "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
                "hbd": rdMolDescriptors.CalcNumHBD(mol),
                "hba": rdMolDescriptors.CalcNumHBA(mol),
                "n_heavy": mol.GetNumHeavyAtoms(),
                "sdf": str(sdf.relative_to(ROOT.parent)),
            }
        )
        print(a["id"], "MW", rows[-1]["mw"], rows[-1]["activity_class"])
    w_all.close()

    with (OUT / "actives_v0.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (OUT / "actives_v0.json").write_text(json.dumps(rows, indent=2) + "\n")
    print("n_actives", len(rows))
    print("Wrote", OUT / "actives_v0.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
