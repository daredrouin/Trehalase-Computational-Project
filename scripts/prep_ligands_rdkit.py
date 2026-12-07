#!/usr/bin/env python3
"""Prepare public small-molecule ligands for later docking (trehalose + controls).

No docking is run here — only RDKit embed/minimize and SDF export.
"""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "ligands"

# Public structures (PubChem / common names). SMILES are open chemical identifiers.
LIGANDS = [
    {
        "name": "alpha_alpha_trehalose",
        "role": "native_substrate",
        "smiles": (
            "OC[C@H]1O[C@H](O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)"
            "[C@H](O)[C@@H](O)[C@@H]1O"
        ),
        "pubchem_cid": 7427,
        "note": "α,α-trehalose (Carroll 2007 substrate)",
    },
    {
        "name": "maltose",
        "role": "negative_control_disaccharide",
        "smiles": "OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O",
        "pubchem_cid": 6255,
        "note": "Not a trehalase substrate per mycobacterial specificity reports",
    },
    {
        "name": "glucose",
        "role": "product_fragment",
        "smiles": "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        "pubchem_cid": 5793,
        "note": "Hydrolysis product",
    },
]


def embed(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xC0FFEE
    code = AllChem.EmbedMolecule(m, params)
    if code != 0:
        AllChem.EmbedMolecule(m, AllChem.ETKDG())
    AllChem.MMFFOptimizeMolecule(m, maxIters=400)
    return m


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for lig in LIGANDS:
        mol = Chem.MolFromSmiles(lig["smiles"])
        if mol is None:
            raise SystemExit(f"Failed to parse SMILES for {lig['name']}")
        mol.SetProp("_Name", lig["name"])
        mol3d = embed(mol)
        sdf = OUT / f"{lig['name']}.sdf"
        w = Chem.SDWriter(str(sdf))
        w.write(mol3d)
        w.close()
        rows.append(
            {
                **lig,
                "n_atoms_heavy": mol.GetNumHeavyAtoms(),
                "mw": round(Descriptors.MolWt(mol), 2),
                "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
                "sdf": str(sdf.relative_to(ROOT)),
            }
        )
        print(f"Wrote {sdf}")

    # Combined SDF
    combo = OUT / "ligand_set_v0.sdf"
    w = Chem.SDWriter(str(combo))
    for lig in LIGANDS:
        mol = Chem.MolFromSmiles(lig["smiles"])
        mol.SetProp("_Name", lig["name"])
        w.write(embed(mol))
    w.close()

    import json

    (OUT / "ligand_set_v0.json").write_text(json.dumps(rows, indent=2) + "\n")
    print("Wrote", combo)
    print("Ligand prep only — docking deferred to follow-up.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
