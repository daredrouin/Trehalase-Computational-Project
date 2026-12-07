#!/usr/bin/env python3
"""Curate published GlgE actives / crystallographic ligands (v1 release set).

Sources (public):
- Lindenberger et al. Sci Rep 2015 (PMC4526890): MCP (4U31), DDGIM/RZM (4U2Y);
  IC50 ~237 µM class — weak anchors.
- Veleti / Sucheck Org Biomol Chem 2014 (PMC4023634): MCP synthesis / Mtb GlgE.
- Veleti et al. J Org Chem 2014 (PMC4201354): DDGIM / polyhydroxypyrrolidine.
- Veleti et al. Org Biomol Chem 2017 (PMC6169318): DDGIM-N-methyl/ethyl phosphonates
  (Ki 45 / 95 µM vs Sco GlgEI-V279S).
- 4U33 maltose complex (crystallographic binder; not a potent inhibitor).
- M1P: natural maltosyl donor substrate (Km ~250 µM) — labeled substrate, not inhibitor.
- DIM (CCD DQQ): imino-mannitol core of DDGIM — active fragment / stress-test.

SMILES provenance documented per row. Honest labels — not clinical actives.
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
GPM_SMILES = "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)CP(=O)(O)O)O)O)O)O"
# PubChem CID 167489 — α-maltose-1-phosphate (natural substrate)
M1P_SMILES = (
    "O=P(O)(O)O[C@H]1O[C@H](CO)[C@@H](O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)"
    "[C@H](O)[C@H]1O"
)
# CCD DQQ / PubChem 124702 — 2,5-dideoxy-2,5-imino-D-mannitol
DIM_SMILES = "OC[C@H]1N[C@H](CO)[C@@H](O)[C@@H]1O"
# Veleti 2017 PMC6169318 compounds 5 / 6: N-(phosphonomethyl/ethyl)-DDGIM
# Built by N-alkylation of CCD-consistent DDGIM SMILES (Kabachnik–Fields / reductive amination products).
_dd = Chem.MolFromSmiles(DDGIM_SMILES)
_rx5 = AllChem.ReactionFromSmarts("[N;H1;!$(NC=O):1]>>[N:1]CP(=O)(O)O")
_rx6 = AllChem.ReactionFromSmarts("[N;H1;!$(NC=O):1]>>[N:1]CCP(=O)(O)O")
_p5 = _rx5.RunReactants((_dd,))[0][0]
_p6 = _rx6.RunReactants((_dd,))[0][0]
Chem.SanitizeMol(_p5)
Chem.SanitizeMol(_p6)
DDGIM_P1_SMILES = Chem.MolToSmiles(_p5, isomericSmiles=True)
DDGIM_P2_SMILES = Chem.MolToSmiles(_p6, isomericSmiles=True)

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
        "ic50_note": "Mtb Ki ≈237 µM; Sco V279S Ki ≈102 µM (Lindenberger 2015); CCD RZM",
        "pdb_ligand": "4U2Y RZM",
        "refs": "PMC4526890;PMC4201354",
    },
    {
        "id": "DDGIM_P1",
        "name": "DDGIM_N_methylphosphonate",
        "smiles": DDGIM_P1_SMILES,
        "label": 1,
        "activity_class": "published_inhibitor_uM",
        "ic50_uM_lit": 45,
        "ic50_note": "Sco GlgEI-V279S Ki ≈45 µM (Veleti 2017 compound 5); Mtb Ki not reported",
        "pdb_ligand": "Sco GlgEI-V279S co-crystal (Veleti 2017)",
        "refs": "PMC6169318",
    },
    {
        "id": "DDGIM_P2",
        "name": "DDGIM_N_ethylphosphonate",
        "smiles": DDGIM_P2_SMILES,
        "label": 1,
        "activity_class": "published_inhibitor_uM",
        "ic50_uM_lit": 95,
        "ic50_note": "Sco GlgEI-V279S Ki ≈95 µM (Veleti 2017 compound 6); Mtb Ki not reported",
        "pdb_ligand": "Sco GlgEI-V279S co-crystal (Veleti 2017)",
        "refs": "PMC6169318",
    },
    {
        "id": "M1P",
        "name": "maltose_1_phosphate",
        "smiles": M1P_SMILES,
        "label": 1,
        "activity_class": "natural_substrate",
        "ic50_uM_lit": 250,
        "ic50_note": "Natural maltosyl donor; Mtb GlgE Km ≈250 µM — substrate, not inhibitor",
        "pdb_ligand": "donor-site occupant (literature)",
        "refs": "PMC4526890;PMC4023634;PubChem:167489",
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
    {
        "id": "DIM",
        "name": "imino_mannitol_DIM_DQQ",
        "smiles": DIM_SMILES,
        "label": 1,
        "activity_class": "active_fragment",
        "ic50_uM_lit": None,
        "ic50_note": "Imino-mannitol core of DDGIM (CCD DQQ); fragment / stress-test",
        "pdb_ligand": "CCD DQQ",
        "refs": "RCSB CCD DQQ;PMC4201354;PMC6169318",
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


def write_set(tag: str, actives: list[dict]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    w_all = Chem.SDWriter(str(OUT / f"actives_{tag}.sdf"))
    for a in actives:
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

    with (OUT / f"actives_{tag}.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (OUT / f"actives_{tag}.json").write_text(json.dumps(rows, indent=2) + "\n")
    print("n_actives", len(rows), f"({tag})")
    print("Wrote", OUT / f"actives_{tag}.tsv")


def main() -> int:
    # v0 freeze left on disk unchanged; write v1 release set only.
    write_set("v1", ACTIVES)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
