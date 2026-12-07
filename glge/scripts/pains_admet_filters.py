#!/usr/bin/env python3
"""Light PAINS / simple ADMET-like filters for the GlgE benchmark set.

Uses RDKit FilterCatalog PAINS_A/B/C when available, plus simple Lipinski-ish
and polar-surface flags. Carbohydrate actives are expected to fail drug-like
rules — document that honestly.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
LIG = ROOT / "data" / "processed" / "ligands"
DEC = ROOT / "data" / "processed" / "decoys"
OUT = ROOT / "results"


def build_pains():
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    return FilterCatalog.FilterCatalog(params)


def lipinski_violations(mol) -> dict:
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    viol = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    return {
        "mw": round(mw, 2),
        "logp": round(logp, 3),
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "lipinski_violations": viol,
        "lipinski_pass": viol <= 1,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", dest="tag", default="v1", choices=["v0", "v1"])
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    pains = build_pains()
    actives = json.loads((LIG / f"actives_{args.tag}.json").read_text())
    decoys = json.loads((DEC / f"decoys_{args.tag}.json").read_text())["decoys"]

    rows = []
    for a in actives:
        mol = Chem.MolFromSmiles(a["smiles"])
        hits = pains.GetMatches(mol)
        rows.append(
            {
                "id": a["id"],
                "set": "active",
                "activity_class": a["activity_class"],
                "pains_hit": bool(hits),
                "pains_names": ";".join(h.GetDescription() for h in hits) if hits else "",
                **lipinski_violations(mol),
            }
        )
    for d in decoys:
        mol = Chem.MolFromSmiles(d["smiles"])
        hits = pains.GetMatches(mol)
        rows.append(
            {
                "id": d["id"],
                "set": "decoy",
                "activity_class": d["activity_class"],
                "pains_hit": bool(hits),
                "pains_names": ";".join(h.GetDescription() for h in hits) if hits else "",
                **lipinski_violations(mol),
            }
        )

    tsv = OUT / f"pains_admet_{args.tag}.tsv"
    with tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    summary = {
        "set": args.tag,
        "n": len(rows),
        "n_pains_hits": sum(1 for r in rows if r["pains_hit"]),
        "n_actives_lipinski_fail": sum(
            1 for r in rows if r["set"] == "active" and not r["lipinski_pass"]
        ),
        "n_decoys_lipinski_fail": sum(
            1 for r in rows if r["set"] == "decoy" and not r["lipinski_pass"]
        ),
        "caveats": [
            "GlgE carbohydrate actives are expected to violate classical Lipinski rules.",
            "PAINS filters are tuned for aromatic medchem; sugar inhibitors may be false-clean or false-flagged.",
            "These filters triage library noise — they do not validate antibacterial activity.",
            f"n_actives={len(actives)} still small; filter enrichment interpretation is limited.",
        ],
        "rows": rows,
    }
    (OUT / f"pains_admet_{args.tag}.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k] for k in summary if k != "rows"}, indent=2))
    print("Wrote", tsv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
