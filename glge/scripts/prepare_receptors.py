#!/usr/bin/env python3
"""Prepare GlgE receptors and docking boxes from crystallographic ligands.

Primary VS receptor: Sco GlgEI-V279S + MCP site (PDB 4U31).
Cross-check receptors: 4U2Y (DDGIM/RZM), Mtb 4U33 (maltose), 4U3C (maltohexaose).

Prep: protein ATOM only → PDB; box = ligand centroid ± padding.
No MD. Public PDB only.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed" / "receptors"

# Ligand residue names defining the donor / inhibitor pocket
POCKET_LIGANDS = {
    "4U31": ["GPM", "GLC"],  # MCP deposited as linked GPM–GLC
    "4U2Y": ["RZM"],
    "4U33": ["GLC"],
    "4U3C": ["GLC"],
}


class ProteinSelect(Select):
    def accept_residue(self, residue):
        return residue.id[0] == " "

    def accept_atom(self, atom):
        # drop hydrogens if present
        return atom.element != "H"


def ligand_coords(pdb_path: Path, resnames: list[str], chain_id: str | None = None):
    """Collect ligand heavy atoms. If multiple chains, prefer chain_id or densest pocket."""
    structure = PDBParser(QUIET=True).get_structure(pdb_path.stem, str(pdb_path))
    by_chain: dict[str, list] = {}
    used_by_chain: dict[str, list] = {}
    for model in structure:
        for chain in model:
            if chain_id is not None and chain.id != chain_id:
                continue
            for res in chain:
                if res.get_resname().strip() in resnames and res.id[0] != " ":
                    by_chain.setdefault(chain.id, [])
                    used_by_chain.setdefault(chain.id, [])
                    for atom in res.get_atoms():
                        if atom.element == "H":
                            continue
                        by_chain[chain.id].append(atom.coord.copy())
                        used_by_chain[chain.id].append(
                            {
                                "chain": chain.id,
                                "resname": res.get_resname().strip(),
                                "resi": res.id[1],
                                "atom": atom.get_name(),
                            }
                        )
    if not by_chain:
        raise SystemExit(f"No ligand atoms for {resnames} in {pdb_path}")
    # pick chain with most ligand atoms (one biological copy)
    best = max(by_chain.keys(), key=lambda c: len(by_chain[c]))
    return np.asarray(by_chain[best], float), used_by_chain[best], best


def write_protein_pdb(src: Path, dest: Path) -> int:
    structure = PDBParser(QUIET=True).get_structure(src.stem, str(src))
    # keep first model only
    models = list(structure.get_models())
    for m in models[1:]:
        structure.detach_child(m.id)
    io = PDBIO()
    io.set_structure(structure)
    dest.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dest), ProteinSelect())
    n = sum(1 for l in dest.read_text().splitlines() if l.startswith("ATOM"))
    return n


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    manifest = {"receptors": {}, "notes": [
        "Primary enrichment receptor: 4U31 (Sco GlgEI-V279S + MCP).",
        "Box centered on crystallographic inhibitor/substrate atoms.",
        "Protein-only PDB written; convert to PDBQT with Open Babel (-xr) before Vina.",
        "No protonation enumeration / no MD refinement in this scaffold.",
    ]}
    for pid, ligs in POCKET_LIGANDS.items():
        src = RAW / f"{pid}.pdb"
        if not src.exists():
            raise SystemExit(f"Missing {src}; run download_structures.py")
        dest = OUT / f"{pid}_protein.pdb"
        n_atoms = write_protein_pdb(src, dest)
        prefer = {"4U31": "C", "4U2Y": None, "4U33": None, "4U3C": None}.get(pid)
        coords, used, chain_used = ligand_coords(src, ligs, chain_id=prefer)
        # For maltose/maltohexaose, keep only a compact cluster around first GLC centroid
        if pid in ("4U33", "4U3C") and len(coords) > 50:
            seed = coords[:12].mean(axis=0)
            d = np.linalg.norm(coords - seed, axis=1)
            coords = coords[d <= 12.0]
        center = coords.mean(axis=0)
        mins, maxs = coords.min(axis=0), coords.max(axis=0)
        pad = 8.0
        size = np.maximum((maxs - mins) + 2 * pad, 22.0)
        # Cap pathological boxes
        size = np.minimum(size, 30.0)
        roles = {
            "4U31": "primary_VS_receptor_Sco_GlgEI_V279S_MCP",
            "4U2Y": "Sco_GlgEI_V279S_DDGIM_RZM",
            "4U33": "Mtb_GlgE_maltose_crosscheck",
            "4U3C": "Mtb_GlgE_maltohexaose_crosscheck",
        }
        entry = {
            "pdb_id": pid,
            "protein_pdb": str(dest.relative_to(ROOT)),
            "n_protein_atoms": n_atoms,
            "pocket_ligands": ligs,
            "n_ligand_atoms": int(len(coords)),
            "center_xyz": [round(float(x), 3) for x in center],
            "box_size": [round(float(x), 3) for x in size],
            "box_chain": chain_used,
            "ligand_atom_sample": used[:8],
            "role": roles[pid],
        }
        manifest["receptors"][pid] = entry
        rows.append(
            {
                "pdb_id": pid,
                "role": entry["role"],
                "center_x": entry["center_xyz"][0],
                "center_y": entry["center_xyz"][1],
                "center_z": entry["center_xyz"][2],
                "size_x": entry["box_size"][0],
                "size_y": entry["box_size"][1],
                "size_z": entry["box_size"][2],
                "protein_pdb": entry["protein_pdb"],
            }
        )
        print(pid, entry["role"], "center", entry["center_xyz"], "box", entry["box_size"])

    (OUT / "receptor_boxes.json").write_text(json.dumps(manifest, indent=2) + "\n")
    with (OUT / "receptor_boxes.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("Wrote", OUT / "receptor_boxes.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
