#!/usr/bin/env python3
"""Align AF-P71741 to GH15 glucoamylase templates; map catalytic Glu179/Glu400.

Templates (experimental GH15 / PF00723): 1GAI, 1AGM, 1DOG, 1AYX (Aspergillus
glucoamylase family). Catalytic pair in mature-chain PDB numbering is Glu179
(acid/base) + Glu400 (catalytic base) — see 1GAI SITE records.

Method: pairwise global alignment of GH15-window sequences → CA superimpose on
aligned high-identity columns → report Mtb residues structurally nearest to
template catalytic CAs, and whether Asp340/Asp420 coincide.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TDIR = RAW / "templates"
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"

# PDB mature-chain catalytic residues (1GAI SITE SB1)
TEMPLATE_CATALYTIC = {
    "acid_base": 179,  # Glu
    "catalytic_base": 400,  # Glu
}
# Additional SB1 lining for context
TEMPLATE_POCKET = [54, 55, 121, 177, 178, 179, 180, 305, 400]

GH15_MTB = (292, 603)
TEMPLATES = ["1GAI", "1AGM", "1DOG", "1AYX"]


def aa3_to_1(resname: str) -> str:
    try:
        return seq1(resname)
    except Exception:
        return "X"


def load_chain_residues(pdb_path: Path, chain_id: str | None = None):
    structure = PDBParser(QUIET=True).get_structure(pdb_path.stem, str(pdb_path))
    model = next(structure.get_models())
    if chain_id is None:
        # pick longest polymer chain
        chains = list(model.get_chains())
        chain = max(chains, key=lambda c: sum(1 for r in c if r.id[0] == " "))
    else:
        chain = model[chain_id]
    residues = []
    for res in chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        residues.append(res)
    return residues


def residues_to_seq(residues) -> str:
    return "".join(aa3_to_1(r.get_resname()) for r in residues)


def window_residues(residues, start: int, end: int):
    return [r for r in residues if start <= r.id[1] <= end]


def align_and_map(seq_a: str, seq_b: str):
    """Return list of (idx_a or None, idx_b or None) for alignment columns."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = next(aligner.align(seq_a, seq_b))
    a = aln[0]
    b = aln[1]
    pairs = []
    ia = ib = 0
    for ca, cb in zip(a, b):
        if ca != "-" and cb != "-":
            pairs.append((ia, ib))
            ia += 1
            ib += 1
        elif ca != "-":
            pairs.append((ia, None))
            ia += 1
        else:
            pairs.append((None, ib))
            ib += 1
    identity = sum(
        1 for i, j in pairs if i is not None and j is not None and seq_a[i] == seq_b[j]
    )
    n_aligned = sum(1 for i, j in pairs if i is not None and j is not None)
    return pairs, a, b, identity / max(1, n_aligned), n_aligned, float(aln.score)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    af_pdb = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))[-1]
    mtb_all = load_chain_residues(af_pdb)
    mtb_gh15 = window_residues(mtb_all, GH15_MTB[0], GH15_MTB[1])
    mtb_seq_full = residues_to_seq(mtb_all)
    mtb_seq_gh15 = residues_to_seq(mtb_gh15)
    mtb_resnum = [r.id[1] for r in mtb_gh15]

    results = {
        "query": {
            "pdb": str(af_pdb.relative_to(ROOT)),
            "gh15_window": list(GH15_MTB),
            "gh15_length": len(mtb_gh15),
        },
        "template_catalytic_reference": {
            "source": "1GAI SITE SB1 (D-gluco-dihydroacarbose complex)",
            "Glu179": "acid/base (classic GH15)",
            "Glu400": "catalytic base",
            "uniprot_note": (
                "UniProt AMYG entries list active sites at 200/203 (full precursor "
                "numbering); PDB mature-chain catalytic pair is Glu179/Glu400."
            ),
        },
        "templates": {},
        "consensus_mtb_catalytic_map": {},
        "asp340_asp420_assessment": {},
    }

    mapped_votes: dict[str, list] = {"acid_base": [], "catalytic_base": []}
    pocket_map_rows = []

    for tid in TEMPLATES:
        path = TDIR / f"{tid}.pdb"
        if not path.exists():
            continue
        tres = load_chain_residues(path, "A" if tid != "SKIP" else None)
        # Prefer chain A if present with enough residues
        try:
            tres_a = load_chain_residues(path, "A")
            if len(tres_a) >= 200:
                tres = tres_a
        except Exception:
            pass
        tseq = residues_to_seq(tres)
        tnum = [r.id[1] for r in tres]

        # Align full template catalytic domain vs Mtb GH15 window
        pairs, aln_a, aln_b, ident, n_aln, score = align_and_map(mtb_seq_gh15, tseq)

        # Map template residue number -> Mtb residue number via alignment
        t_to_mtb = {}
        for i, j in pairs:
            if i is None or j is None:
                continue
            t_to_mtb[tnum[j]] = mtb_resnum[i]

        cat_map = {}
        for role, tres_n in TEMPLATE_CATALYTIC.items():
            mtb_n = t_to_mtb.get(tres_n)
            if mtb_n is None:
                cat_map[role] = {"template_resi": tres_n, "mtb_resi": None, "note": "unaligned"}
                continue
            mtb_res = next(r for r in mtb_gh15 if r.id[1] == mtb_n)
            t_res = next(r for r in tres if r.id[1] == tres_n)
            cat_map[role] = {
                "template_resi": tres_n,
                "template_resname": t_res.get_resname().title(),
                "mtb_resi": mtb_n,
                "mtb_resname": mtb_res.get_resname().title(),
                "match_aa": aa3_to_1(mtb_res.get_resname()) == aa3_to_1(t_res.get_resname()),
            }
            mapped_votes[role].append(mtb_n)

        # Structural superimpose on matched CA pairs with identical AA (or all matched)
        mtb_atoms, t_atoms = [], []
        matched_pairs = []
        for i, j in pairs:
            if i is None or j is None:
                continue
            if aa3_to_1(mtb_gh15[i].get_resname()) != aa3_to_1(tres[j].get_resname()):
                continue
            mtb_atoms.append(mtb_gh15[i]["CA"])
            t_atoms.append(tres[j]["CA"])
            matched_pairs.append((mtb_resnum[i], tnum[j]))
        rmsd = None
        if len(mtb_atoms) >= 30:
            # Copy coords for template into a movable set via Superimposer
            # Superimposer mutates mobile atoms — work on a structure copy by applying rotation to catalytic coords only
            sup = Superimposer()
            # Use fixed=mtb, mobile=template for reporting RMSD of fit
            # But we want template catalytic positions in Mtb frame: fix template? 
            # Better: fix Mtb, move template.
            # Bio.PDB Superimposer: set_atoms(fixed, moving) moves the moving atoms in-place.
            # To avoid mutating shared objects incorrectly across loops, compute RMSD via SVD without mutating:
            fixed = np.array([a.coord for a in mtb_atoms])
            moving = np.array([a.coord for a in t_atoms])
            fixed_c = fixed - fixed.mean(0)
            moving_c = moving - moving.mean(0)
            H = moving_c.T @ fixed_c
            U, S, Vt = np.linalg.svd(H)
            R = Vt.T @ U.T
            if np.linalg.det(R) < 0:
                Vt[-1, :] *= -1
                R = Vt.T @ U.T
            tvec = fixed.mean(0) - moving.mean(0) @ R
            moved = moving @ R + tvec
            rmsd = float(np.sqrt(((fixed - moved) ** 2).sum(axis=1).mean()))

            # Transform template catalytic CAs into Mtb frame; find nearest Mtb CA
            def xform(coord):
                return coord @ R + tvec

            structural_nearest = {}
            for role, tres_n in TEMPLATE_CATALYTIC.items():
                t_res = next(r for r in tres if r.id[1] == tres_n)
                target = xform(t_res["CA"].coord.copy())
                best = None
                best_d = 1e9
                for r in mtb_gh15:
                    d = float(np.linalg.norm(r["CA"].coord - target))
                    if d < best_d:
                        best_d = d
                        best = r
                structural_nearest[role] = {
                    "template_resi": tres_n,
                    "nearest_mtb_resi": best.id[1],
                    "nearest_mtb_resname": best.get_resname().title(),
                    "distance_A": round(best_d, 2),
                    "sequence_mapped_mtb": cat_map[role].get("mtb_resi"),
                }
                mapped_votes[role].append(best.id[1])
        else:
            structural_nearest = {}

        # Pocket lining template -> Mtb
        for pn in TEMPLATE_POCKET:
            pocket_map_rows.append(
                {
                    "template": tid,
                    "template_resi": pn,
                    "mtb_resi_seqmap": t_to_mtb.get(pn, ""),
                    "identity": round(ident, 3),
                }
            )

        results["templates"][tid] = {
            "n_template_residues": len(tres),
            "sequence_identity_to_mtb_gh15": round(ident, 4),
            "n_aligned_columns": n_aln,
            "n_identical_ca_pairs_for_rmsd": len(mtb_atoms),
            "ca_rmsd_identical_pairs": None if rmsd is None else round(rmsd, 3),
            "catalytic_sequence_map": cat_map,
            "catalytic_structural_nearest": structural_nearest,
        }

        # Write pairwise alignment fasta snippet
        aln_path = OUT / f"aln_mtb_gh15_vs_{tid}.fasta"
        aln_path.write_text(
            f">P71741_GH15_{GH15_MTB[0]}_{GH15_MTB[1]}\n{aln_a}\n>{tid}_chain\n{aln_b}\n"
        )

    # Consensus: mode of mapped residues
    def mode(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return None
        return max(set(vals), key=vals.count)

    consensus = {
        "acid_base_mtb": mode(mapped_votes["acid_base"]),
        "catalytic_base_mtb": mode(mapped_votes["catalytic_base"]),
    }
    # Lookup names
    name_of = {r.id[1]: r.get_resname().title() for r in mtb_all}
    for k in list(consensus.keys()):
        resi = consensus[k]
        consensus[f"{k}_resname"] = name_of.get(resi)
    results["consensus_mtb_catalytic_map"] = consensus

    # Assess Asp340 / Asp420
    def dist_to(resi_a, resi_b):
        if resi_a is None or resi_b is None:
            return None
        ra = next(r for r in mtb_all if r.id[1] == resi_a)
        rb = next(r for r in mtb_all if r.id[1] == resi_b)
        return float(np.linalg.norm(ra["CA"].coord - rb["CA"].coord))

    ab = consensus["acid_base_mtb"]
    cb = consensus["catalytic_base_mtb"]
    assessment = {
        "prior_candidates": [340, 420],
        "gh15_mapped_acid_base": ab,
        "gh15_mapped_catalytic_base": cb,
        "Asp340_vs_mapped": {
            "dist_to_acid_base_CA": None if ab is None else round(dist_to(340, ab), 2),
            "dist_to_catalytic_base_CA": None if cb is None else round(dist_to(340, cb), 2),
            "is_mapped_catalytic": 340 in {ab, cb},
        },
        "Asp420_vs_mapped": {
            "dist_to_acid_base_CA": None if ab is None else round(dist_to(420, ab), 2),
            "dist_to_catalytic_base_CA": None if cb is None else round(dist_to(420, cb), 2),
            "is_mapped_catalytic": 420 in {ab, cb},
        },
        "conclusion": "",
    }
    # Build conclusion text
    parts = []
    if ab:
        parts.append(
            f"Sequence/structure mapping from GH15 templates places the Glu179-equivalent "
            f"near Mtb {name_of.get(ab)}{ab}."
        )
    if cb:
        parts.append(
            f"Glu400-equivalent maps near Mtb {name_of.get(cb)}{cb}."
        )
    for cand in (340, 420):
        hit = cand in {ab, cb}
        parts.append(
            f"Asp{cand} {'IS' if hit else 'is NOT'} the direct GH15 catalytic map; "
            f"CA distances to mapped sites: "
            f"acid/base={assessment[f'Asp{cand}_vs_mapped']['dist_to_acid_base_CA']}, "
            f"cat.base={assessment[f'Asp{cand}_vs_mapped']['dist_to_catalytic_base_CA']} Å."
        )
    parts.append(
        "Asp340/Asp420 remain pocket-lining acidic residues of interest for docking "
        "contacts but should not be labeled catalytic without matching the GH15 map "
        "(or experimental mutagenesis)."
    )
    assessment["conclusion"] = " ".join(parts)
    results["asp340_asp420_assessment"] = assessment

    # Refined residue table
    refined_path = OUT / "catalytic_residue_refinement.tsv"
    with refined_path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "mtb_resi",
                "resname",
                "role",
                "support",
                "plddt",
            ]
        )
        plddt = {}
        for r in mtb_all:
            plddt[r.id[1]] = float(r["CA"].get_bfactor())
        if ab:
            w.writerow([ab, name_of[ab], "GH15_Glu179_equivalent", "template_map_consensus", f"{plddt[ab]:.2f}"])
        if cb:
            w.writerow([cb, name_of[cb], "GH15_Glu400_equivalent", "template_map_consensus", f"{plddt[cb]:.2f}"])
        w.writerow([340, "Asp", "pocket_lining_acidic", "grid_pocket_scan", f"{plddt[340]:.2f}"])
        w.writerow([420, "Asp", "pocket_lining_acidic", "grid_pocket_scan", f"{plddt[420]:.2f}"])
        for extra in [339, 337, 466, 305 if False else 334]:
            if extra in plddt:
                w.writerow([extra, name_of.get(extra, "?"), "pocket_context", "pocket_scan/GH15_SB1_analog", f"{plddt[extra]:.2f}"])

    with (OUT / "template_pocket_residue_map.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["template", "template_resi", "mtb_resi_seqmap", "identity"])
        w.writeheader()
        w.writerows(pocket_map_rows)

    (OUT / "gh15_template_alignment.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps({
        "consensus": consensus,
        "assessment_summary": {
            "Asp340_is_mapped": assessment["Asp340_vs_mapped"]["is_mapped_catalytic"],
            "Asp420_is_mapped": assessment["Asp420_vs_mapped"]["is_mapped_catalytic"],
            "dists_340": assessment["Asp340_vs_mapped"],
            "dists_420": assessment["Asp420_vs_mapped"],
        },
        "templates": {k: {
            "identity": v["sequence_identity_to_mtb_gh15"],
            "rmsd": v["ca_rmsd_identical_pairs"],
            "seq_map": v["catalytic_sequence_map"],
            "struct": v["catalytic_structural_nearest"],
        } for k, v in results["templates"].items()},
    }, indent=2))
    print("Wrote", OUT / "gh15_template_alignment.json")
    print("Wrote", refined_path)
    print(assessment["conclusion"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
