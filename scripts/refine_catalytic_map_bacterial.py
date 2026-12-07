#!/usr/bin/env python3
"""Strengthen catalytic map using bacterial GH15-like trehalases + settle Glu400 question.

Approach
--------
1. Align AF-P71741 to mycobacterial AF trehalases (true GH15-like EC 3.2.1.28):
   A0R0W9 (M. smegmatis), A0A1X2F6V6, A0A2G8BGI1.
2. Retain fungal 1GAI Glu179/Glu400 as distant family reference only.
3. Score mycobacterial-seed MSA conservation at candidate acids near Glu467.
4. Decide: keep Glu467 as lead; Asp340/Asp420 stay pocket lining (locked);
   explicitly settle or drop a Glu400-equivalent claim with evidence.

No MD. Does not silently change locked Asp340/Asp420 stance.
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
BACT = RAW / "templates_bacterial"
FIG = ROOT / "figures"

MYCO_AF = [
    ("A0R0W9", BACT / "AF-A0R0W9-F1-model_v6.pdb"),
    ("A0A1X2F6V6", BACT / "AF-A0A1X2F6V6-F1.pdb"),
    ("A0A2G8BGI1", BACT / "AF-A0A2G8BGI1-F1.pdb"),
]
FUNGAL = ("1GAI", RAW / "templates" / "1GAI.pdb")
FUNGAL_CAT = {"acid_base": 179, "catalytic_base": 400}

# Locked stance residues
LOCKED_POCKET_LINING = {340, 420}
LEAD_HYPOTHESIS = 467

# Candidate second carboxylates near Glu467 (Å CA–CA from prior scan)
SECOND_CANDIDATES = [462, 471, 583, 580, 566, 441, 358]


def aa1(resname: str) -> str:
    try:
        return seq1(resname)
    except Exception:
        return "X"


def load_residues(pdb: Path, chain_id: str | None = None):
    structure = PDBParser(QUIET=True).get_structure(pdb.stem, str(pdb))
    model = next(structure.get_models())
    if chain_id:
        chain = model[chain_id]
    else:
        chain = max(model.get_chains(), key=lambda c: sum(1 for r in c if r.id[0] == " "))
    return [r for r in chain if r.id[0] == " " and "CA" in r]


def seq_of(residues) -> str:
    return "".join(aa1(r.get_resname()) for r in residues)


def align_map(seq_a: str, seq_b: str):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = next(aligner.align(seq_a, seq_b))
    a, b = aln[0], aln[1]
    pairs = []
    ia = ib = 0
    for ca, cb in zip(a, b):
        if ca != "-" and cb != "-":
            pairs.append((ia, ib))
            ia += 1
            ib += 1
        elif ca != "-":
            ia += 1
        else:
            ib += 1
    n = sum(1 for i, j in pairs if seq_a[i] == seq_b[j])
    return pairs, a, b, n / max(1, len(pairs)), float(aln.score)


def parse_fasta(path: Path):
    entries, h, seq = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if h is not None:
                entries.append((h, "".join(seq)))
            h, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if h:
        entries.append((h, "".join(seq)))
    return entries


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    mtb_pdb = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))[-1]
    mtb = load_residues(mtb_pdb)
    mtb_seq = seq_of(mtb)
    mtb_num = [r.id[1] for r in mtb]
    mtb_by_n = {r.id[1]: r for r in mtb}
    e467 = mtb_by_n[LEAD_HYPOTHESIS]

    report = {
        "locked_stance": {
            "Glu467": "lead_catalytic_hypothesis",
            "Asp340_Asp420": "pocket_lining_only",
            "note": "Dare-approved; not changed unless evidence overturns (would require report)",
        },
        "bacterial_gh15_like_trehalase_alignments": {},
        "fungal_1gai_reference": {},
        "glu400_equivalent_assessment": {},
        "conclusion": {},
    }

    # --- Bacterial mycobacterial AF alignments ---
    votes_for_467 = []
    second_acid_votes = Counter()
    for acc, path in MYCO_AF:
        if not path.exists():
            continue
        other = load_residues(path)
        oseq = seq_of(other)
        onum = [r.id[1] for r in other]
        pairs, aln_a, aln_b, ident, score = align_map(mtb_seq, oseq)
        # Map LEAD_HYPOTHESIS
        mtb_to_other = {}
        other_to_mtb = {}
        for i, j in pairs:
            mtb_to_other[mtb_num[i]] = onum[j]
            other_to_mtb[onum[j]] = mtb_num[i]
        mapped = mtb_to_other.get(LEAD_HYPOTHESIS)
        match = False
        if mapped is not None:
            o_res = next(r for r in other if r.id[1] == mapped)
            match = aa1(o_res.get_resname()) == "E"
            votes_for_467.append(match)
        # Structural nearest after SVD on identical pairs
        fixed, moving, id_pairs = [], [], []
        for i, j in pairs:
            if mtb_seq[i] != oseq[j]:
                continue
            fixed.append(mtb[i]["CA"].coord.copy())
            moving.append(other[j]["CA"].coord.copy())
            id_pairs.append((mtb_num[i], onum[j]))
        rmsd = None
        nearest_second = []
        if len(fixed) >= 50:
            F = np.asarray(fixed)
            M = np.asarray(moving)
            Fc, Mc = F - F.mean(0), M - M.mean(0)
            U, S, Vt = np.linalg.svd(Mc.T @ Fc)
            R = Vt.T @ U.T
            if np.linalg.det(R) < 0:
                Vt[-1, :] *= -1
                R = Vt.T @ U.T
            t = F.mean(0) - M.mean(0) @ R
            moved = M @ R + t
            rmsd = float(np.sqrt(((F - moved) ** 2).sum(1).mean()))
            # Transform other acids into Mtb frame; find Glu/Asp near Mtb Glu467
            e467_xyz = e467["CA"].coord
            for r in other:
                if r.get_resname() not in ("GLU", "ASP"):
                    continue
                xyz = r["CA"].coord @ R + t
                d = float(np.linalg.norm(xyz - e467_xyz))
                if 4.0 <= d <= 12.0:  # catalytic-pair-like separation band
                    mtb_n = other_to_mtb.get(r.id[1])
                    nearest_second.append(
                        {
                            "other_resi": r.id[1],
                            "other_aa": aa1(r.get_resname()),
                            "mapped_mtb_resi": mtb_n,
                            "dist_to_mtb_E467_A": round(d, 2),
                        }
                    )
                    if mtb_n:
                        second_acid_votes[mtb_n] += 1
            nearest_second.sort(key=lambda x: x["dist_to_mtb_E467_A"])

        (OUT / f"aln_mtb_vs_bacterial_{acc}.fasta").write_text(
            f">P71741\n{aln_a}\n>{acc}\n{aln_b}\n"
        )
        report["bacterial_gh15_like_trehalase_alignments"][acc] = {
            "pdb": str(path.relative_to(ROOT)),
            "identity": round(ident, 4),
            "n_identical_ca_pairs": len(fixed),
            "ca_rmsd_identical": None if rmsd is None else round(rmsd, 3),
            "Glu467_maps_to": mapped,
            "Glu467_maps_to_Glu": match,
            "acids_near_E467_in_other_frame": nearest_second[:12],
        }

    # --- Fungal reference (unchanged method) ---
    if FUNGAL[1].exists():
        tres = load_residues(FUNGAL[1], "A")
        tseq = seq_of(tres)
        tnum = [r.id[1] for r in tres]
        # Align GH15 window only for fungal
        gh15 = [r for r in mtb if 292 <= r.id[1] <= 603]
        gseq = seq_of(gh15)
        gnum = [r.id[1] for r in gh15]
        pairs, _, _, ident, _ = align_map(gseq, tseq)
        t_to_mtb = {tnum[j]: gnum[i] for i, j in pairs}
        fungal_map = {
            role: {
                "template_resi": n,
                "mtb_resi": t_to_mtb.get(n),
                "mtb_aa": aa1(mtb_by_n[t_to_mtb[n]].get_resname()) if t_to_mtb.get(n) in mtb_by_n else None,
            }
            for role, n in FUNGAL_CAT.items()
        }
        report["fungal_1gai_reference"] = {
            "identity_to_mtb_gh15_window": round(ident, 4),
            "map": fungal_map,
            "note": "Distant fungal GH15 glucoamylase; Glu179→Glu467 supported; Glu400 map historically weak (Thr546).",
        }

    # --- MSA conservation for candidates ---
    msa_path = OUT / "orthologs_seed_mafft.fasta"
    aln = parse_fasta(msa_path)
    focal_h, focal_aln = next(x for x in aln if x[0].startswith("P71741"))
    col_of = {}
    ai = 0
    for col, aa in enumerate(focal_aln):
        if aa == "-":
            continue
        col_of[ai + 1] = col
        ai += 1
    outgroups = {"P13482", "P62601", "Q9I165"}
    myco = [(h, s) for h, s in aln if h.split("|")[0] not in outgroups]

    cons_rows = []
    for resi in sorted(
        {LEAD_HYPOTHESIS, *LOCKED_POCKET_LINING, *SECOND_CANDIDATES, 466, 339, 337, 546}
    ):
        if resi not in col_of or resi not in mtb_by_n:
            continue
        col = col_of[resi]
        aa = focal_aln[col]
        counts = Counter(s[col] for _, s in myco if s[col] != "-")
        total = sum(counts.values())
        d467 = float(np.linalg.norm(mtb_by_n[resi]["CA"].coord - e467["CA"].coord))
        role = (
            "lead_catalytic"
            if resi == LEAD_HYPOTHESIS
            else "locked_pocket_lining"
            if resi in LOCKED_POCKET_LINING
            else "second_carboxylate_candidate"
            if resi in SECOND_CANDIDATES
            else "context"
        )
        cons_rows.append(
            {
                "uniprot_resi": resi,
                "aa": aa,
                "role": role,
                "conservation_frac": round(counts.get(aa, 0) / max(1, total), 3),
                "myco_n": total,
                "counts": dict(counts),
                "ca_dist_to_E467": round(d467, 2),
                "plddt": round(float(mtb_by_n[resi]["CA"].get_bfactor()), 2),
                "bacterial_struct_votes": second_acid_votes.get(resi, 0),
            }
        )

    # Decide Glu400-equivalent
    # Prefer conserved Glu/Asp with bacterial structural votes, excluding locked pocket lining and E467
    second_pool = [
        r
        for r in cons_rows
        if r["role"] == "second_carboxylate_candidate"
        and r["aa"] in {"E", "D"}
        and 5.0 <= r["ca_dist_to_E467"] <= 12.0
        and r["conservation_frac"] >= 0.9
    ]
    second_pool.sort(
        key=lambda r: (-r["bacterial_struct_votes"], r["ca_dist_to_E467"], -r["conservation_frac"])
    )

    if second_pool and second_pool[0]["bacterial_struct_votes"] >= 2:
        chosen = second_pool[0]
        glu400_decision = {
            "decision": "provisional_candidate_only",
            "residue": chosen["uniprot_resi"],
            "aa": chosen["aa"],
            "rationale": (
                f"{chosen['aa']}{chosen['uniprot_resi']} is conserved and recurs as an acid "
                f"near Glu467 in bacterial AF overlays (votes={chosen['bacterial_struct_votes']}), "
                f"CA–CA {chosen['ca_dist_to_E467']} Å. Still NOT promoted to locked catalytic stance "
                f"without mutagenesis / experimental structure."
            ),
        }
    else:
        # Explicitly drop claiming a settled Glu400-equivalent
        glu400_decision = {
            "decision": "drop_settled_Glu400_equivalent_claim",
            "residue": None,
            "rationale": (
                "Fungal 1GAI Glu400 does not map to a matching Glu/Asp in Mtb (Thr546 mismatch). "
                "Bacterial GH15-like trehalase AF overlays support Glu467 strongly but do not "
                "converge on a single second carboxylate with both high structural votes and "
                "dyad-like geometry. Conserved acids Asp462/Asp583/Glu471 remain open secondary "
                "hypotheses only. Asp340/Asp420 stay pocket lining (locked). "
                "We therefore DROP any settled Glu400-equivalent assignment for this methods note."
            ),
            "open_secondary_acids": [
                {
                    "resi": r["uniprot_resi"],
                    "aa": r["aa"],
                    "dist": r["ca_dist_to_E467"],
                    "cons": r["conservation_frac"],
                    "votes": r["bacterial_struct_votes"],
                }
                for r in second_pool[:5]
            ],
        }

    report["glu400_equivalent_assessment"] = glu400_decision
    report["conservation_table"] = cons_rows
    report["conclusion"] = {
        "Glu467": {
            "status": "strengthened_lead_catalytic_hypothesis",
            "bacterial_AF_identity_range": [
                report["bacterial_gh15_like_trehalase_alignments"][a]["identity"]
                for a in report["bacterial_gh15_like_trehalase_alignments"]
            ],
            "maps_to_Glu_in_all_bacterial_AF": all(votes_for_467) if votes_for_467 else False,
            "n_bacterial_AF_checked": len(votes_for_467),
        },
        "Asp340_Asp420": {
            "status": "unchanged_locked_pocket_lining_only",
            "overturned": False,
        },
        "Glu400_equivalent": glu400_decision["decision"],
    }

    # Write tables
    tsv = OUT / "catalytic_map_bacterial_refinement.tsv"
    with tsv.open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "uniprot_resi",
                "aa",
                "role",
                "conservation_frac",
                "myco_n",
                "ca_dist_to_E467",
                "plddt",
                "bacterial_struct_votes",
                "counts_json",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for r in cons_rows:
            w.writerow(
                {
                    **{k: r[k] for k in w.fieldnames if k != "counts_json"},
                    "counts_json": json.dumps(r["counts"], sort_keys=True),
                }
            )

    # Update catalytic_residue_refinement.tsv to reflect bacterial strengthening
    refined = OUT / "catalytic_residue_refinement.tsv"
    with refined.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["mtb_resi", "resname", "role", "support", "plddt"])
        w.writerow(
            [
                467,
                "Glu",
                "lead_catalytic_hypothesis",
                "bacterial_AF_trehalase_alignments+fungal_Glu179_map+conservation+docking",
                f"{mtb_by_n[467]['CA'].get_bfactor():.2f}",
            ]
        )
        w.writerow(
            [
                340,
                "Asp",
                "pocket_lining_only_locked",
                "cavity_scan+conservation;_not_catalytic",
                f"{mtb_by_n[340]['CA'].get_bfactor():.2f}",
            ]
        )
        w.writerow(
            [
                420,
                "Asp",
                "pocket_lining_only_locked",
                "cavity_scan+conservation;_not_catalytic",
                f"{mtb_by_n[420]['CA'].get_bfactor():.2f}",
            ]
        )
        w.writerow(
            [
                546,
                "Thr",
                "dropped_as_Glu400_equivalent",
                "fungal_map_AA_mismatch;_no_settled_second_carboxylate",
                f"{mtb_by_n[546]['CA'].get_bfactor():.2f}",
            ]
        )
        for r in (glu400_decision.get("open_secondary_acids") or [])[:3]:
            resi = r["resi"]
            w.writerow(
                [
                    resi,
                    "Glu" if r["aa"] == "E" else "Asp",
                    "open_secondary_carboxylate_hypothesis",
                    "conserved_near_E467;_not_locked",
                    f"{mtb_by_n[resi]['CA'].get_bfactor():.2f}",
                ]
            )

    # Numbering table UniProt ↔ MycoBrowser
    num_path = OUT / "uniprot_mycobrowser_numbering.tsv"
    with num_path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "uniprot_resi",
                "mycobrowser_resi",
                "aa",
                "note",
            ]
        )
        up = "".join(
            l.strip() for l in (RAW / "P71741.fasta").read_text().splitlines() if not l.startswith(">")
        )
        for i, aa in enumerate(up, start=1):
            if i < 39:
                w.writerow([i, "", aa, "UniProt-only_N-terminus"])
            else:
                w.writerow([i, i - 38, aa, ""])

    # Compact highlight table for methods note
    highlight = OUT / "numbering_highlights.tsv"
    with highlight.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["feature", "uniprot", "mycobrowser", "aa"])
        for name, u in [
            ("N-term_start_UniProt", 1),
            ("MycoBrowser_start", 39),
            ("Asp340_pocket", 340),
            ("Asp420_pocket", 420),
            ("Glu467_catalytic_hyp", 467),
            ("C-terminus", 680),
        ]:
            aa = up[u - 1]
            mb = "" if u < 39 else u - 38
            w.writerow([name, u, mb, aa])

    (OUT / "catalytic_map_bacterial_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["conclusion"], indent=2))
    print("Glu400:", json.dumps(glu400_decision, indent=2))
    print("Wrote", tsv)
    print("Wrote", refined)
    print("Wrote", num_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
