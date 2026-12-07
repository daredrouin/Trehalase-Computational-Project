#!/usr/bin/env python3
"""MAFFT align seed orthologs + IQ-TREE phylogeny; score pocket residue conservation."""

from __future__ import annotations

import csv
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"
RAW = ROOT / "data" / "raw"

# Focal residues to score on MSA (UniProt P71741 numbering)
DEFAULT_FOCAL = [337, 339, 340, 341, 342, 420, 424, 466]


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    entries, h, seq = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if h is not None:
                entries.append((h, "".join(seq)))
            h, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if h is not None:
        entries.append((h, "".join(seq)))
    return entries


def accession(header: str) -> str:
    m = re.match(r"(?:sp|tr)\|(\w+)\|", header)
    if m:
        return m.group(1)
    return header.split()[0]


def short_label(header: str) -> str:
    acc = accession(header)
    gn = re.search(r"GN=(\S+)", header)
    os = re.search(r"OS=(.+?) OX=", header)
    org = (os.group(1).split()[0][0] + ". " + " ".join(os.group(1).split()[1:2])) if os else ""
    gene = gn.group(1) if gn else ""
    return f"{acc}|{gene}|{org}".strip("|")


def run_mafft(infile: Path, outfile: Path) -> None:
    cmd = ["mafft", "--auto", "--thread", "2", str(infile)]
    print("RUN", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    outfile.write_text(r.stdout)
    if r.stderr:
        (OUT / "mafft.log").write_text(r.stderr)


def run_iqtree(msa: Path, prefix: Path) -> None:
    cmd = [
        "iqtree2",
        "-s",
        str(msa),
        "-m",
        "MFP",
        "-B",
        "1000",
        "-T",
        "AUTO",
        "--prefix",
        str(prefix),
        "-redo",
    ]
    print("RUN", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    (OUT / "iqtree.log").write_text(r.stdout + "\n" + r.stderr)
    if r.returncode != 0:
        raise SystemExit(f"IQ-TREE failed:\n{r.stderr[-2000:]}")


def build_msa_index(focal_seq: str, aln_seq: str) -> dict[int, int]:
    """Map ungapped residue index (0-based) -> alignment column."""
    mapping = {}
    ai = 0
    for col, aa in enumerate(aln_seq):
        if aa == "-":
            continue
        mapping[ai] = col
        ai += 1
    assert "".join(a for a in aln_seq if a != "-") == focal_seq.replace("-", "")
    return mapping


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    seed = OUT / "orthologs_seed.fasta"
    if not seed.exists():
        seed = RAW / "orthologs_seed.fasta"

    # Rewrite FASTA with short labels for tree readability
    entries = parse_fasta(seed)
    labeled = OUT / "orthologs_seed_labeled.fasta"
    with labeled.open("w") as fh:
        for h, s in entries:
            fh.write(f">{short_label(h)}\n")
            fh.write("\n".join(s[i : i + 70] for i in range(0, len(s), 70)) + "\n")

    msa_path = OUT / "orthologs_seed_mafft.fasta"
    run_mafft(labeled, msa_path)

    prefix = OUT / "orthologs_seed_iqtree"
    run_iqtree(msa_path, prefix)

    aln = parse_fasta(msa_path)
    # Find P71741
    focal_h, focal_aln = next(x for x in aln if x[0].startswith("P71741"))
    focal_ungapped = "".join(a for a in focal_aln if a != "-")
    # Load true UniProt sequence to get numbering
    up = "".join(
        l.strip()
        for l in (RAW / "P71741.fasta").read_text().splitlines()
        if not l.startswith(">")
    )
    if focal_ungapped != up:
        # allow labeled fasta may match
        print("WARN: aligned focal ungapped length", len(focal_ungapped), "uniprot", len(up))

    col_of = {}
    ai = 0
    for col, aa in enumerate(focal_aln):
        if aa == "-":
            continue
        # UniProt 1-based residue = ai+1 if sequences match start
        col_of[ai + 1] = col
        ai += 1

    # Load refined catalytic list if present
    focal = list(DEFAULT_FOCAL)
    refined = OUT / "catalytic_residue_refinement.tsv"
    if refined.exists():
        for row in csv.DictReader(refined.open(), delimiter="\t"):
            try:
                focal.append(int(row["mtb_resi"]))
            except Exception:
                pass
    focal = sorted(set(focal))

    # Mycobacterial-only conservation (exclude outgroups)
    outgroups = {"P13482", "P62601", "Q9I165"}
    myco_aln = [(h, s) for h, s in aln if accession(h) not in outgroups and not h.startswith(tuple(outgroups))]
    # accession from short label is before first |
    def acc_short(h):
        return h.split("|")[0]

    myco_aln = [(h, s) for h, s in aln if acc_short(h) not in outgroups]

    rows = []
    for resi in focal:
        col = col_of.get(resi)
        if col is None:
            continue
        aa_focal = focal_aln[col]
        col_aas = [s[col] for _, s in myco_aln]
        counts = Counter(a for a in col_aas if a != "-")
        total = sum(counts.values())
        top_aa, top_n = counts.most_common(1)[0] if counts else ("?", 0)
        frac_focal = counts.get(aa_focal, 0) / max(1, total)
        rows.append(
            {
                "uniprot_resi": resi,
                "focal_aa": aa_focal,
                "msa_column": col + 1,
                "myco_n": total,
                "conservation_frac_focal_aa": round(frac_focal, 3),
                "top_aa": top_aa,
                "top_aa_frac": round(top_n / max(1, total), 3),
                "counts": dict(counts),
            }
        )

    cons_path = OUT / "pocket_conservation.tsv"
    with cons_path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "uniprot_resi",
                "focal_aa",
                "msa_column",
                "myco_n",
                "conservation_frac_focal_aa",
                "top_aa",
                "top_aa_frac",
                "counts_json",
            ]
        )
        for r in rows:
            w.writerow(
                [
                    r["uniprot_resi"],
                    r["focal_aa"],
                    r["msa_column"],
                    r["myco_n"],
                    r["conservation_frac_focal_aa"],
                    r["top_aa"],
                    r["top_aa_frac"],
                    json.dumps(r["counts"], sort_keys=True),
                ]
            )

    # Conservation bar figure
    fig, ax = plt.subplots(figsize=(8, 3.8))
    labels = [f"{r['focal_aa']}{r['uniprot_resi']}" for r in rows]
    vals = [r["conservation_frac_focal_aa"] for r in rows]
    ax.bar(labels, vals, color="#3182bd")
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Fraction identical in mycobacterial seed")
    ax.set_title("Pocket / catalytic residue conservation (seed MSA)")
    ax.tick_params(axis="x", rotation=45)
    fig.tight_layout()
    fig_path = FIG / "pocket_residue_conservation.png"
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)

    # Simple ASCII/newick note + tree length
    treefile = Path(str(prefix) + ".treefile")
    manifest = {
        "msa": str(msa_path.relative_to(ROOT)),
        "iqtree_prefix": str(prefix.relative_to(ROOT)),
        "treefile": str(treefile.relative_to(ROOT)) if treefile.exists() else None,
        "model_file": str(Path(str(prefix) + ".iqtree").relative_to(ROOT))
        if Path(str(prefix) + ".iqtree").exists()
        else None,
        "n_sequences": len(aln),
        "n_mycobacterial_for_conservation": len(myco_aln),
        "conservation_table": str(cons_path.relative_to(ROOT)),
        "focal_residues": focal,
        "conservation_rows": rows,
    }
    # Extract best model from iqtree report
    iq = Path(str(prefix) + ".iqtree")
    if iq.exists():
        txt = iq.read_text(errors="ignore")
        for line in txt.splitlines():
            if "Best-fit model" in line or "Best-fit model according to" in line:
                manifest["best_fit_model_line"] = line.strip()
                break

    (OUT / "phylogeny_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"n_seq": len(aln), "treefile": str(treefile), "n_cons_rows": len(rows)}, indent=2))
    print("Wrote", cons_path, fig_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
