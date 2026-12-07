#!/usr/bin/env python3
"""AlphaFold pLDDT QC for AF-P71741 and domain-aware confidence summary."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB import PDBParser

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
FIG = ROOT / "figures"

# InterPro/Pfam boundaries (UniProt numbering, from InterPro API 2026-12)
DOMAINS = {
    "TREH_N (PF19291)": (52, 128),
    "GH15-like (PF00723 / IPR011613)": (292, 603),
    "6-hairpin glycosidase SF (IPR008928)": (262, 660),
}


def find_af_pdb() -> Path:
    cands = sorted(RAW.glob("AF-P71741-F1-model_v*.pdb"))
    if not cands:
        raise FileNotFoundError("No AF-P71741 PDB under data/raw/")
    return cands[-1]


def plddt_from_pdb(pdb_path: Path) -> np.ndarray:
    """AlphaFold stores per-residue pLDDT in the B-factor column."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("AF", str(pdb_path))
    model = next(structure.get_models())
    chain = next(model.get_chains())
    scores = []
    for res in chain:
        if res.id[0] != " ":
            continue
        atom = res["CA"] if "CA" in res else next(res.get_atoms())
        scores.append((res.id[1], float(atom.get_bfactor())))
    scores.sort()
    return np.array([s[1] for s in scores], dtype=float)


def band(score: float) -> str:
    if score >= 90:
        return "very_high"
    if score >= 70:
        return "confident"
    if score >= 50:
        return "low"
    return "very_low"


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    pdb = find_af_pdb()
    plddt = plddt_from_pdb(pdb)
    n = len(plddt)
    residues = np.arange(1, n + 1)

    conf_json = sorted(RAW.glob("AF-P71741-F1-confidence_v*.json"))
    api = json.loads((RAW / "AF-P71741-api.json").read_text())[0] if (RAW / "AF-P71741-api.json").exists() else {}

    summary = {
        "model_pdb": str(pdb.relative_to(ROOT)),
        "n_residues": int(n),
        "mean_plddt": float(plddt.mean()),
        "median_plddt": float(np.median(plddt)),
        "min_plddt": float(plddt.min()),
        "max_plddt": float(plddt.max()),
        "fraction_very_high_ge90": float((plddt >= 90).mean()),
        "fraction_confident_ge70": float((plddt >= 70).mean()),
        "fraction_low_50_70": float(((plddt >= 50) & (plddt < 70)).mean()),
        "fraction_very_low_lt50": float((plddt < 50).mean()),
        "alphafold_api_globalMetricValue": api.get("globalMetricValue"),
        "alphafold_api_version": api.get("latestVersion"),
        "alphafold_api_fractions": {
            "very_high": api.get("fractionPlddtVeryHigh"),
            "confident": api.get("fractionPlddtConfident"),
            "low": api.get("fractionPlddtLow"),
            "very_low": api.get("fractionPlddtVeryLow"),
        },
        "confidence_json": str(conf_json[-1].relative_to(ROOT)) if conf_json else None,
        "domains": {},
        "nterm_1_38_mean_plddt": float(plddt[:38].mean()) if n >= 38 else None,
        "mycobrowser_mapped_39_680_mean_plddt": float(plddt[38:].mean()) if n >= 38 else None,
    }

    for name, (a, b) in DOMAINS.items():
        seg = plddt[a - 1 : b]
        summary["domains"][name] = {
            "start": a,
            "end": b,
            "mean_plddt": float(seg.mean()),
            "median_plddt": float(np.median(seg)),
            "fraction_ge70": float((seg >= 70).mean()),
            "fraction_ge90": float((seg >= 90).mean()),
        }

    # Per-residue table
    csv_path = OUT / "plddt_per_residue.csv"
    with csv_path.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["residue", "plddt", "band", "in_gh15", "in_treh_n"])
        for i, score in enumerate(plddt, start=1):
            w.writerow(
                [
                    i,
                    f"{score:.2f}",
                    band(score),
                    int(292 <= i <= 603),
                    int(52 <= i <= 128),
                ]
            )

    (OUT / "plddt_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    # Figure: pLDDT trace
    fig, ax = plt.subplots(figsize=(11, 3.8))
    colors = [
        "#1b7837" if s >= 90 else "#5aae61" if s >= 70 else "#fee08b" if s >= 50 else "#d73027"
        for s in plddt
    ]
    ax.scatter(residues, plddt, c=colors, s=6, linewidths=0)
    ax.plot(residues, plddt, color="#333333", lw=0.4, alpha=0.5)
    ax.axhline(90, color="#1b7837", ls="--", lw=0.8, alpha=0.7)
    ax.axhline(70, color="#5aae61", ls="--", lw=0.8, alpha=0.7)
    ax.axhline(50, color="#fee08b", ls="--", lw=0.8, alpha=0.7)
    for name, (a, b) in DOMAINS.items():
        if "GH15" in name:
            ax.axvspan(a, b, color="#9ecae1", alpha=0.25, label="GH15-like")
        elif "TREH_N" in name:
            ax.axvspan(a, b, color="#fdbb84", alpha=0.25, label="TREH_N")
    ax.axvspan(1, 38, color="#bdbdbd", alpha=0.35, label="UniProt-only N-term (1–38)")
    ax.set_xlabel("Residue (UniProt P71741)")
    ax.set_ylabel("pLDDT")
    ax.set_ylim(0, 100)
    ax.set_xlim(1, n)
    ax.set_title(
        f"AlphaFold AF-P71741 pLDDT (mean={summary['mean_plddt']:.1f}; "
        f"v{api.get('latestVersion', '?')})"
    )
    ax.legend(loc="lower right", fontsize=8, frameon=False)
    fig.tight_layout()
    fig_path = FIG / "AF-P71741_plddt_trace.png"
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)

    # Histogram
    fig, ax = plt.subplots(figsize=(5.5, 3.5))
    ax.hist(plddt, bins=20, color="#3182bd", edgecolor="white")
    ax.set_xlabel("pLDDT")
    ax.set_ylabel("Residues")
    ax.set_title("pLDDT distribution")
    fig.tight_layout()
    hist_path = FIG / "AF-P71741_plddt_hist.png"
    fig.savefig(hist_path, dpi=160)
    plt.close(fig)

    print(json.dumps(summary, indent=2))
    print("Wrote", csv_path)
    print("Wrote", OUT / "plddt_summary.json")
    print("Wrote", fig_path)
    print("Wrote", hist_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
