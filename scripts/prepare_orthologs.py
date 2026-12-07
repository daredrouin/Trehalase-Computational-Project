#!/usr/bin/env python3
"""Build a starter GH15 / mycobacterial trehalase ortholog table + FASTA for phylogeny.

Uses public UniProt stream results already under data/raw/, or re-downloads a seed set.
Excludes TreZ (EC 3.2.1.141 / GH13) when present in broader dumps.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"

SEED_ACCESSIONS = [
    # Focal + biochemically characterized ortholog
    "P71741",  # Mtb Rv2402
    "A0R0W9",  # M. smegmatis MSMEG_4535
    # Mycobacterial diversity (EC 3.2.1.28)
    "A0A132PJP3",
    "A0A172UV01",
    "A0A1E3T5F2",
    "A0A1E8Q2F8",
    "A0A1W9Z2G7",
    "A0A1X0BXK6",
    "A0A1X1SYA9",
    "A0A1X1YPY4",
    "A0A1X2AIX8",
    "A0A1X2F6V6",
    "A0A255DHQ2",
    "A0A2G8BGI1",
    "A0A2U3PDR0",
    "A0A318HK30",
    "A0A3E1HKU9",
    # Non-mycobacterial bacterial trehalase outgroups (not all GH15)
    "P13482",  # E. coli TreA
    "P62601",  # E. coli TreF
    "Q9I165",  # P. aeruginosa TreA
]

GH15_CONTEXT = {
    "focal_gene": "Rv2402",
    "focal_uniprot": "P71741",
    "cazy_family_note": (
        "Mtb/Msm trehalases cluster with GH15-like bacterial trehalases "
        "(InterPro IPR011613; Pfam PF00723 Glyco_hydro_15 + PF19291 TREH_N). "
        "E. coli TreA/TreF are included as sequence outgroups and are not assumed GH15."
    ),
    "interpro_domains_P71741": {
        "PF19291_TREH_N": [52, 128],
        "PF00723_GH15": [292, 603],
        "IPR011613_GH15_like": [292, 603],
        "IPR008928_six_hairpin_SF": [262, 660],
    },
    "next_steps": [
        "Align seed FASTA with MAFFT (L-INS-i).",
        "Optionally expand from data/raw/mycobacterial_trehalase_ec328.fasta with CD-HIT.",
        "Infer tree with IQ-TREE (LG+G or ModelFinder); annotate GH15 domain presence.",
        "Map pocket lining / catalytic candidates onto MSA columns.",
    ],
}


def parse_fasta(text: str) -> list[tuple[str, str]]:
    entries = []
    header, seq = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                entries.append((header, "".join(seq)))
            header, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if header is not None:
        entries.append((header, "".join(seq)))
    return entries


def parse_header(h: str) -> dict:
    # >sp|P71741|TREH_MYCTU ... OS=... OX=... GN=... PE=... SV=...
    m = re.match(r"(sp|tr)\|(\w+)\|(\S+)\s+(.*)$", h)
    if not m:
        return {"raw": h, "accession": h.split()[0]}
    rest = m.group(4)
    os_m = re.search(r"OS=(.+?) OX=", rest)
    gn_m = re.search(r"GN=(\S+)", rest)
    return {
        "db": m.group(1),
        "accession": m.group(2),
        "entry_name": m.group(3),
        "organism": os_m.group(1) if os_m else "",
        "gene": gn_m.group(1) if gn_m else "",
        "description": rest.split(" OS=")[0].strip(),
    }


def ensure_seed_fasta() -> Path:
    dest = RAW / "orthologs_seed.fasta"
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    q = " OR ".join(f"accession:{a}" for a in SEED_ACCESSIONS)
    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/stream",
        params={"query": q, "format": "fasta"},
        timeout=120,
    )
    r.raise_for_status()
    dest.write_text(r.text)
    return dest


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    fasta_path = ensure_seed_fasta()
    entries = parse_fasta(fasta_path.read_text())

    rows = []
    for header, seq in entries:
        meta = parse_header(header)
        acc = meta.get("accession", "")
        rows.append(
            {
                "accession": acc,
                "entry_name": meta.get("entry_name", ""),
                "gene": meta.get("gene", ""),
                "organism": meta.get("organism", ""),
                "length": len(seq),
                "role": (
                    "focal"
                    if acc == "P71741"
                    else "biochem_ortholog"
                    if acc == "A0R0W9"
                    else "outgroup"
                    if acc in {"P13482", "P62601", "Q9I165"}
                    else "mycobacterial_ortholog"
                ),
                "include_in_v1_msa": "yes",
            }
        )

    # Stable order by seed list then extras
    order = {a: i for i, a in enumerate(SEED_ACCESSIONS)}
    rows.sort(key=lambda r: order.get(r["accession"], 10_000))

    tsv = OUT / "orthologs_seed.tsv"
    with tsv.open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "accession",
                "entry_name",
                "gene",
                "organism",
                "length",
                "role",
                "include_in_v1_msa",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(rows)

    # Copy/normalize FASTA into processed/
    out_fa = OUT / "orthologs_seed.fasta"
    out_fa.write_text(fasta_path.read_text())

    meta = {
        "n_sequences": len(rows),
        "fasta": str(out_fa.relative_to(ROOT)),
        "table": str(tsv.relative_to(ROOT)),
        "broader_mycobacterial_dump": "data/raw/mycobacterial_trehalase_ec328.fasta",
        "gh15_context": GH15_CONTEXT,
        "sequences": rows,
    }
    (OUT / "orthologs_seed_manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps({"n_sequences": len(rows), "tsv": str(tsv)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
