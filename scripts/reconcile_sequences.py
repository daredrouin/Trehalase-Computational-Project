#!/usr/bin/env python3
"""Reconcile UniProt P71741 vs MycoBrowser Rv2402 CDS length / N-terminus."""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"


def read_fasta(path: Path) -> tuple[str, str]:
    header, seq = "", []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            header = line[1:].strip()
        else:
            seq.append(line.strip())
    return header, "".join(seq)


def extract_mycobrowser_protein(html: str) -> str | None:
    m = re.search(r"Rv2402\|Rv2402\s*([A-Z\s]{100,})", html)
    if not m:
        m = re.search(
            r"(MALSSSSPLRNPFPPIADYAFLSDWETTCLISPAGSVEWLCVPRPDSPSVFGAILDRSAGHFRLGPYGVSVP[\sA-Z]+)",
            html,
        )
    if not m:
        return None
    return re.sub(r"[^A-Z]", "", m.group(1))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    _, up = read_fasta(RAW / "P71741.fasta")
    html = (RAW / "mycobrowser_Rv2402.html").read_text(errors="ignore")
    mb = extract_mycobrowser_protein(html)
    if not mb:
        raise SystemExit("Could not parse MycoBrowser protein sequence from HTML")

    (RAW / "Rv2402_mycobrowser.fasta").write_text(
        f">Rv2402|MycoBrowser|len={len(mb)}\n"
        + "\n".join(mb[i : i + 70] for i in range(0, len(mb), 70))
        + "\n"
    )

    report: dict = {
        "uniprot_accession": "P71741",
        "uniprot_length": len(up),
        "mycobrowser_gene": "Rv2402",
        "mycobrowser_length": len(mb),
        "mycobrowser_is_substring": mb in up,
        "offset_1based": (up.index(mb) + 1) if mb in up else None,
        "uniprot_only_nterm": up[: up.index(mb)] if mb in up else None,
        "uniprot_only_nterm_len": (up.index(mb) if mb in up else None),
        "c_termini_identical": up.endswith(mb) if mb in up else False,
        "recommendation": (
            "Use UniProt/AlphaFold P71741 (680 aa) as the structure reference; "
            "MycoBrowser CDS (642 aa) matches residues 39–680. Report both lengths; "
            "map MycoBrowser residue numbers as UniProt = MycoBrowser + 38."
        ),
        "residue_numbering_map": {
            "mycobrowser_to_uniprot": "uniprot = mycobrowser + 38",
            "example_mycobrowser_1": "UniProt 39 (M of MALSSS...)",
        },
    }
    out = OUT / "sequence_reconciliation.json"
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    print("Wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
