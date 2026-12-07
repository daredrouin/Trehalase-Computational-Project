#!/usr/bin/env python3
"""Download public UniProt + AlphaFold assets for Mtb trehalase (P71741 / Rv2402).

Public data only. Re-runnable; writes under data/raw/.
AlphaFold file hosts occasionally 403 curl's default UA — a browser-like UA is used.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
UA = (
    "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
)
SESSION = requests.Session()
SESSION.headers.update({"User-Agent": UA, "Accept": "*/*"})


def fetch(url: str, dest: Path, referer: str | None = None) -> None:
    headers = {}
    if referer:
        headers["Referer"] = referer
    print(f"GET {url}")
    r = SESSION.get(url, headers=headers, timeout=120)
    r.raise_for_status()
    dest.write_bytes(r.content)
    print(f"  -> {dest} ({dest.stat().st_size} bytes)")


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)

    fetch("https://rest.uniprot.org/uniprotkb/P71741.fasta", RAW / "P71741.fasta")
    fetch("https://rest.uniprot.org/uniprotkb/P71741.json", RAW / "P71741.json")

    af_api = "https://alphafold.ebi.ac.uk/api/prediction/P71741"
    fetch(af_api, RAW / "AF-P71741-api.json")
    meta = json.loads((RAW / "AF-P71741-api.json").read_text())[0]
    version = meta.get("latestVersion", 6)
    entry_ref = "https://alphafold.ebi.ac.uk/entry/P71741"
    for key, fname in [
        ("pdbUrl", f"AF-P71741-F1-model_v{version}.pdb"),
        ("plddtDocUrl", f"AF-P71741-F1-confidence_v{version}.json"),
        ("paeImageUrl", f"AF-P71741-F1-pae_v{version}.png"),
    ]:
        url = meta.get(key)
        if not url:
            print(f"WARN: missing {key} in AF API payload", file=sys.stderr)
            continue
        fetch(url, RAW / fname, referer=entry_ref)

    # MycoBrowser gene page (HTML; sequence parsed elsewhere)
    try:
        fetch("https://mycobrowser.epfl.ch/genes/Rv2402", RAW / "mycobrowser_Rv2402.html")
    except requests.HTTPError as exc:
        print(f"WARN: MycoBrowser fetch failed: {exc}", file=sys.stderr)

    # InterPro / Pfam domain map
    fetch(
        "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/P71741",
        RAW / "interpro_pfam_P71741.json",
    )
    fetch(
        "https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/P71741",
        RAW / "interpro_P71741.json",
    )

    print("Done. Raw assets in", RAW)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
