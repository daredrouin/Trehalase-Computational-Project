#!/usr/bin/env python3
"""Download public GlgE PDBs for Option C benchmark."""

from __future__ import annotations

from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PDBS = ["4U31", "4U2Y", "4U33", "4U3C"]
UA = "Mozilla/5.0 (compatible; TrehalaseGlgEBenchmark/0.1)"


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    s = requests.Session()
    s.headers.update({"User-Agent": UA})
    for pid in PDBS:
        url = f"https://files.rcsb.org/download/{pid}.pdb"
        dest = RAW / f"{pid}.pdb"
        print("GET", url)
        r = s.get(url, timeout=120)
        r.raise_for_status()
        dest.write_bytes(r.content)
        print(f"  -> {dest} ({dest.stat().st_size} bytes)")
    for cc in ("GPM", "RZM"):
        url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{cc}"
        dest = RAW / f"chemcomp_{cc}.json"
        r = s.get(url, timeout=60)
        r.raise_for_status()
        dest.write_bytes(r.content)
        print("GET", url, "->", dest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
