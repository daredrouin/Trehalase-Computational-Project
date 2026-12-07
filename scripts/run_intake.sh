#!/usr/bin/env bash
# Minimal reproducible Option A intake pipeline (no MD, no docking yet).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

python3 scripts/download_public_data.py
python3 scripts/reconcile_sequences.py
python3 scripts/qc_alphafold_plddt.py
python3 scripts/pocket_scan.py
python3 scripts/prepare_orthologs.py
python3 scripts/render_structure_views.py

# Optional: if pymol is on PATH
if command -v pymol >/dev/null 2>&1; then
  pymol -cq scripts/visualize_structure.pml || true
else
  echo "PyMOL not found; skipped .pml render (matplotlib figures already written)."
fi

echo "Intake complete."
ls -la data/processed figures | sed -n '1,80p'
