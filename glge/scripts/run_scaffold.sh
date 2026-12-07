#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
python3 scripts/download_structures.py
python3 scripts/prepare_receptors.py
python3 scripts/build_actives.py
python3 scripts/build_decoys.py
python3 scripts/enrichment_metrics.py --demo
echo "Scaffold ready. Optional smoke dock:"
echo "  python3 scripts/dock_benchmark_stub.py --smoke"
