# Option C — GlgE virtual-screening benchmark

Open, reproducible docking/enrichment benchmark using **published weak GlgE inhibitors** as anchors.  
Contribution shape: **methods / data**, not new drugs.

## Structures

| PDB | Protein | Ligand / role |
|-----|---------|---------------|
| **4U31** | Sco GlgEI-V279S | MCP (primary VS receptor) |
| **4U2Y** | Sco GlgEI-V279S | DDGIM / RZM |
| **4U33** | Mtb GlgE | maltose (cross-check) |
| **4U3C** | Mtb GlgE | maltohexaose (cross-check) |

## Quick start

```bash
# from repo root
python3 -m pip install -r requirements.txt
# system: openbabel; AutoDock Vina via pip package `vina`

cd glge
bash scripts/run_scaffold.sh
python3 scripts/dock_benchmark_stub.py --smoke   # optional small dock
python3 scripts/run_enrichment.py                # full v0: 4U31 + pose + Mtb actives
python3 scripts/pains_admet_filters.py           # RDKit PAINS + Lipinski
```

## v0 enrichment snapshot (4 actives + 60 decoys → 4U31)

| Metric | Value |
|--------|------:|
| ROC-AUC | 0.567 |
| EF@1% / 5% / 10% | 0.0 / 0.0 / 0.0 |
| MCP / DDGIM pose RMSD | ~1.66 Å (4U31) / ~1.59 Å (4U2Y) |

**Honest baseline:** Vina does **not** enrich this tiny polar set (actives ranked 18–42/64); pose recovery is usable. See `results/docking_4u31/metrics_v0.json` and `figures/glge_4u31_*.png`.

## Layout

```
glge/
  data/raw/           # PDBs + CCD JSON
  data/processed/
    receptors/        # protein PDBs + box JSON
    ligands/          # actives SDF/TSV
    decoys/           # property-matched decoys
  scripts/            # download → prep → dock → metrics
  results/            # scores / EF-AUC outputs (pdbqt poses gitignored)
  figures/
```

## Caveats (read these)

- Published anchors are **weak (~µM)** inhibitors; `n_actives=4` → EF/AUC unstable.
- GlgE SBDD space is **crowded**; this repo aims at an **open benchmark**, not a hit list.
- Custom decoys are property-matched, **not** official DUD-E.
- Vina is limited for polar carbohydrates; PAINS/Lipinski are triage only.
- No MD in this phase.

## References

- Lindenberger et al., *Sci Rep* 2015 — [PMC4526890](https://pmc.ncbi.nlm.nih.gov/articles/PMC4526890/)
- Veleti et al., MCP synthesis — [PMC4023634](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023634/)
