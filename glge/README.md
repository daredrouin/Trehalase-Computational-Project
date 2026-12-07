# Option C — GlgE virtual-screening benchmark

Open, reproducible docking/enrichment benchmark using **published weak GlgE inhibitors** as anchors.  
Contribution shape: **methods / data**, not new drugs.  
**Primary framing:** negative enrichment + usable crystallographic pose recovery.

## Structures

| PDB | Protein | Ligand / role |
|-----|---------|---------------|
| **4U31** | Sco GlgEI-V279S | MCP (primary VS receptor) |
| **4U2Y** | Sco GlgEI-V279S | DDGIM / RZM (pose recovery) |
| **4U33** | Mtb GlgE | maltose (cross-check) |
| **4U3C** | Mtb GlgE | maltohexaose (cross-check) |

## Dataset versions

| Set | Actives | Decoys | Notes |
|-----|--------:|-------:|-------|
| **v0** | 4 | 60 | Scaffold freeze (PR #2) |
| **v1** | **8** | **100** | Release set: +DDGIM-P1/P2, M1P, DIM |

v1 actives (honest labels): MCP, DDGIM, DDGIM_P1 (Ki≈45 µM Sco), DDGIM_P2 (Ki≈95 µM Sco), M1P (substrate), maltose, GPM, DIM.  
Decoys are **custom property-matched** non-glycosides — **not** DUD-E.

Manifest: [`data/DATASET_MANIFEST.json`](data/DATASET_MANIFEST.json)

## Quick start

```bash
# from repo root / glge
python3 -m pip install -r requirements.txt   # pinned in glge/requirements.txt
# system: openbabel

cd glge
bash scripts/run_scaffold.sh                 # download/prep if needed
python3 scripts/build_actives.py             # writes actives_v1
python3 scripts/build_decoys.py --tag v1 --target 100
python3 scripts/run_enrichment.py --set v1 --sf vina
python3 scripts/run_enrichment.py --set v1 --sf vinardo --skip-mtb --skip-pose
python3 scripts/pains_admet_filters.py --set v1
```

**Alternate scorer:** AutoDock **Vinardo** (same engine family). GNINA is optional and **not** required for v1 (not pinned here).

## v1 enrichment snapshot

| Metric (4U31, 8+100) | Vina | Vinardo |
|----------------------|-----:|--------:|
| ROC-AUC | **0.445** | **0.189** |
| EF@1% / 5% / 10% | 0 / 2.25 / 1.23 | 0 / 0 / 0 |
| MCP / DDGIM pose RMSD | 1.66 Å / 1.59 Å | — |

Neither scorer enriches overall (Vinardo anti-enriching). EF@5% on Vina is driven by substrate **M1P** (rank 6); published inhibitors remain mid/late. See `results/enrichment_compare_v1.json`.

## Layout

```
glge/
  data/raw/                 # PDBs + CCD
  data/processed/           # receptors, ligands, decoys
  data/DATASET_MANIFEST.json
  scripts/                  # build → dock → metrics → filters
  results/                  # scores / EF-AUC (pdbqt poses gitignored)
  figures/
  requirements.txt          # pinned
  CITATION.md
```

## Zenodo-style packaging

1. Follow checklist in `data/DATASET_MANIFEST.json` → `zenodo_upload_checklist`
2. Cite literature + this repo SHA (`CITATION.md`)
3. Upload tables/SDF/metrics/figures — do **not** claim novel inhibitors

## Caveats

- Published anchors are **weak (~µM)**; `n_actives` still small → EF/AUC unstable.
- Crowded SBDD space; contribution = **open benchmark + failure modes**.
- Custom decoys ≠ DUD-E; Vina/Vinardo limited for polar carbohydrates.
- No MD.

## References

- Lindenberger et al., *Sci Rep* 2015 — [PMC4526890](https://pmc.ncbi.nlm.nih.gov/articles/PMC4526890/)
- Veleti et al., MCP — [PMC4023634](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023634/)
- Veleti et al., DDGIM — [PMC4201354](https://pmc.ncbi.nlm.nih.gov/articles/PMC4201354/)
- Veleti et al., DDGIM-phosphonates — [PMC6169318](https://pmc.ncbi.nlm.nih.gov/articles/PMC6169318/)
