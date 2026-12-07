# Option A release notes — `option-a-v1.0`

**Tag:** `option-a-v1.0` (commit on `main` after merge of PR #4)  
**Date:** 2026-12-07  
**Scope:** Rv2402 / P71741 computational map for methods-note preprint packaging  
**Not included:** MD; Option B/C science

## Locked scientific framing

- **Glu467** — lead catalytic hypothesis (GH15 Glu179-equivalent; strengthened by mycobacterial AF trehalases)
- **Asp340 / Asp420** — conserved pocket lining only (not catalytic)
- **No settled Glu400-equivalent** (Asp583 / Asp462 / Glu471 remain open secondaries)

## Contents of this freeze

- AlphaFold AF-P71741 v6 QC + sequence reconciliation (UniProt 680 vs MycoBrowser 642)
- Fungal GH15 reference maps + **bacterial GH15-like trehalase** AF alignments
- Seed ortholog MSA / IQ-TREE phylogeny + conservation tables
- Vina docking (trehalose / maltose / glucose)
- Figures under `figures/`; PyMOL scripts under `scripts/`
- Citation stub: `CITATION.md`; Zenodo metadata stub: `.zenodo.json`

## Reproduce

```bash
git checkout option-a-v1.0
python3 -m pip install -r requirements.txt
bash scripts/run_intake.sh
python3 scripts/prep_ligands_rdkit.py
python3 scripts/align_gh15_templates.py
python3 scripts/refine_catalytic_map_bacterial.py
python3 scripts/run_phylogeny.py
python3 scripts/dock_vina.py
python3 scripts/render_pose_figure.py
python3 scripts/render_conservation_catalytic.py
python3 scripts/render_tree_figure.py
```

## Zenodo

1. Create a new Zenodo upload from this GitHub tag (or zip of `option-a-v1.0`).
2. Load / paste fields from `.zenodo.json` (confirm affiliation + ORCID).
3. Publish → paste DOI into the preprint and `CITATION.md`.
