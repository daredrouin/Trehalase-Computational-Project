# Trehalase Computational Project

*In silico* characterization of *Mycobacterium tuberculosis* trehalase **Rv2402** (UniProt **P71741**).

## Locked scope (Option A)

- Structural / comparative map of Mtb trehalase Rv2402
- Tooling now: **Python + RDKit + PyMOL scripts** (MD deferred)
- First publication aim: **methods note** after Option A
- Public data only; docking scores are **not** claimed as activity

## Quick start

```bash
python3 -m pip install -r requirements.txt
# System tools (Ubuntu examples):
#   sudo apt-get install -y mafft openbabel
#   # IQ-TREE2 and AutoDock Vina (pip: vina) also required for full Option A

bash scripts/run_intake.sh
python3 scripts/prep_ligands_rdkit.py
python3 scripts/align_gh15_templates.py
python3 scripts/run_phylogeny.py
python3 scripts/dock_vina.py

# Optional if PyMOL is installed:
pymol -cq scripts/visualize_structure.pml
```

## Repository layout

| Path | Contents |
|------|----------|
| `data/raw/` | UniProt, AF-P71741 v6, InterPro, GH15 templates, ortholog dumps |
| `data/processed/` | QC, GH15 maps, MSA/tree, conservation, docking |
| `figures/` | pLDDT, conservation, docking score plots |
| `scripts/` | Reproducible pipeline |

## Key findings (reproducible)

- **Sequence:** UniProt/AF **680 aa**; MycoBrowser **642 aa** = UniProt **39–680** (`UniProt = MycoBrowser + 38`).
- **AlphaFold v6:** mean pLDDT ≈ **88.8**; GH15-like (292–603) ≈ **92.4**; N-term 1–38 ≈ **32.5**.
- **GH15 map:** **Glu467** ↔ template Glu179 (1GAI/1AGM/1DOG). Asp340/Asp420 = conserved pocket lining, **not** the catalytic map. Glu400 map unresolved (Thr546 weak).
- **Phylogeny:** MAFFT + IQ-TREE2 on 20-seed set; model **Q.pfam+R4**; pocket/catalytic columns highly conserved in mycobacteria.
- **Docking (Vina):** trehalose **−6.70** > glucose **−6.28** > maltose **−6.01** kcal/mol (small gaps; carbohydrate caveats).

## Figures (Option A)

```bash
python3 scripts/render_pose_figure.py   # trehalose pose vs Glu467/pocket
python3 scripts/render_tree_figure.py   # IQ-TREE seed cladogram
```

Methods-note draft (project store): awaiting Dare review on Glu467 vs Asp340/420 wording.

## References (public)

- UniProt [P71741](https://www.uniprot.org/uniprotkb/P71741/entry) · MycoBrowser [Rv2402](https://mycobrowser.epfl.ch/genes/Rv2402) · AlphaFold [P71741](https://alphafold.ebi.ac.uk/entry/P71741)
- Carroll et al., 2007 (mycobacterial trehalase enzymology)
- PDB GH15 templates: 1GAI, 1AGM, 1DOG

## Option C — GlgE VS benchmark

See [`glge/README.md`](glge/README.md). Open docking/enrichment **methods/data** benchmark (v1: 8 actives + 100 decoys) on Sco GlgEI-V279S (4U31) with Mtb cross-check; framing = negative enrichment + usable pose recovery. Pinned deps in `glge/requirements.txt`.
