# Trehalase Computational Project

Open *in silico* work on mycobacterial trehalose metabolism.

## Option A — Mtb trehalase Rv2402 (methods-note pipeline)

Structural / comparative map of **Rv2402** (UniProt **P71741**).  
**Locked residue stance:** **Glu467** = lead catalytic hypothesis; **Asp340 / Asp420** = pocket lining only.  
**MD deferred.** Public data only.

### Quick start (Option A)

```bash
python3 -m pip install -r requirements.txt
# System: mafft, openbabel; iqtree2; pip package vina

bash scripts/run_intake.sh
python3 scripts/prep_ligands_rdkit.py
python3 scripts/align_gh15_templates.py          # fungal GH15 reference
python3 scripts/refine_catalytic_map_bacterial.py # bacterial GH15-like trehalases
python3 scripts/run_phylogeny.py
python3 scripts/dock_vina.py
python3 scripts/render_pose_figure.py
python3 scripts/render_conservation_catalytic.py
python3 scripts/render_tree_figure.py

# Optional PyMOL (else use matplotlib renders above):
pymol -cq scripts/visualize_structure.pml
pymol -cq scripts/visualize_pose.pml
```

### Layout (Rv2402)

| Path | Contents |
|------|----------|
| `data/raw/` | UniProt, AF-P71741, fungal templates, bacterial AF/PDB archive |
| `data/processed/` | QC, catalytic maps, MSA/tree, docking, numbering tables |
| `figures/` | pLDDT, conservation, pose, tree, docking plots |
| `scripts/` | Reproducible Option A pipeline |
| `CITATION.md` | How to cite |

### Key findings

- UniProt/AF **680 aa** vs MycoBrowser **642 aa** (UniProt 39–680); map `MycoBrowser = UniProt − 38`.
- AF v6 mean pLDDT ≈ **88.8**; GH15-like ≈ **92.4**.
- Bacterial mycobacterial AF trehalases (86–92% ID) + fungal Glu179 map → **Glu467** lead catalytic hypothesis.
- **Asp340 / Asp420** pocket lining only (locked). **No settled Glu400-equivalent.**
- Docking (Vina): trehalose **−6.70** > glucose **−6.28** > maltose **−6.01** kcal/mol (small gaps).

### Archive / preprint hygiene

- Freeze tag: [`option-a-v1.0`](https://github.com/daredrouin/Trehalase-Computational-Project/releases/tag/option-a-v1.0) · release notes [`RELEASE_OPTION_A.md`](RELEASE_OPTION_A.md)
- Zenodo metadata stub: [`.zenodo.json`](.zenodo.json) (mint DOI under Dare’s account)
- Preprint pointer: [`docs/option-a-preprint.md`](docs/option-a-preprint.md)
- Cite `CITATION.md` + UniProt / AlphaFold / Carroll 2007

## Option C — GlgE VS benchmark

See [`glge/README.md`](glge/README.md).
