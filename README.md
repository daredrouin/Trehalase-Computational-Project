# Trehalase Computational Project

*In silico* characterization of *Mycobacterium tuberculosis* trehalase **Rv2402** (UniProt **P71741**).

## Locked scope (Option A)

- Structural / comparative map of Mtb trehalase Rv2402
- Tooling now: **Python + RDKit + PyMOL scripts** (MD deferred)
- First publication aim: **methods note** after Option A
- Public data only; no docking scores claimed as activity

## Quick start

```bash
python3 -m pip install -r requirements.txt
bash scripts/run_intake.sh
```

Or step-by-step:

```bash
python3 scripts/download_public_data.py   # UniProt + AlphaFold v6 + InterPro
python3 scripts/reconcile_sequences.py    # UniProt 680 vs MycoBrowser 642
python3 scripts/qc_alphafold_plddt.py      # pLDDT QC + figures/
python3 scripts/pocket_scan.py            # putative GH15 pocket
python3 scripts/prepare_orthologs.py      # seed ortholog FASTA/TSV
python3 scripts/render_structure_views.py # headless 3D/domain figures
python3 scripts/prep_ligands_rdkit.py     # trehalose ± controls (SDF)

# Optional if PyMOL is installed:
pymol -cq scripts/visualize_structure.pml
```

## Repository layout

| Path | Contents |
|------|----------|
| `data/raw/` | Downloaded public assets (UniProt, AF-P71741, InterPro, ortholog dumps) |
| `data/processed/` | QC summaries, pocket tables, seed orthologs, ligand SDFs |
| `figures/` | pLDDT traces, domain views, headless structure renders |
| `scripts/` | Reproducible intake pipeline |

## Key intake findings (reproducible)

- **Sequence reconciliation:** UniProt/AF **680 aa**; MycoBrowser Rv2402 CDS **642 aa** = UniProt residues **39–680** (N-terminal +38 aa on UniProt). Numbering map: `UniProt = MycoBrowser + 38`.
- **AlphaFold:** `AF-P71741-F1-model_v6.pdb`; mean pLDDT ≈ **88.8**; GH15-like domain (292–603) mean ≈ **92.4**; UniProt-only N-terminus (1–38) mean ≈ **32.5** (low confidence).
- **Domains:** Pfam **PF19291** TREH_N (52–128); **PF00723** GH15 (292–603); InterPro **IPR011613** GH15-like.
- **Putative pocket:** grid cavity scan in high-pLDDT GH15 core; acidic lining candidates near top pocket include **Asp340** and **Asp420** (hypothesis only — confirm vs GH15 templates + docking).
- **Ortholog seed:** 20 sequences (`data/processed/orthologs_seed.fasta`) for MAFFT/IQ-TREE; broader dump in `data/raw/mycobacterial_trehalase_ec328.fasta`.

## Still to do (toward methods note)

1. Structural alignment to GH15 templates / CAZy GH15 references  
2. MSA + phylogeny (MAFFT + IQ-TREE) on seed (± CD-HIT expansion)  
3. Docking: trehalose + analogs + negatives (Vina/GNINA); pocket validation  
4. Residue conservation table mapped onto pocket lining  
5. Methods-note draft with figures and open pipeline citation  

## References (public)

- UniProt [P71741](https://www.uniprot.org/uniprotkb/P71741/entry) · MycoBrowser [Rv2402](https://mycobrowser.epfl.ch/genes/Rv2402) · AlphaFold [P71741](https://alphafold.ebi.ac.uk/entry/P71741)
- Carroll et al., 2007 (mycobacterial trehalase enzymology)
