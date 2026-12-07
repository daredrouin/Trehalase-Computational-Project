# PyMOL session script for AF-P71741 / Rv2402 (run locally if PyMOL is installed)
# Usage:
#   pymol -cq scripts/visualize_structure.pml
# or open interactively:
#   pymol scripts/visualize_structure.pml

reinitialize
cd .

load data/raw/AF-P71741-F1-model_v6.pdb, af
# Pocket centers from scripts/pocket_scan.py (optional)
load data/processed/putative_pockets_centers.pdb, pockets

hide everything, all
show cartoon, af
spectrum b, blue_white_red, af, minimum=50, maximum=100

# Domains (UniProt numbering)
select treh_n, af and resi 52-128
select gh15, af and resi 292-603
select nterm_uniprot_only, af and resi 1-38
color gray70, nterm_uniprot_only
show surface, gh15
set transparency, 0.4, gh15

# Catalytic / pocket residues (UniProt numbering; see catalytic_residue_refinement.tsv)
select cat_glu467, af and resi 467
select pocket_acids, af and resi 340+420+583+471
select pocket_arom, af and resi 337+466
show sticks, cat_glu467 or pocket_acids or pocket_arom
color orange, cat_glu467
color yellow, pocket_acids
color cyan, pocket_arom

show spheres, pockets
set sphere_scale, 1.2, pockets
color magenta, pockets

orient gh15
zoom gh15, 5

# Ray-traced figure exports (headless-friendly with -cq)
png figures/AF-P71741_overview_pymol.png, width=1600, height=1200, dpi=150, ray=1
# Active-site oriented view
orient pockets
zoom pockets, 20
png figures/AF-P71741_pocket_pymol.png, width=1600, height=1200, dpi=150, ray=1

# Save session for interactive editing
save figures/AF-P71741_session.pse
