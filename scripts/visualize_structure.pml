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

# Emphasize acidic lining candidates if present (edit after pocket_scan)
# Example placeholders — replace with residues from data/processed/putative_active_site_residues.tsv
# select acid_cand, af and resi 000+000 and name CA
# show sticks, acid_cand
# color orange, acid_cand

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
