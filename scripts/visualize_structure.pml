# PyMOL: AF-P71741 / Rv2402 catalytic + pocket view
# Usage:
#   pymol -cq scripts/visualize_structure.pml
#   pymol scripts/visualize_structure.pml
#
# Locked residue stance (Dare-approved):
#   Glu467 = lead catalytic hypothesis
#   Asp340 / Asp420 = pocket lining only
# Headless fallbacks: scripts/render_pose_figure.py, render_structure_views.py

reinitialize
cd .

load data/raw/AF-P71741-F1-model_v6.pdb, af
load data/processed/putative_pockets_centers.pdb, pockets
# Best Vina trehalose pose (optional; ignore if missing)
load data/processed/docking/alpha_alpha_trehalose_poses.pdbqt, treh, multiplex=0

hide everything, all
show cartoon, af
spectrum b, blue_white_red, af, minimum=50, maximum=100

select treh_n, af and resi 52-128
select gh15, af and resi 292-603
select nterm_uniprot_only, af and resi 1-38
color gray70, nterm_uniprot_only
show surface, gh15
set transparency, 0.55, gh15

# Locked catalytic hypothesis
select cat_glu467, af and resi 467
show sticks, cat_glu467
color tv_orange, cat_glu467

# Locked pocket lining (NOT catalytic)
select pocket_lining, af and resi 340+420
show sticks, pocket_lining
color tv_blue, pocket_lining

# Open secondary carboxylates (not locked)
select open_secondaries, af and resi 462+471+583
show sticks, open_secondaries
color palecyan, open_secondaries

# Aromatic / Arg context
select pocket_context, af and resi 337+339+466
show sticks, pocket_context
color limon, pocket_context

show sticks, treh
color white, treh and elem C
color red, treh and elem O

show spheres, pockets
set sphere_scale, 0.9, pockets
color magenta, pockets

orient cat_glu467
zoom cat_glu467, 18
png figures/AF-P71741_pocket_pymol.png, width=1800, height=1400, dpi=150, ray=1

orient gh15
zoom gh15, 5
png figures/AF-P71741_overview_pymol.png, width=1800, height=1400, dpi=150, ray=1

save figures/AF-P71741_session.pse
print "PyMOL exports written under figures/ (if ray succeeded)."
