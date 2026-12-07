# Focused pose figure: best trehalose + Glu467 / Asp340 / Asp420
#   pymol -cq scripts/visualize_pose.pml

reinitialize
cd .
load data/raw/AF-P71741-F1-model_v6.pdb, af
load data/processed/docking/alpha_alpha_trehalose_poses.pdbqt, treh, multiplex=0

hide everything, all
show cartoon, af and resi 300-600
set cartoon_transparency, 0.6
show sticks, af and resi 337+339+340+420+462+466+467+471+583
show sticks, treh

color gray80, af
color tv_orange, af and resi 467
color tv_blue, af and resi 340+420
color white, treh and elem C
color red, treh and elem O

orient treh
zoom treh, 12
png figures/trehalose_pose_pymol.png, width=1800, height=1400, dpi=160, ray=1
print "Wrote figures/trehalose_pose_pymol.png"
