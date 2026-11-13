# Renders comparison figures (self-contained; re-does the alignment).
#
# RENDERING NOTE: this uses `draw` rather than `ray` because the installed
# PyMOL is an unlicensed Schrodinger Incentive build, which stamps
# "No License File - For Evaluation Only" across every ray-traced image.
# `draw` is watermark-free but flat-shaded. Once you have a licence (or
# open-source PyMOL), swap every `draw W, H, antialias=2` for
# `ray W, H` for publication-quality output.

reinitialize
viewport 1600, 1600
cd /Users/yitong/Documents/GitHub/saxitoxin_DNA_binding/paper2_2OMe_XNA_probes/XNA_AF3_Structures
load structures/DNA_seed1302094788_model0.cif, DNA
load structures/XNA_2OMe_seed1_model0.cif, XNA_s1
load structures/XNA_2OMe_seed2_model0.cif, XNA_s2
load structures/XNA_2OMe_seed3_model0.cif, XNA_s3

python
from pymol import cmd
common = ["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]
def pairs(mob, ref):
    a=[]
    for n in common: a += ["%s and name %s"%(mob,n), "%s and name %s"%(ref,n)]
    return a
for m in ["XNA_s1","XNA_s2","XNA_s3"]:
    print("%s -> DNA  RMSD %.2f" % (m, cmd.pair_fit(*pairs(m,"DNA"))))
python end

bg_color white
set ray_opaque_background, 1
set ray_shadows, 0
set orthoscopic, 1
set cartoon_nucleic_acid_mode, 4
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1
set cartoon_ladder_mode, 1
set cartoon_ring_transparency, 0.35
set antialias, 2
hide everything
show cartoon, all
color grey70, DNA
color tv_orange, XNA_s1
color skyblue, XNA_s2
color palegreen, XNA_s3

# ---- Fig 1: global overlay of all four ----
orient DNA
turn x, -15
zoom all, 3
draw 1600, 1600, antialias=2
png figures/fig1_overlay_all4.png

# ---- Fig 2: DNA vs XNA side by side, the three conserved stems coloured ----
disable all
enable DNA
color grey80, DNA
color firebrick,  DNA and resi 1-6+45-50
color marine,     DNA and resi 13-15+22-24
color forest,     DNA and resi 31-33+41-43
orient DNA
zoom DNA, 4
draw 1600, 1600, antialias=2
png figures/fig2a_DNA_stems.png

disable all
enable XNA_s1
color grey80, XNA_s1
color firebrick,  XNA_s1 and resi 1-6+45-50
color marine,     XNA_s1 and resi 13-15+22-24
color forest,     XNA_s1 and resi 31-33+41-43
zoom XNA_s1, 4
draw 1600, 1600, antialias=2
png figures/fig2b_XNA_stems.png

# ---- Fig 3: stem I close-up, DNA sticks vs 2'-OMe sticks ----
disable all
enable DNA
enable XNA_s1
hide everything
show sticks, (DNA or XNA_s1) and resi 3-5+46-48
color grey50,    DNA and elem C
color tv_orange, XNA_s1 and elem C
select ome_c, XNA_s1 and resi 3-5+46-48 and name CM2+CM'
show spheres, ome_c
set sphere_scale, 0.30, ome_c
color red, ome_c
deselect
set stick_radius, 0.14
orient (DNA or XNA_s1) and resi 3-5+46-48
zoom (DNA or XNA_s1) and resi 3-5+46-48, 2
draw 1600, 1600, antialias=2
png figures/fig3_2OMe_chemistry.png

# ---- Fig 4: one nucleotide, DNA vs 2'-OMe ----
hide everything
show sticks, (DNA or XNA_s1) and resi 4
show spheres, XNA_s1 and resi 4 and name CM2
set sphere_scale, 0.28
color grey50,    DNA and resi 4 and elem C
color tv_orange, XNA_s1 and resi 4 and elem C
color red, XNA_s1 and resi 4 and name CM2
set stick_radius, 0.16
orient (DNA or XNA_s1) and resi 4
zoom (DNA or XNA_s1) and resi 4, 1.5
draw 1600, 1600, antialias=2
png figures/fig4_single_nucleotide.png
