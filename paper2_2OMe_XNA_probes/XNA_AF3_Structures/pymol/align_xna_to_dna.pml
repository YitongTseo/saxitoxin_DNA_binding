# ============================================================================
#  Align 2'-OMe (XNA) AF3 models onto the unmodified DNA AF3 model
#  Yitong Tseo / saxitoxin aptamer -- 50 nt, same sequence, DNA vs fully 2'-OMe
#
#  Run:  pymol pymol/align_xna_to_dna.pml
#  or:   /Applications/PyMOL.app/Contents/bin/pymol -cq pymol/align_xna_to_dna.pml
#
#  NOTE: `align`/`super` are unreliable here because the two molecules use
#  different chemical components (DA/DC/DG/DT vs A2M/OMC/OMG/OMU), so the
#  sequence aligner sees no correspondence. The residue correspondence is
#  known and exact (1:1, residues 1-50), so we use `pair_fit` on backbone +
#  sugar atoms that exist in BOTH chemistries. Each of those atom names occurs
#  exactly once per residue, so PyMOL pairs them in residue order.
# ============================================================================

reinitialize
cd /Users/yitong/Documents/GitHub/saxitoxin_DNA_binding/paper2_2OMe_XNA_probes/XNA_AF3_Structures

load structures/DNA_seed1302094788_model0.cif, DNA
load structures/XNA_2OMe_seed1_model0.cif, XNA_s1
load structures/XNA_2OMe_seed2_model0.cif, XNA_s2
load structures/XNA_2OMe_seed3_model0.cif, XNA_s3

# atoms common to deoxyribose and 2'-O-methyl-ribose (exclude O2'/CM2, absent in DNA)
python
common = ["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]
def pairs(mob, ref):
    a = []
    for n in common:
        a += ["%s and name %s" % (mob, n), "%s and name %s" % (ref, n)]
    return a
python end

python
from pymol import cmd
print("")
print("="*74)
print(" pair_fit superposition onto DNA  (9 backbone+sugar atoms x 50 res = 450 pairs)")
print("="*74)
for m in ["XNA_s1","XNA_s2","XNA_s3"]:
    r = cmd.pair_fit(*pairs(m, "DNA"))
    print("  %-8s -> DNA   all-atom-pair RMSD = %6.2f A" % (m, r))
python end

hide everything
bg_color white
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1
set cartoon_nucleic_acid_mode, 4
set cartoon_ladder_mode, 1
set ray_shadows, 0
set orthoscopic, 1

show cartoon, all
color grey60, DNA
color tv_orange, XNA_s1
color skyblue, XNA_s2
color palegreen, XNA_s3
set cartoon_transparency, 0.0

# show the 2'-O-methyl groups as spheres so the XNA chemistry is visible
select ome, (XNA_s1 or XNA_s2 or XNA_s3) and name CM2+CM'
show spheres, ome
set sphere_scale, 0.32, ome
color red, ome
deselect

orient DNA
save pymol/aligned_all.pse
print(" saved session -> pymol/aligned_all.pse")

# also write out the superimposed coordinates for downstream use
save structures/aligned_XNA_2OMe_seed1_model0.pdb, XNA_s1
save structures/aligned_XNA_2OMe_seed2_model0.pdb, XNA_s2
save structures/aligned_XNA_2OMe_seed3_model0.pdb, XNA_s3
save structures/aligned_DNA_model0.pdb, DNA
