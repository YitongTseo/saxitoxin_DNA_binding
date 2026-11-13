# =============================================================================
#  Align the four ON1:ON2 duplex backbone combinations
#
#  Run:  /Applications/PyMOL.app/Contents/bin/pymol -cq pymol/align_duplexes.pml
#
#  TWO THINGS THAT WILL BITE YOU IF YOU DO THIS BY HAND:
#
#  1. `align` / `super` do not work across chemistries -- DA/DC/DG/DT and
#     A2M/OMC/OMG/OMU share no residue identity, so the sequence aligner finds
#     nothing. We use pair_fit on the nine atoms common to both sugars.
#
#  2. AF3 REORDERS ENTITIES: it emits the DNA entity first. So in the
#     ON1-2'-OMe / ON2-DNA job the chains are SWAPPED -- chain A is ON2 and
#     chain B is ON1. Aligning chain A to chain A there would superimpose ON2
#     onto ON1 and give nonsense. The mapping below is explicit.
# =============================================================================

reinitialize
cd /Users/yitong/Documents/GitHub/saxitoxin_DNA_binding/paper2_2OMe_XNA_probes/af3_duplex_jobs

load structures/DNA-DNA_seed1_model0.cif, d_DNA_DNA
load structures/XNA-DNA_seed1_model0.cif, d_XNA_DNA
load structures/DNA-XNA_seed1_model0.cif, d_DNA_XNA
load structures/XNA-XNA_seed1_model0.cif, d_XNA_XNA

python
from pymol import cmd

COMMON = ["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]
# object -> (chain holding ON1, chain holding ON2)
STRAND = {"d_DNA_DNA": ("A","B"),
          "d_XNA_DNA": ("B","A"),   # <-- swapped by AF3
          "d_DNA_XNA": ("A","B"),
          "d_XNA_XNA": ("A","B")}

def pairs(mob, ref):
    sel = []
    for strand in (0, 1):                       # ON1 then ON2
        cm, cr = STRAND[mob][strand], STRAND[ref][strand]
        for n in COMMON:
            sel += ["%s and chain %s and name %s" % (mob, cm, n),
                    "%s and chain %s and name %s" % (ref, cr, n)]
    return sel

REF = "d_DNA_DNA"
print("")
print("=" * 66)
print(" pair_fit onto the B-form DNA:DNA duplex (9 atoms x 24 nt = 216 pairs)")
print("=" * 66)
for m in ["d_XNA_DNA", "d_DNA_XNA", "d_XNA_XNA"]:
    print("  %-12s -> %s   RMSD = %5.2f A" % (m, REF, cmd.pair_fit(*pairs(m, REF))))
python end

bg_color white
set cartoon_nucleic_acid_mode, 4
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1
set cartoon_ladder_mode, 1
set cartoon_ring_transparency, 0.3
set orthoscopic, 1
set ray_shadows, 0
hide everything
show cartoon, all

# colour by CHEMISTRY of each strand, not by chain
color grey65,    d_DNA_DNA
color grey65,    d_XNA_DNA and chain A
color tv_orange, d_XNA_DNA and chain B
color grey65,    d_DNA_XNA and chain A
color tv_orange, d_DNA_XNA and chain B
color tv_orange, d_XNA_XNA

# 2'-O-methyl carbons as spheres
select ome, name CM2+CM'
show spheres, ome
set sphere_scale, 0.30, ome
color red, ome
deselect

orient d_DNA_DNA
save pymol/duplexes_aligned.pse
print(" saved -> pymol/duplexes_aligned.pse")

save structures/aligned_DNA-DNA.pdb, d_DNA_DNA
save structures/aligned_XNA-DNA.pdb, d_XNA_DNA
save structures/aligned_DNA-XNA.pdb, d_DNA_XNA
save structures/aligned_XNA-XNA.pdb, d_XNA_XNA
