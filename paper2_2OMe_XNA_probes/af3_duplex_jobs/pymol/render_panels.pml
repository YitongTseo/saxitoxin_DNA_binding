# ============================================================================
#  Publication panels: all-atom renders of the four duplexes.
#  MUST be run with watermark-free PyMOL:
#     /opt/miniconda3/envs/pymol-os/bin/pymol -cq pymol/render_panels.pml
#  Structures are pre-rotated (analysis/orient_for_pymol.py) so the helix axis
#  is +z: default camera = AXIAL view, `turn x, 90` = side view. Identical
#  view matrices across panels, so panel-to-panel size differences are real.
# ============================================================================
reinitialize
cd /Users/yitong/Documents/GitHub/saxitoxin_DNA_binding/paper2_2OMe_XNA_probes/af3_duplex_jobs

bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set antialias, 2
set specular, 0.12
set ambient, 0.18
set direct, 0.55
set reflect, 0.30
set depth_cue, 0
set ray_shadows, 0
set valence, 0

python
from pymol import cmd

# One colour per strand: hue = chemistry (blue DNA, orange 2'-OMe), shade = strand
# (ON1 dark, ON2 light). Keep in step with SCOL in analysis/pubstyle.py.
SCOL = {"ON1": "184f9c", "ON2": "7db5ee", "mON1": "c9480f", "mON2": "f7a56e"}
for nm, hx in SCOL.items():
    cmd.set_color("c_" + nm, [int(hx[i:i+2], 16) / 255.0 for i in (0, 2, 4)])
cmd.set_color("methylred",[0.62, 0.09, 0.09])

SC = ["DNA-DNA", "XNA-DNA", "DNA-XNA", "XNA-XNA"]

# Framing: hand-written view matrices are fragile (a wrong camera distance silently
# produces a wildly zoomed image). Instead zoom on invisible reference boxes -- the
# SAME box for all four panels, so relative sizes stay honest.
R, L = [float(v) for v in open('pymol/_box.txt').read().split()]
for nm, hx, hy, hz in [("box_side", R, R, L), ("box_axial", R, R, R)]:
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                cmd.pseudoatom(nm, pos=[sx*hx, sy*hy, sz*hz])
    cmd.disable(nm)
IDENT = (1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 40,200,-20)

for sc in SC:
    cmd.delete("m")
    cmd.load("structures/oriented/%s.pdb" % sc, "m")
    cmd.hide("everything", "m")

    # uniform colour per strand -- element colouring is far too noisy at this atom count
    for nm in SCOL:
        cmd.color("c_" + nm, "m and segi " + nm)
    cmd.color("methylred", "m and name CM2+CM'")

    # ---------- side view: ribbon backbone + real sugar/base rings ----------
    # Pure all-atom sticks were unreadable at 24 residues. This keeps the chemistry
    # (filled sugar pentagons + base plates, and an explicit 2'-O-methyl stub) but lets
    # a cartoon ribbon carry the backbone path. cartoon_ring_finder 1 is the setting that
    # fills the SUGAR rings as well as the bases -- 2 draws bases only.
    cmd.set("cartoon_nucleic_acid_mode", 4)
    cmd.set("cartoon_ring_mode", 3)
    cmd.set("cartoon_ring_finder", 1)
    cmd.set("cartoon_ring_transparency", 0.0)
    cmd.set("cartoon_ladder_mode", 1)
    cmd.set("cartoon_oval_width", 0.7)
    cmd.set("cartoon_oval_length", 1.4)
    cmd.cartoon("oval", "m")
    cmd.show("cartoon", "m")
    # the 2'-O-methyl as a short stub off the sugar ring, so the modification stays visible
    cmd.show("sticks", "m and name C2'+O2'+CM2+CM'")
    cmd.set("stick_radius", 0.15)
    cmd.show("spheres", "m and name CM2+CM'")
    cmd.set("sphere_scale", 0.30, "m and name CM2+CM'")
    cmd.set_view(IDENT)
    cmd.turn("x", 90)
    cmd.zoom("box_side", 1)
    cmd.clip("slab", 400)
    cmd.ray(1250, 1900)
    cmd.png("figures/panels/side_%s.png" % sc, dpi=600)

    # ---------- strand-end markers for the labels in analysis/fig1_pymol.py ----------
    # Same camera, same aspect ratio, nothing drawn but one black sphere on a strand
    # terminus. The figure script reads the sphere's pixel centroid, so the 5'/3' labels
    # land on the right atoms without any hand-placed coordinates.
    cmd.hide("everything", "m")
    for nm in cmd.get_chains("m"):
        seg = cmd.get_model("m and chain %s" % nm).atom[0].segi.strip()
        resi = sorted(set(int(a.resi) for a in cmd.get_model("m and chain %s" % nm).atom))
        for end, sel in (("5", "resi %d and name P" % resi[0]), ("3", "resi %d and name O3'" % resi[-1])):
            xyz = cmd.get_coords("m and chain %s and %s" % (nm, sel))[0]
            cmd.pseudoatom("mk", pos=[float(v) for v in xyz])
            cmd.show("spheres", "mk"); cmd.set("sphere_scale", 1.6, "mk"); cmd.color("black", "mk")
            cmd.ray(250, 380)
            cmd.png("figures/panels/markers/side_%s_%s_%s.png" % (sc, seg, end), dpi=120)
            cmd.delete("mk")

    # ---------- axial view: van der Waals spheres ----------
    cmd.hide("everything", "m")
    cmd.show("spheres", "m")
    cmd.set("sphere_scale", 0.78, "m")     # slimmer than full vdW so the core reads clearly
    cmd.set_view(IDENT)
    cmd.zoom("box_axial", 4)      # buffer 4 A: with 1 A the outermost spheres were cut by the frame
    # zoom sets a tight slab, which slices the atoms nearest the camera. Widen it so the
    # end-on view shows whole spheres instead of cut faces.
    cmd.clip("slab", 400)
    cmd.ray(1500, 1500)
    cmd.png("figures/panels/axial_%s.png" % sc, dpi=600)
    print("rendered %s" % sc)
python end

