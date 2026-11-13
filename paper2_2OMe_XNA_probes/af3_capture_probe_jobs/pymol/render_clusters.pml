reinitialize
cd /Users/yitong/Documents/GitHub/saxitoxin_DNA_binding/paper2_2OMe_XNA_probes/af3_capture_probe_jobs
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
cmd.set_color("dnablue",[0.165,0.471,0.839]); cmd.set_color("omeorange",[0.922,0.408,0.204]); cmd.set_color("methylred",[0.62,0.09,0.09])
lines=open('pymol/_box_clusters.txt').read().split('\n'); R,L=[float(v) for v in lines[0].split()]; names=lines[1].split()
for sx in (1,-1):
    for sy in (1,-1):
        for sz in (1,-1): cmd.pseudoatom("box",pos=[sx*R,sy*R,sz*L])
cmd.disable("box")
IDENT=(1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 40,200,-20)
for nm in names:
    cmd.delete("m"); cmd.load("structures/oriented_clusters/%s.pdb"%nm,"m"); cmd.hide("everything","m")
    cmd.color("dnablue","m and segi DNA"); cmd.color("omeorange","m and segi OME"); cmd.color("methylred","m and name CM2+CM'")
    cmd.set("cartoon_nucleic_acid_mode",4); cmd.set("cartoon_ring_mode",3); cmd.set("cartoon_ring_finder",1)
    cmd.set("cartoon_ring_transparency",0.0); cmd.set("cartoon_ladder_mode",1); cmd.set("cartoon_oval_width",0.7); cmd.set("cartoon_oval_length",1.4)
    cmd.cartoon("oval","m"); cmd.show("cartoon","m")
    cmd.show("sticks","m and name C2'+O2'+CM2+CM'"); cmd.set("stick_radius",0.15)
    cmd.show("spheres","m and name CM2+CM'"); cmd.set("sphere_scale",0.30,"m and name CM2+CM'")
    cmd.show("spheres","m and resi 1 and name P+O5'"); cmd.set("sphere_scale",0.9,"m and resi 1 and name P+O5'"); cmd.color("black","m and resi 1 and name P+O5'")
    cmd.set_view(IDENT); cmd.turn("x",90); cmd.zoom("box",1); cmd.clip("slab",400)
    cmd.ray(1200,1600); cmd.png("figures/panels/cluster_%s.png"%nm,dpi=600); print("rendered",nm)
python end
