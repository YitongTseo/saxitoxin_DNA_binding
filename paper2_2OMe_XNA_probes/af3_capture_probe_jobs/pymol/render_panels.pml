# /opt/miniconda3/envs/pymol-os/bin/pymol -cq pymol/render_panels.pml   (run from af3_capture_probe_jobs/)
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
import os
os.makedirs('figures/panels', exist_ok=True)
# one colour per strand; keep in step with SCOL in analysis/strandutil.py
SCOL={"CAP":"2a78d6","mCAP":"eb6834","SXT":"9cc9f5"}
for nm,hx in SCOL.items(): cmd.set_color("c_"+nm,[int(hx[i:i+2],16)/255.0 for i in (0,2,4)])
cmd.set_color("methylred",[0.62,0.09,0.09])
os.makedirs('figures/panels/markers', exist_ok=True)
R,L,Rss=[float(v) for v in open('pymol/_box.txt').read().split()]
for nm,hx,hy,hz in [("box_side",R,R,L),("box_axial",R+6,R+6,R+6),("box_ss",Rss,Rss,Rss)]:
    for sx in (1,-1):
        for sy in (1,-1):
            for sz in (1,-1): cmd.pseudoatom(nm,pos=[sx*hx,sy*hy,sz*hz])
    cmd.disable(nm)
IDENT=(1,0,0, 0,1,0, 0,0,1, 0,0,-100, 0,0,0, 40,200,-20)
SYS=['ss_capture_on','ss_capture_mon','ss_sxta4','duplex_capture_on_sxta4','duplex_capture_mon_sxta4']
def style():
    cmd.hide("everything","m")
    for nm in SCOL: cmd.color("c_"+nm,"m and segi "+nm)
    cmd.color("methylred","m and name CM2+CM'")
    cmd.set("cartoon_nucleic_acid_mode",4); cmd.set("cartoon_ring_mode",3); cmd.set("cartoon_ring_finder",1)
    cmd.set("cartoon_ring_transparency",0.0); cmd.set("cartoon_ladder_mode",1)
    cmd.set("cartoon_oval_width",0.7); cmd.set("cartoon_oval_length",1.4)
    cmd.cartoon("oval","m"); cmd.show("cartoon","m")
    cmd.show("sticks","m and name C2'+O2'+CM2+CM'"); cmd.set("stick_radius",0.15)
    cmd.show("spheres","m and name CM2+CM'"); cmd.set("sphere_scale",0.30,"m and name CM2+CM'")
for s in SYS:
    cmd.delete("m"); cmd.load("structures/oriented/%s.pdb"%s,"m"); style()
    # side view, common scale for all five
    cmd.set_view(IDENT); cmd.turn("x",90); cmd.zoom("box_side",1); cmd.clip("slab",400)
    cmd.ray(1000,2000); cmd.png("figures/panels/side_%s.png"%s,dpi=600)
    if s.startswith('duplex'):
        # strand-end markers for the labels in analysis/fig1_structures.py: same camera and
        # aspect ratio, nothing drawn but one black sphere on a strand terminus
        cmd.hide("everything","m")
        for ch in cmd.get_chains("m"):
            at=cmd.get_model("m and chain %s"%ch).atom; seg=at[0].segi.strip()
            resi=sorted(set(int(a.resi) for a in at))
            for end,sel in (("5","resi %d and name P"%resi[0]),("3","resi %d and name O3'"%resi[-1])):
                xyz=cmd.get_coords("m and chain %s and %s"%(ch,sel))[0]
                cmd.pseudoatom("mk",pos=[float(v) for v in xyz])
                cmd.show("spheres","mk"); cmd.set("sphere_scale",1.6,"mk"); cmd.color("black","mk")
                cmd.ray(250,500); cmd.png("figures/panels/markers/side_%s_%s_%s.png"%(s,seg,end),dpi=120)
                cmd.delete("mk")
        style()
        cmd.hide("everything","m"); cmd.show("spheres","m"); cmd.set("sphere_scale",0.78,"m")
        cmd.set_view(IDENT); cmd.zoom("box_axial",1); cmd.clip("slab",400)
        cmd.ray(1500,1500); cmd.png("figures/panels/axial_%s.png"%s,dpi=600)
    else:
        # enlarged view of the compact fold, own (shared among ss) box; 5' end marked
        cmd.set_view(IDENT); cmd.turn("x",90); cmd.zoom("box_ss",1); cmd.clip("slab",400)
        cmd.show("spheres","m and name P and resi 1"); cmd.set("sphere_scale",0.9,"m and name P and resi 1"); cmd.color("black","m and name P and resi 1")
        cmd.ray(1500,1500); cmd.png("figures/panels/zoom_%s.png"%s,dpi=600)
    print("rendered",s)
python end
