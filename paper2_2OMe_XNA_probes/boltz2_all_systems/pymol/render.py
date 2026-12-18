"""
PyMOL renders for the Boltz-2 size figures.  Run from boltz2_all_systems/ :

    pymol -cq pymol/render.py
    ONLY=duplex_capture_ON_sxtA4 pymol -cq pymol/render.py

Input is analysis/orient.py's output in structures/oriented/. Everything stands on y = 0 with
+y up, and the camera is NEVER rotated: it looks straight down -z at a fixed window.

Scale is the point of these images, so cameras are defined once and shared:
    row25   44 x 92 A window   (every 25-mer system, and the 25-mer overlay)
    row12   38 x 50 A window   (every 12-mer system, and the 12-mer overlay)
Both are rendered at the same PX pixels per Angstrom, so an image from either camera can be
dropped into a figure at a known scale. Each camera also gets a calibration image holding two
spheres at known world positions, from which the figure script measures the true scale and
the pixel position of world (0, 0) rather than trusting PyMOL's projection arithmetic.

Outputs (figures/):
    r_<system>.png            best model solid, every other model as a translucent trace
    r_overlay_25.png/_12.png  the best duplex models superposed, anchored at the probe's 5' end
    _cal_<camera>.png         calibration images
    _cameras.json             window sizes, scale, marker positions
"""
import os, json, math
from pymol import cmd
from pymol.cgo import COLOR, SPHERE

PX = 18.0                                   # pixels per Angstrom, all cameras
CAMS = {"row25": dict(w=44.0, h=92.0), "row12": dict(w=38.0, h=50.0)}
FLOOR = 3.0                                 # Angstrom of margin below the surface (y = 0)
ORI = "structures/oriented"
OUT = "figures"
os.makedirs(OUT, exist_ok=True)

COLS = {                                    # name: rgb
    "c_dna":   (0.165, 0.471, 0.839),
    "c_dna_l": (0.612, 0.788, 0.961),
    "c_ome":   (0.922, 0.408, 0.204),
    "c_ome_l": (0.961, 0.725, 0.612),
    "c_lna":   (0.482, 0.310, 0.741),
    "c_teal":  (0.165, 0.616, 0.561),
}
for n, c in COLS.items():
    cmd.set_color(n, list(c))

# system -> (camera, probe colour, partner colour, tail colour or None)
STYLE = {
    "ss_ON1":  ("row12", "c_dna", None, None),   "ss_ON2":  ("row12", "c_dna", None, None),
    "ss_mON1": ("row12", "c_ome", None, None),   "ss_mON2": ("row12", "c_ome", None, None),
    "duplex_ON1_ON2":   ("row12", "c_dna", "c_dna_l", None),
    "duplex_mON1_ON2":  ("row12", "c_dna", "c_ome_l", None),
    "duplex_ON1_mON2":  ("row12", "c_ome", "c_dna_l", None),
    "duplex_mON1_mON2": ("row12", "c_ome", "c_ome_l", None),
    "ss_capture_ON":    ("row25", "c_dna", None, None),
    "ss_capture_mON":   ("row25", "c_ome", None, None),
    "ss_capture_L5_ON": ("row25", "c_dna", None, "c_lna"),
    "ss_capture_m5_ON": ("row25", "c_dna", None, "c_ome"),
    "ss_sxtA4":         ("row25", "c_dna_l", None, None),
    "duplex_capture_ON_sxtA4":    ("row25", "c_dna", "c_dna_l", None),
    "duplex_capture_mON_sxtA4":   ("row25", "c_ome", "c_dna_l", None),
    "duplex_capture_L5_ON_sxtA4": ("row25", "c_dna", "c_dna_l", "c_lna"),
    "duplex_capture_m5_ON_sxtA4": ("row25", "c_dna", "c_dna_l", "c_ome"),
}
# overlay: one hue per system so the four can be told apart (the figure legend repeats these)
OVERLAYS = {
    "25": ("row25", [("duplex_capture_ON_sxtA4", "c_dna"), ("duplex_capture_mON_sxtA4", "c_ome"),
                     ("duplex_capture_L5_ON_sxtA4", "c_lna"),
                     ("duplex_capture_m5_ON_sxtA4", "c_teal")]),
    # a 12-mer is only 1.2 turns long, so four helices at once cannot be read: the two extremes
    "12": ("row12", [("duplex_ON1_ON2", "c_dna"), ("duplex_mON1_mON2", "c_ome")]),
}


# ------------------------------------------------------------------ scene setup
def base_settings():
    for k, v in (("ray_opaque_background", 0), ("orthoscopic", 1), ("field_of_view", 20),
                 ("antialias", 2), ("cartoon_nucleic_acid_mode", 4), ("cartoon_ring_finder", 1),
                 ("cartoon_ladder_mode", 1), ("depth_cue", 0), ("ray_trace_fog", 0),
                 ("specular", 0.12), ("ambient", 0.32), ("direct", 0.55), ("reflect", 0.30),
                 ("ray_shadows", 0), ("ray_trace_mode", 0), ("cartoon_sampling", 14)):
        cmd.set(k, v)


def set_camera(cam):
    w, h = CAMS[cam]["w"], CAMS[cam]["h"]
    D = h / (2 * math.tan(math.radians(10)))          # window height h at the origin plane
    v = list(cmd.get_view())
    v[0:9] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    v[9:12] = [0.0, 0.0, -D]
    v[12:15] = [0.0, h / 2 - FLOOR, 0.0]
    v[15], v[16] = D - 150, D + 150
    cmd.set_view(v)


def size_px(cam):
    return int(round(CAMS[cam]["w"] * PX)), int(round(CAMS[cam]["h"] * PX))


def shoot(path, cam):
    w, h = size_px(cam)
    set_camera(cam)
    cmd.png(path, width=w, height=h, dpi=300, ray=1)


def calibrate(cam):
    cmd.delete("all")
    h = CAMS[cam]["h"]
    A, B = (-10.0, 6.0, 0.0), (10.0, h - 14.0, 0.0)
    cmd.load_cgo([COLOR, 1, 0, 0, SPHERE, *A, 2.0], "mkA")
    cmd.load_cgo([COLOR, 0, 0, 1, SPHERE, *B, 2.0], "mkB")
    shoot(f"{OUT}/_cal_{cam}.png", cam)
    return {"A": A, "B": B}


# ------------------------------------------------------------------ renders
def style_best(obj):
    cmd.set("cartoon_ring_mode", 3, obj)
    cmd.set("cartoon_ring_transparency", 0.12, obj)
    cmd.set("cartoon_tube_radius", 0.85, obj)
    cmd.set("cartoon_transparency", 0.0, obj)


def style_ghost(obj):
    cmd.set("cartoon_ring_mode", 0, obj)
    cmd.set("cartoon_ladder_mode", 0, obj)          # backbone only: base ladders make it noisy
    cmd.set("cartoon_tube_radius", 0.42, obj)
    cmd.set("cartoon_transparency", 0.80, obj)


def paint(obj, probe, partner, tail):
    cmd.color(probe, f"{obj} and chain A")
    if partner:
        cmd.color(partner, f"{obj} and chain B")
    if tail:
        cmd.color(tail, f"{obj} and chain A and resi 21-25")


def render_system(key):
    cam, probe, partner, tail = STYLE[key]
    cmd.delete("all")
    cmd.load(f"{ORI}/{key}_stand.pdb", "ens")
    n = cmd.count_states("ens")
    cmd.create("best", "ens", 1, 1)
    ghosts = []
    for s in range(2, n + 1):
        g = f"g{s}"
        cmd.create(g, "ens", s, 1)
        ghosts.append(g)
    cmd.delete("ens")
    cmd.hide("everything")
    for o in ghosts:
        cmd.show("cartoon", o)
        style_ghost(o)
        paint(o, probe, partner, tail)
    cmd.show("cartoon", "best")
    style_best("best")
    paint("best", probe, partner, tail)
    shoot(f"{OUT}/r_{key}.png", cam)
    return n


def render_overlay(tag):
    cam, members = OVERLAYS[tag]
    cmd.delete("all")
    for key, col in members:
        for role, chain, rad, shade in (("probe", "A", 0.80, 1.0), ("partner", "B", 0.38, 0.55)):
            obj = f"{key}_{role}"
            cmd.load(f"{ORI}/{key}_overlay.pdb", obj)
            cmd.remove(f"{obj} and not chain {chain}")
            cmd.hide("everything", obj)
            cmd.show("cartoon", obj)
            cmd.set("cartoon_ring_mode", 0, obj)
            cmd.set("cartoon_tube_radius", rad, obj)
            cmd.set("cartoon_transparency", 0.0 if role == "probe" else 0.35, obj)
            cmd.color(col, obj)
    shoot(f"{OUT}/r_overlay_{tag}.png", cam)


def main():
    base_settings()
    only = os.environ.get("ONLY")
    cams = {}
    for cam in CAMS:
        cams[cam] = {"w": CAMS[cam]["w"], "h": CAMS[cam]["h"], "px_per_A": PX,
                     "w_px": size_px(cam)[0], "h_px": size_px(cam)[1], "floor": FLOOR,
                     "markers": calibrate(cam)}
    with open(f"{OUT}/_cameras.json", "w") as fh:
        json.dump(cams, fh, indent=1)
    print("calibration images written")

    for key in STYLE:
        if only and only != key:
            continue
        if not os.path.exists(f"{ORI}/{key}_stand.pdb"):
            print(f"  (no structure for {key})")
            continue
        n = render_system(key)
        print(f"  rendered {key:30s} {n:3d} models")

    for tag in OVERLAYS:
        if only:
            break
        if all(os.path.exists(f"{ORI}/{k}_overlay.pdb") for k, _ in OVERLAYS[tag][1]):
            render_overlay(tag)
            print(f"  rendered overlay {tag}-mer")
    print("done")


main()
