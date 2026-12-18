"""
Shared geometry for the Boltz-2 size study: loading, strand roles, and the frame in which a
sensor probe is drawn -- standing on the electrode, anchored by its 5' end.

Roles. Every system has one PROBE strand (the 5'-thiol-C6 oligo that is tethered to the gold
in the assay) and, for a duplex, one PARTNER strand.
    12-mer duplexes   probe = ON2 / mON2, which the YAMLs write second (chain B)
    25-mer duplexes   probe = capture probe, written first (chain A); partner = sxtA4
    single strands    the one chain is the probe, except sxtA4, which has no thiol
`probe_first(ch, system)` returns the chains reordered probe-first, so everything downstream
can say "the probe" and "the partner" without caring about chain letters.

The standing frame. For a tethered probe the physical quantities are all measured from the
surface, so each model is rotated so that
    +y  is "up": for a duplex the helix axis, for a single strand the vector from the
        5' phosphorus (the anchor) to the centroid of the molecule;
    +x  is the longest remaining in-plane direction;
    y = 0 is the lowest atom, i.e. the molecule rests on the surface.
Height is then simply max(y).
"""
import os, sys, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(
    os.path.join(HERE, "..", "..", "af3_capture_probe_jobs", "analysis")))
from cifutil import parse_cif                                      # noqa: E402

OME = {"A2M", "OMC", "OMG", "OMU"}
LNA = {"LCA", "LCG", "TLN", "LCC"}
DNA = {"DA", "DC", "DG", "DT"}

# key, pretty label, group
SYSTEMS = [
    ("ss_ON1",   "ON1",   "12-mer single"),
    ("ss_ON2",   "ON2",   "12-mer single"),
    ("ss_mON1",  "mON1",  "12-mer single"),
    ("ss_mON2",  "mON2",  "12-mer single"),
    ("duplex_ON1_ON2",   "ON1 : ON2",   "12-mer duplex"),
    ("duplex_mON1_ON2",  "mON1 : ON2",  "12-mer duplex"),
    ("duplex_ON1_mON2",  "ON1 : mON2",  "12-mer duplex"),
    ("duplex_mON1_mON2", "mON1 : mON2", "12-mer duplex"),
    ("ss_capture_ON",    "Capture ON",    "25-mer single"),
    ("ss_capture_mON",   "Capture mON",   "25-mer single"),
    ("ss_capture_L5_ON", "Capture L5-ON", "25-mer single"),
    ("ss_capture_m5_ON", "Capture m5-ON", "25-mer single"),
    ("ss_sxtA4",         "sxtA4",         "25-mer single"),
    ("duplex_capture_ON_sxtA4",    "Capture ON : sxtA4",    "25-mer duplex"),
    ("duplex_capture_mON_sxtA4",   "Capture mON : sxtA4",   "25-mer duplex"),
    ("duplex_capture_L5_ON_sxtA4", "Capture L5-ON : sxtA4", "25-mer duplex"),
    ("duplex_capture_m5_ON_sxtA4", "Capture m5-ON : sxtA4", "25-mer duplex"),
]
LABEL = {k: l for k, l, _ in SYSTEMS}
GROUP = {k: g for k, _, g in SYSTEMS}
KEYS = [k for k, _, _ in SYSTEMS]

# Which chain letter is the tethered probe, where it is not chain A.
PROBE_CHAIN = {k: "B" for k in KEYS if k.startswith("duplex_") and "capture" not in k}
# Strands with no thiol: no anchor, so no "standing" frame of the usual kind.
NO_ANCHOR = {"ss_sxtA4"}


# ------------------------------------------------------------------ loading
def load(path):
    """chain id -> OrderedDict(resnum -> {comp, atoms{name: xyz}, b[list]})"""
    ch = collections.OrderedDict()
    for r in parse_cif(path):
        d = ch.setdefault(r["label_asym_id"], collections.OrderedDict()).setdefault(
            r["seq"], {"comp": r["comp"], "atoms": {}, "b": []})
        d["atoms"][r["name"]] = r["xyz"]
        d["b"].append(r["bfac"])
    return ch


def probe_first(ch, system):
    """The same chains, reordered so that the probe comes first."""
    pc = PROBE_CHAIN.get(system, "A")
    order = [pc] + [c for c in ch if c != pc]
    return collections.OrderedDict((c, ch[c]) for c in order)


def mean_plddt(ch):
    return float(np.mean([b for c in ch for i in ch[c] for b in ch[c][i]["b"]]))


def all_atoms(ch):
    return np.vstack([v for c in ch for i in ch[c] for v in ch[c][i]["atoms"].values()])


def p_atoms(ch):
    out = []
    for c in ch:
        for i in sorted(ch[c]):
            a = ch[c][i]["atoms"]
            p = a.get("P", a.get("C1'"))
            if p is not None:
                out.append(p)
    return np.array(out)


def c1_list(chain):
    return np.array([chain[i]["atoms"]["C1'"] for i in sorted(chain)
                     if "C1'" in chain[i]["atoms"]])


def chemistry(ch):
    comps = {ch[c][i]["comp"] for c in ch for i in ch[c]}
    bits = []
    if comps & DNA:
        bits.append("DNA")
    if comps & OME:
        bits.append("2'-OMe")
    if comps & LNA:
        bits.append("LNA")
    return "+".join(bits)


# ------------------------------------------------------------------ frames
def pca_axes(X):
    """Principal axes of a point cloud (rows, longest first) and the extent along each."""
    Xc = X - X.mean(0)
    _, _, Vt = np.linalg.svd(Xc, full_matrices=False)
    ext = (Xc @ Vt.T).max(0) - (Xc @ Vt.T).min(0)
    order = np.argsort(-ext)
    return Vt[order], ext[order]


def anchor_point(probe_chain):
    """The 5' phosphorus of the probe -- where the thiol linker is attached in the assay."""
    first = probe_chain[min(probe_chain)]["atoms"]
    return first.get("P", first.get("O5'"))


def up_vector(ch, system):
    """Unit vector pointing away from the surface."""
    A = all_atoms(ch)
    cen = A.mean(0)
    if system in NO_ANCHOR:
        return pca_axes(A)[0][0]
    probe = ch[next(iter(ch))]                      # probe-first order
    a0 = anchor_point(probe)
    if system.startswith("duplex_"):
        u = pca_axes(A)[0][0]                       # helix axis
        return u if np.dot(cen - a0, u) > 0 else -u
    u = cen - a0
    return u / np.linalg.norm(u)


def standing_frame(ch, system):
    """(R, t): p' = R @ p + t puts the model upright on y=0, widest in-plane axis along x."""
    A = all_atoms(ch)
    c = A.mean(0)
    ey = up_vector(ch, system)
    Q = A - c
    Q = Q - np.outer(Q @ ey, ey)                    # project into the plane perpendicular to up
    w, V = np.linalg.eigh(Q.T @ Q)
    ex = V[:, np.argmax(w)]
    ex = ex - np.dot(ex, ey) * ey
    ex /= np.linalg.norm(ex)
    ez = np.cross(ex, ey)
    R = np.vstack([ex, ey, ez])
    t = -R @ c
    low = (R @ A.T).T[:, 1] + t[1]
    t[1] -= low.min()                               # rest on the surface
    return R, t


def apply(ch, R, t):
    out = collections.OrderedDict()
    for c in ch:
        out[c] = collections.OrderedDict()
        for i in ch[c]:
            out[c][i] = {"comp": ch[c][i]["comp"], "b": ch[c][i]["b"],
                         "atoms": {n: R @ v + t for n, v in ch[c][i]["atoms"].items()}}
    return out


def kabsch(P, Q):
    """Rotation R and translation t with R @ p + t ~ q, proper rotation only."""
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, Qc - R @ Pc


def spin_matrix(X, ref):
    """Rotation about the vertical (y) axis that best takes points X onto ref, in the
    horizontal plane, by a 1-degree scan. Both are (n, 3)."""
    best = (1e9, 0.0)
    for deg in np.arange(0, 360, 1.0):
        th = np.radians(deg)
        Ry = np.array([[np.cos(th), 0, np.sin(th)], [0, 1, 0], [-np.sin(th), 0, np.cos(th)]])
        d = np.sqrt((((X @ Ry.T)[:, [0, 2]] - ref[:, [0, 2]]) ** 2).sum(1).mean())
        if d < best[0]:
            best = (d, deg)
    th = np.radians(best[1])
    return np.array([[np.cos(th), 0, np.sin(th)], [0, 1, 0], [-np.sin(th), 0, np.cos(th)]])


def spin_about_y(ch, ref_c1):
    """Spin a model about the vertical to best match ref_c1 (all C1' atoms, probe-first).
    A tethered molecule is free to rotate about the vertical, so azimuth is not a property
    of a model, and ensembles should be aligned on it before being drawn together."""
    return spin_matrix(np.vstack([c1_list(ch[c]) for c in ch]), ref_c1)
