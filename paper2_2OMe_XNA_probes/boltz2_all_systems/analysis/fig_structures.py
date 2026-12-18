#!/usr/bin/env python3
"""
Figure: the predicted folds, to scale.

  a  Every system, best Boltz-2 model solid and the other models as translucent ghosts, all at
     ONE scale and standing on the electrode, anchored by the thiolated strand's 5' end.
  b  The 25-mer duplexes superposed on one axis (anchored at the electrode).
  c  The 12-mer duplexes, same scale as b. Only the two extremes are drawn, the table has all four.

Needs figures/r_*.png (pymol/render.py), figures/_cameras.json and data_export/sizes.csv.
Run from inside analysis/:  python3 fig_structures.py
"""
import json, os, textwrap
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle
from figstyle import *                                          # noqa: F401,F403
from cameras import cameras

CAM = cameras()
ROWS = load_sizes()
INFO = json.load(open(os.path.join(HERE, "..", "structures", "oriented", "_info.json")))
FIG_W, FIG_H = 7.2, 8.9
HALO = [pe.withStroke(linewidth=2.4, foreground="white")]
MINUS = "\u2212"
A_SC = (FIG_W - 0.3) / (9 * 44.0 + 16.0)                          # panel a: inches per Angstrom


def med(system, key):
    v = vals(ROWS, system, key)
    return float(np.median(v)) if len(v) else np.nan


def hr(system):
    """Median standing height as the integer that is printed, so printed differences add up."""
    return int(round(med(system, "height")))


def delta(d):
    return "0 Å" if abs(d) < 0.5 else f"{'+' if d > 0 else MINUS}{abs(d):.0f} Å"


def image(key, shrink=1.0):
    im = Image.open(os.path.join(FIGDIR, f"r_{key}.png")).convert("RGBA")
    if shrink != 1.0:
        im = im.resize((int(im.width * shrink), int(im.height * shrink)), Image.LANCZOS)
    return np.asarray(im)


def put(ax, arr, cam, x, y, z=3):
    l, r, b, t = cam["extent"]
    ax.imshow(arr, extent=[x + l, x + r, y + b, y + t], zorder=z, interpolation="lanczos",
              origin="upper")


# ------------------------------------------------------------------------------------- a
def panel_a(fig, top_in):
    c25, c12 = CAM["row25"], CAM["row12"]
    S25, S12, GAP = 44.0, 38.0, 16.0
    X_TOTAL = 9 * S25 + GAP
    Y12, Y25 = 0.0, 81.0
    YMIN, YMAX = -21.0, Y25 + 89.0 + 14.0
    w_in, h_in = X_TOTAL * A_SC, (YMAX - YMIN) * A_SC
    ax = fig.add_axes([0.15 / FIG_W, (FIG_H - top_in - h_in) / FIG_H, w_in / FIG_W, h_in / FIG_H])
    ax.set_xlim(0, X_TOTAL)
    ax.set_ylim(YMIN, YMAX)
    ax.set_aspect("equal")
    ax.axis("off")

    def xk(k, slot, split):
        return k * slot + slot / 2 + (GAP if k >= split else 0)

    rows = ((ORDER_25, c25, S25, 5, Y25, "25-mer", 25, 89.0),
            (ORDER_12, c12, S12, 4, Y12, "12-mer", 12, 47.0))
    for order, cam, slot, split, y0, tag, n_nt, win in rows:
        ax.add_patch(Rectangle((0, y0 - 3.4), len(order) * slot + GAP, 3.4, color=GOLD, lw=0,
                               zorder=1))
        top = y0 + win
        for k, key in enumerate(order):
            x = xk(k, slot, split)
            put(ax, image(key, 0.5), cam, x, y0)
            h = med(key, "height")
            ax.text(x, y0 + h + 3.0, f"{h:.0f} Å", ha="center", va="bottom", fontsize=6.3,
                    color=INK2, zorder=5, path_effects=HALO)
            ax.text(x, y0 - 6.0, NAME[key], ha="center", va="top", fontsize=6.6, color=INK,
                    fontweight="bold" if key.startswith("duplex") else "normal", zorder=5)
            ax.text(x, y0 - 11.6, f"pLDDT {med(key, 'plddt'):.0f}", ha="center", va="top",
                    fontsize=5.8, color=MUTED, zorder=5)
        x_free = xk(0, slot, split) - slot / 2
        x_dup = xk(split, slot, split) - slot / 2
        yh = top + 4.5
        for xa, nn, lab in ((x_free, split, f"{tag} free strands"),
                            (x_dup, len(order) - split, f"{tag} duplexes")):
            xb = xa + nn * slot
            ax.plot([xa + 2, xb - 2], [yh, yh], color=FAINT, lw=0.7, zorder=2)
            ax.text((xa + xb) / 2, yh + 1.6, lab, ha="center", va="bottom", fontsize=6.9,
                    color=INK2, fontweight="bold")
            if "free" in lab:      # how tall a fully stretched strand would be (6.3 A per nucleotide)
                ax.text(xa + 3, yh - 1.8, f"fully extended: {(n_nt - 1) * 6.3:.0f} Å", ha="left",
                        va="top", fontsize=5.6, color=MUTED)
    # DNA duplex height carried across each duplex group
    for order, slot, split, y0, ref in ((ORDER_25, S25, 5, Y25, "duplex_capture_ON_sxtA4"),
                                        (ORDER_12, S12, 4, Y12, "duplex_ON1_ON2")):
        hh = med(ref, "height")
        xa = xk(split, slot, split) - slot / 2
        ax.plot([xa, xa + (len(order) - split) * slot], [y0 + hh, y0 + hh], color=FAINT, lw=0.6,
                ls=(0, (3, 2.5)), zorder=2)
    # key: scale bar and colours, in the free corner of the 12-mer row
    xs = 8 * S12 + GAP + 18
    ax.plot([xs, xs + 20], [34, 34], color=INK, lw=1.6, solid_capstyle="butt")
    ax.text(xs + 10, 36.5, "20 Å", ha="center", va="bottom", fontsize=6.6, color=INK)
    for i, (c, t) in enumerate(((DNA_C, "DNA"), (OME_C, "2′-OMe"), (LNA_C, "LNA"),
                                (DNA_L, "partner strand"))):
        yy = 25 - i * 7.4
        ax.add_patch(Rectangle((xs, yy - 2.2), 4.4, 4.4, color=c, lw=0))
        ax.text(xs + 7, yy, t, ha="left", va="center", fontsize=6.2, color=INK2)
    ax.text(xs, -6.0, "solid: best model\ntranslucent: the others", ha="left", va="top",
            fontsize=5.8, color=MUTED, linespacing=1.3)
    ps.panel_letter(ax, "a", dx=-0.012, dy=1.0)
    return top_in + h_in


# ---------------------------------------------------------------------------------- b, c
OV_SC = 0.038                                                     # inches per Angstrom
OV_HALF = 14.0                                                    # shown window: +-14 A


def overlay_axes(fig, left_in, base_in, key):
    """Axes for an overlay image whose surface (y = 0) sits `base_in` below the figure top."""
    cam = CAM["row25" if key == "25" else "row12"]
    y1, y0 = (89.0 if key == "25" else 47.0), -3.0
    w_in, h_in = 2 * OV_HALF * OV_SC, (y1 - y0) * OV_SC
    ax = fig.add_axes([left_in / FIG_W, (FIG_H - base_in - 3.0 * OV_SC) / FIG_H, w_in / FIG_W,
                       h_in / FIG_H])
    im = np.asarray(Image.open(os.path.join(FIGDIR, f"r_overlay_{key}.png")).convert("RGBA"))
    l, r, b, t = cam["extent"]
    ax.imshow(im, extent=[l, r, b, t], interpolation="lanczos", zorder=3)
    ax.add_patch(Rectangle((-OV_HALF, -3.4), 2 * OV_HALF, 3.4, color=GOLD, lw=0, zorder=1))
    ax.set_xlim(-OV_HALF, OV_HALF)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax, w_in, h_in


def tip_markers(ax, systems, ref, arrow=True):
    """Dashed line at the reference tip height, a coloured tick per system just outside."""
    href = med(ref, "height")
    ax.plot([-OV_HALF, OV_HALF + 1.0], [href, href], color=FAINT, lw=0.6, ls=(0, (3, 2.5)),
            zorder=2, clip_on=False)
    xr = OV_HALF + 1.0
    hs = {k: med(k, "height") for k in systems}
    shown = {k: hr(k) for k in systems}
    for k in systems:
        ax.plot([xr, xr + 3.4], [hs[k], hs[k]], color=SYSCOL[k], lw=1.5, zorder=6, clip_on=False,
                solid_capstyle="butt")
    lo = min(hs, key=hs.get)
    if arrow and hs[ref] - hs[lo] >= 3.0:
        xa = xr + 6.2
        ax.annotate("", xy=(xa, hs[lo]), xytext=(xa, hs[ref]), annotation_clip=False,
                    arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.7, mutation_scale=5,
                                    shrinkA=0, shrinkB=0))
        ax.text(xa + 1.8, (hs[ref] + hs[lo]) / 2, delta(shown[lo] - shown[ref]), fontsize=6.4,
                color=INK2, va="center", ha="left", clip_on=False)


def table(fig, left_in, top_in, width_in, groups):
    """groups: (title, members, drawn, ref). Hollow swatch = not drawn in the overlay."""
    ROW = 0.205
    n = 1 + sum(1 + len(g[1]) for g in groups)
    h_in = n * ROW + 0.04
    ax = fig.add_axes([left_in / FIG_W, (FIG_H - top_in - h_in) / FIG_H, width_in / FIG_W,
                       h_in / FIG_H])
    ax.axis("off")
    ax.set_xlim(0, width_in)
    ax.set_ylim(0, h_in)
    cols = {"h": width_in * 0.60, "d": width_in * 0.79, "r": width_in * 0.995}
    yrow = lambda i: h_in - (i + 0.5) * ROW
    for key, lab in (("h", "height"), ("d", "vs DNA"), ("r", "C1′ RMSD")):
        ax.text(cols[key], yrow(0), lab, ha="right", va="center", fontsize=6.3, color=MUTED)
    ax.plot([0, width_in], [yrow(0) - ROW * 0.55] * 2, color=FAINT, lw=0.6)
    i = 1
    for title, members, drawn, ref in groups:
        ax.text(0, yrow(i), title, ha="left", va="center", fontsize=6.6, color=INK2,
                fontweight="bold")
        i += 1
        for k in members:
            y = yrow(i)
            kw = dict(color=SYSCOL[k], lw=0) if k in drawn else dict(fill=False, ec=SYSCOL[k],
                                                                      lw=0.8)
            ax.add_patch(Rectangle((0.02, y - 0.05), 0.10, 0.10, **kw))
            ax.text(0.20, y, NAME[k], ha="left", va="center", fontsize=6.8, color=INK)
            ax.text(cols["h"], y, f"{hr(k)} Å", ha="right", va="center", fontsize=6.8, color=INK)
            rm = INFO.get(k, {}).get("overlay_rmsd_global")
            ax.text(cols["d"], y, "—" if k == ref else delta(hr(k) - hr(ref)), ha="right", va="center",
                    fontsize=6.8, color=INK2)
            ax.text(cols["r"], y, "—" if k == ref or rm is None else f"{rm:.1f} Å", ha="right",
                    va="center", fontsize=6.8, color=INK2)
            i += 1
    return h_in


def note(fig, left_in, top_in, text, chars):
    wrapped = textwrap.fill(text, chars)
    fig.text(left_in / FIG_W, (FIG_H - top_in) / FIG_H, wrapped, fontsize=6.4, color=INK2,
             va="top", ha="left", linespacing=1.4)
    return len(wrapped.split("\n")) * 6.4 * 1.4 / 72


def main():
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    bottom_a = panel_a(fig, 0.18)

    M25 = ["duplex_capture_ON_sxtA4", "duplex_capture_mON_sxtA4",
           "duplex_capture_L5_ON_sxtA4", "duplex_capture_m5_ON_sxtA4"]
    M12 = ["duplex_ON1_ON2", "duplex_mON1_ON2", "duplex_ON1_mON2", "duplex_mON1_mON2"]
    D12 = ["duplex_ON1_ON2", "duplex_mON1_mON2"]                 # drawn in the 12-mer overlay

    top_b = bottom_a + 0.46
    base = top_b + 89.0 * OV_SC                                   # y = 0 of both overlays
    # b: 25-mer overlay, c: 12-mer overlay, baselines aligned, same scale
    L_b, L_c = 0.42, 2.12
    ax_b, w_b, _ = overlay_axes(fig, L_b, base, "25")
    tip_markers(ax_b, M25, M25[0])
    ax_c, w_c, h_c = overlay_axes(fig, L_c, base, "12")
    tip_markers(ax_c, D12, D12[0], arrow=False)
    for ax, lab, title in ((ax_b, "b", "25-mer duplexes"), (ax_c, "c", "12-mer duplexes")):
        ax.text(-0.30, 1.02, lab, transform=ax.transAxes, ha="left", va="baseline", fontsize=11,
                fontweight="bold", color=INK)
        ax.text(0.0, 1.02, title, transform=ax.transAxes, ha="left", va="baseline", fontsize=7.0,
                color=INK, fontweight="bold")

    # table + notes, right-hand column
    x_t = 3.80
    w_t = FIG_W - x_t - 0.10
    th = table(fig, x_t, top_b + 0.05, w_t,
               [("25-mer duplexes", M25, M25, M25[0]), ("12-mer duplexes", M12, D12, M12[0])])
    r = lambda k: INFO[k]["overlay_rmsd_global"]
    st = lambda k: med(k, "stack")
    dmax = max(abs(hr(M25[2]) - hr(M25[0])), abs(hr(M25[3]) - hr(M25[0])))
    y = top_b + 0.05 + th + 0.18
    used = note(fig, x_t, y,
                f"25-mer: the all-2′-OMe probe forms a shorter A-form stack ({st(M25[1]):.0f} against "
                f"{st(M25[0]):.0f} Å of base pairs), so its free tip stands {hr(M25[0]) - hr(M25[1])} Å "
                f"lower. Modifying only the five 3′-terminal bases barely changes the duplex: L5 and "
                f"m5 superpose on the DNA duplex within {r(M25[2]):.1f} and {r(M25[3]):.1f} Å C1′ RMSD "
                f"and stand within {max(1, round(dmax)):.0f} Å of its height.", 74)
    y += used + 0.12
    stk = [st(k) for k in M12[1:]]
    used2 = note(fig, x_t, y,
         f"12-mer: all four duplexes fill the same {min(hr(k) for k in M12)}–"
         f"{max(hr(k) for k in M12)} Å envelope, because in the A-form models the terminal "
         f"phosphate oxygens overhang a shorter base-pair stack ({st(M12[0]):.0f} Å for DNA, "
         f"{min(stk):.0f}–{max(stk):.0f} Å with 2′-OMe). Only the two extremes are drawn.", 74)
    cap_top = max(base + 0.30, y + used2 + 0.16)                   # below the image and the notes

    cap = ("Boltz-2, 3 seeds × 5 diffusion samples per system (15 models); the 5′-thiol-C6 linker is "
           "not modelled. Structures stand on the electrode (gold), anchored by the 5′ end of the thiolated "
           "strand (sxtA4 carries no thiol and stands on its own long axis), at one scale in a; b and c share "
           f"a {OV_SC / A_SC:.1f}× larger one. Height is the extent along the "
           "helix axis (duplexes) or along the 5′-phosphorus-to-centroid direction (free strands); height and "
           "pLDDT are medians over the 15 models. a: solid = highest-pLDDT model, translucent = the others. "
           "b, c: best model of each system, aligned on the first four base pairs at the anchored end; RMSD over "
           "all C1′ atoms after a least-squares fit. " + DAGGER)
    fig.text(0.15 / FIG_W, (FIG_H - cap_top) / FIG_H, textwrap.fill(cap, 196),
             fontsize=5.6, color=MUTED, va="top", ha="left", linespacing=1.45)
    save(fig, "fig_structures")


if __name__ == "__main__":
    main()
