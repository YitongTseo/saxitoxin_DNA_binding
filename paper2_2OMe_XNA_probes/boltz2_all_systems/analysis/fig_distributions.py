#!/usr/bin/env python3
"""
Figure: distributions of the predicted sizes (one dot per Boltz-2 model, 15 per system).

  a-d  Largest dimension, radius of gyration, standing height, pLDDT for all 17 systems.
  e    Duplex base-pair stack length against idealised B- and A-form helices.
  f    How compact the free strands are: 5'->3' end-to-end distance / fully extended length.
  g    25-mer probes: where the 3'-terminal five nucleotides sit relative to the other twenty.

Needs data_export/sizes.csv (analysis/sizes.py). Run from inside analysis/:
    python3 fig_distributions.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from figstyle import *                                          # noqa: F401,F403

ROWS = load_sizes()
try:                                      # AlphaFold 3 models measured the same way (af3_sizes.py)
    AF3 = load_sizes("sizes_af3.csv")
except FileNotFoundError:
    AF3 = []
AF_BY = {}
for r in AF3:
    AF_BY.setdefault(r["system"], []).append(r)
BY = {}
for r in ROWS:
    BY.setdefault(r["system"], []).append(r)
for k in BY:
    BY[k].sort(key=lambda r: (r["seed"], r["model"]))

FIG_W, FIG_H = 7.2, 8.3
PITCH = 0.186                                                    # inches per row slot
BAND = "#f4f4f1"
MINUS = "\u2212"
CONTOUR_PER_NT = 6.3                                             # A per nucleotide, stretched strand
N_NT = {"ss_ON1": 12, "ss_ON2": 12, "ss_mON1": 12, "ss_mON2": 12, "ss_capture_ON": 25,
        "ss_capture_mON": 25, "ss_capture_L5_ON": 25, "ss_capture_m5_ON": 25, "ss_sxtA4": 25}
SHORT = lambda k: NAME[k].replace("Capture ", "")

G25_FREE = ("25-mer free strands", ORDER_25[:5])
G25_DUP = ("25-mer duplexes", ORDER_25[5:])
G12_FREE = ("12-mer free strands", ORDER_12[:4])
G12_DUP = ("12-mer duplexes", ORDER_12[4:])


# ---------------------------------------------------------------------------------- drawing
def kde(v, grid, h):
    z = (grid[:, None] - v[None, :]) / h
    return np.exp(-0.5 * z ** 2).sum(1) / (len(v) * h * np.sqrt(2 * np.pi))


def cloud(ax, y, v, color, span, best=None, label=True, fmt="{:.0f}", seed=0):
    """Half-violin above, the 15 models as dots below, median bar, median printed at the right."""
    v = np.asarray(v, float)
    if len(v) == 0:
        return
    h = max(1.06 * (v.std(ddof=1) if len(v) > 1 else 0) * len(v) ** -0.2, 0.012 * span)
    g = np.linspace(v.min() - 3 * h, v.max() + 3 * h, 240)
    d = kde(v, g, h)
    d = d / d.max() * 0.40
    ax.fill_between(g, y + 0.07, y + 0.07 + d, color=color, alpha=0.28, lw=0, zorder=2)
    ax.plot(g, y + 0.07 + d, color=color, lw=0.7, zorder=3, solid_joinstyle="round")
    jit = np.random.default_rng(seed).uniform(-0.075, 0.075, len(v))
    ax.scatter(v, y - 0.14 + jit, s=6.5, color=color, alpha=0.9, lw=0, zorder=4)
    if best is not None:
        ax.scatter([v[best]], [y - 0.14 + jit[best]], s=15, facecolor="none", edgecolor=INK,
                   lw=0.7, zorder=5)
    m = float(np.median(v))
    ax.plot([m, m], [y - 0.31, y + 0.07], color=INK, lw=1.25, zorder=6, solid_capstyle="butt")
    if label:
        ax.text(0.992, y - 0.06, fmt.format(m), transform=ax.get_yaxis_transform(), ha="right",
                va="center", fontsize=5.9, color=INK2, zorder=7)


def af3(ax, y, key, metric, scale=1.0):
    """Hollow diamond at the AlphaFold 3 median of the same system, where AF3 models exist."""
    v = np.array([r[metric] for r in AF_BY.get(key, [])], float)
    v = v[~np.isnan(v)]
    if len(v):
        ax.scatter([np.median(v) * scale], [y - 0.14], marker="D", s=14, facecolor="white",
                   edgecolor=INK, lw=0.8, zorder=8)


def key_row(fig, y_in):
    """One-line legend for the glyphs used in every panel."""
    ax = fig.add_axes([0, (FIG_H - y_in - 0.12) / FIG_H, 1, 0.12 / FIG_H])
    ax.axis("off")
    ax.set_xlim(0, FIG_W)
    ax.set_ylim(-1, 1)
    x = 1.08
    ax.scatter([x], [0], s=6.5, color=MUTED, lw=0)
    ax.text(x + 0.09, 0, "one Boltz-2 model (15 per system)", va="center", fontsize=6.0, color=INK2)
    x += 2.05
    ax.scatter([x], [0], s=15, facecolor="none", edgecolor=INK, lw=0.7)
    ax.text(x + 0.09, 0, "highest pLDDT (solid in Fig. 1)", va="center", fontsize=6.0, color=INK2)
    x += 1.92
    ax.plot([x, x], [-0.75, 0.75], color=INK, lw=1.25, solid_capstyle="butt")
    ax.text(x + 0.07, 0, "median", va="center", fontsize=6.0, color=INK2)
    x += 0.72
    ax.scatter([x], [0], marker="D", s=14, facecolor="white", edgecolor=INK, lw=0.8)
    ax.text(x + 0.09, 0, "AlphaFold 3 median, where AF3 models exist", va="center",
            fontsize=6.0, color=INK2)


def layout(groups, n_slots, top_in):
    """y (data) for every system and every heading; data y runs upward, slot 0 at the top."""
    ys, heads, band = {}, [], []
    slot = 0
    for title, members in groups:
        heads.append((title, n_slots - slot - 0.5))
        slot += 1
        first = slot
        for k in members:
            ys[k] = n_slots - slot - 0.5
            slot += 1
        band.append((n_slots - slot, n_slots - first))           # y range of the group's rows
    return ys, heads, band


def make_axes(fig, left_in, top_in, width_in, n_slots):
    h = n_slots * PITCH
    ax = fig.add_axes([left_in / FIG_W, (FIG_H - top_in - h) / FIG_H, width_in / FIG_W,
                       h / FIG_H])
    ax.set_ylim(0, n_slots)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(FAINT)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.tick_params(axis="x", colors=MUTED, labelsize=6.0, length=2.2, width=0.5, pad=1.5)
    ax.grid(axis="x", color="#e7e7e3", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    return ax


def shade(ax, bands):
    for i, (lo, hi) in enumerate(bands):
        if i % 2 == 0:
            ax.add_patch(Rectangle((-1e3, lo), 2e3, hi - lo, color=BAND, lw=0, zorder=0))


def labels(fig, ys, heads, left_in, top_in, n_slots, right_edge_in):
    """System names right-aligned in the label column, group headings left-aligned above groups."""
    for k, y in ys.items():
        yy = top_in + (n_slots - y) * PITCH
        fig.text((right_edge_in - 0.07) / FIG_W, (FIG_H - yy) / FIG_H, SHORT(k) if k.startswith("ss_") else NAME[k],
                 ha="right", va="center", fontsize=6.6, color=INK,
                 fontweight="bold" if k.startswith("duplex") else "normal")
    for title, y in heads:
        yy = top_in + (n_slots - y) * PITCH
        fig.text(left_in / FIG_W, (FIG_H - yy) / FIG_H, title, ha="left", va="center",
                 fontsize=6.7, color=INK2, fontweight="bold")


def data(key, metric):
    return np.array([r[metric] for r in BY[key]], float)


def best_idx(key):
    return int(np.nanargmax([r["plddt"] for r in BY[key]]))


def title(fig, x_in, y_in, letter, text):
    fig.text(x_in / FIG_W, (FIG_H - y_in) / FIG_H, letter, fontsize=10.5, fontweight="bold",
             color=INK, ha="left", va="baseline")
    fig.text((x_in + 0.17) / FIG_W, (FIG_H - y_in) / FIG_H, text, fontsize=6.9, color=INK,
             ha="left", va="baseline", fontweight="bold")


# -------------------------------------------------------------------------------- top block
def top_block(fig):
    groups = [G25_FREE, G25_DUP, G12_FREE, G12_DUP]
    n_slots = sum(1 + len(g[1]) for g in groups)
    ys, heads, band = layout(groups, n_slots, 0)
    L0, PW, GAPX = 1.08, 1.37, 0.13
    top_in = 0.52
    specs = [("dmax", "a", "Largest dimension (Å)"), ("rg", "b", "Radius of gyration (Å)"),
             ("height", "c", "Standing height (Å)"), ("plddt", "d", "Mean pLDDT")]
    axes = []
    for i, (metric, letter, text) in enumerate(specs):
        left = L0 + i * (PW + GAPX)
        ax = make_axes(fig, left, top_in, PW, n_slots)
        allv = np.concatenate([data(k, metric) for k in ys])
        lo, hi = np.nanmin(allv), np.nanmax(allv)
        step = {"dmax": 10, "rg": 5, "height": 10, "plddt": 10}[metric]
        lo = np.floor((lo - 0.04 * (hi - lo)) / step) * step
        hi_data = np.ceil((hi + 0.03 * (hi - lo)) / step) * step
        hi = hi_data + 0.17 * (hi_data - lo)                      # headroom for the printed median
        ax.set_xlim(lo, hi)
        ax.set_xticks(np.arange(lo, hi_data + 0.1, step if (hi_data - lo) / step <= 6 else 2 * step))
        shade(ax, band)
        span = hi - lo
        for n, k in enumerate(ys):
            cloud(ax, ys[k], data(k, metric), SYSCOL[k], span, best=best_idx(k), seed=n + 1)
            if metric != "plddt":                   # pLDDT is not calibrated the same way in the two models
                af3(ax, ys[k], k, metric)
        title(fig, left - (0.02 if i else 0.0), top_in - 0.17, letter, text)
        axes.append(ax)
    labels(fig, ys, heads, 0.05, top_in, n_slots, L0)
    return top_in + n_slots * PITCH


# ----------------------------------------------------------------------------- bottom block
def bottom_block(fig, top_in):
    PW = 1.28
    xs = [0.98, 3.20, 5.41]
    # e: stack length against idealised helices
    gE = [G25_DUP, G12_DUP]
    # f: compactness of the free strands
    gF = [G25_FREE, G12_FREE]
    # g: the 3'-terminal five nucleotides relative to the other twenty
    P25 = ["capture_ON", "capture_mON", "capture_L5_ON", "capture_m5_ON"]
    gG = [("probe alone", [f"ss_{p}" for p in P25]),
          ("probe in duplex with sxtA4", [f"duplex_{p}_sxtA4" for p in P25])]
    n_slots = 11
    panels = []
    for (letter, text, groups, x0) in (("e", "Base-pair stack length (Å)", gE, xs[0]),
                                       ("f", "End-to-end ÷ stretched length", gF, xs[1]),
                                       ("g", "Tail offset (Å)", gG, xs[2])):
        ys, heads, band = layout(groups, n_slots, 0)
        ax = make_axes(fig, x0, top_in + 0.34, PW, n_slots)
        shade(ax, band)
        title(fig, x0 - 0.88, top_in + 0.17, letter, text)
        labels(fig, ys, heads, x0 - 0.88, top_in + 0.34, n_slots, x0)
        panels.append((letter, ax, ys, band, groups))

    # e ----------------------------------------------------------------------------------
    _, ax, ys, band, groups = panels[0]
    ax.set_xlim(22, 100)
    ax.set_xticks([30, 40, 50, 60, 70, 80, 90])
    for (title_, members), (lo, hi) in zip(groups, band):
        n_bp = 25 if "25" in title_ else 12
        for rise, col, lab in ((3.4, DNA_C, "B"), (2.8, OME_C, "A")):
            x = (n_bp - 1) * rise
            ax.plot([x, x], [lo + 0.08, hi - 0.08], color=col, lw=0.9, ls=(0, (2.4, 1.8)), zorder=3)
            ax.text(x, hi + 0.04, lab, color=col, fontsize=5.8, ha="center", va="bottom",
                    fontweight="bold", clip_on=False)
    for n, k in enumerate(ys):
        cloud(ax, ys[k], data(k, "stack"), SYSCOL[k], 78, best=best_idx(k), seed=30 + n)
        af3(ax, ys[k], k, "stack")

    # f ----------------------------------------------------------------------------------
    _, ax, ys, band, groups = panels[1]
    fr = {k: data(k, "end_to_end") / ((N_NT[k] - 1) * CONTOUR_PER_NT) for k in ys}
    ax.set_xlim(0, 0.74)
    ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    ax.set_xticklabels(["0", "0.1", "0.2", "0.3", "0.4", "0.5", "0.6"])
    for (title_, members), (lo, hi) in zip(groups, band):
        n_nt = N_NT[members[0]]
        ax.text(0.02, hi + 0.5, f"stretched: {(n_nt - 1) * CONTOUR_PER_NT:.0f} Å", ha="left",
                va="center", fontsize=5.8, color=MUTED)
    for n, k in enumerate(ys):
        cloud(ax, ys[k], fr[k], SYSCOL[k], 0.74, best=best_idx(k), seed=60 + n, fmt="{:.2f}")
        af3(ax, ys[k], k, "end_to_end", 1.0 / ((N_NT[k] - 1) * CONTOUR_PER_NT))

    # g ----------------------------------------------------------------------------------
    _, ax, ys, band, groups = panels[2]
    ax.set_xlim(0, 56)
    ax.set_xticks([0, 10, 20, 30, 40, 50])
    lo, hi = band[1]
    for rise, col, lab in ((3.4, DNA_C, "B"), (2.8, OME_C, "A")):
        x = 12.5 * rise
        ax.plot([x, x], [lo + 0.08, hi - 0.08], color=col, lw=0.9, ls=(0, (2.4, 1.8)), zorder=3)
        ax.text(x, hi + 0.04, lab, color=col, fontsize=5.8, ha="center", va="bottom",
                fontweight="bold", clip_on=False)
    for n, k in enumerate(ys):
        cloud(ax, ys[k], data(k, "tail_offset"), SYSCOL[k], 48, best=best_idx(k), seed=90 + n)
        af3(ax, ys[k], k, "tail_offset")
    return top_in + 0.34 + n_slots * PITCH


def main():
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    key_row(fig, 0.06)
    bt = top_block(fig)
    bb = bottom_block(fig, bt + 0.30)
    cap = ("Each dot is one of the 15 Boltz-2 models of a system (3 seeds × 5 diffusion samples); the ring marks the "
           "highest-pLDDT model, which is the one drawn solid in Fig. 1; the bar and the number are the median; "
           "the profile is a Gaussian kernel density estimate. Dmax: largest distance between heavy atoms; "
           "Rg: radius of gyration of all heavy atoms; height: extent along the standing axis (helix axis for "
           "duplexes, 5′-phosphorus-to-centroid for free strands); pLDDT: mean over residues. e: C1′ extent along the "
           "helix axis, with idealised B-form (B, 3.4 Å per base-pair step) and A-form (A, 2.8 Å) helices dashed. "
           "f: C1′(first)–C1′(last) distance of the strand over the length of a fully stretched strand "
           f"({CONTOUR_PER_NT} Å per nucleotide). g: distance between the centroids of the C1′ atoms of nucleotides "
           "1–20 and 21–25 of the capture probe; dashed, the same distance in an ideal B- or A-form helix. "
           "Diamonds: median of the existing AlphaFold 3 models measured the same way (25 per 12-mer duplex, 15 per "
           "25-mer system; none exist for the 12-mer free strands or the L5/m5 probes). The two predictors agree to "
           "within 3 Å on the duplexes and differ by up to 14 Å (standing height) on the free strands, which also have "
           "low Boltz-2 pLDDT (system medians 52–89): read a free strand as one plausible compact state, not a measured ensemble. "
           + DAGGER)
    import textwrap
    fig.text(0.05 / FIG_W, (FIG_H - bb - 0.34) / FIG_H, textwrap.fill(cap, 196), fontsize=5.6,
             color=MUTED, va="top", ha="left", linespacing=1.45)
    save(fig, "fig_distributions")


if __name__ == "__main__":
    main()
