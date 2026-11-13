"""Shared publication figure style: Helvetica, vector-safe output, one palette."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DNA_C  = "#2a78d6"     # DNA strand / B-form
OME_C  = "#eb6834"     # 2'-OMe strand / A-form
METHYL = "#9e1717"
INK    = "#111111"
INK2   = "#3f3f3f"
MUTED  = "#7a7a7a"
FAINT  = "#c9c9c9"
SURF   = "#ffffff"

GROUPS = ['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
LABEL  = {'DNA-DNA':'DNA : DNA','XNA-DNA':"2′-OMe : DNA",
          'DNA-XNA':"DNA : 2′-OMe",'XNA-XNA':"2′-OMe : 2′-OMe"}
GCOL   = {'DNA-DNA':DNA_C,'XNA-DNA':OME_C,'DNA-XNA':OME_C,'XNA-XNA':OME_C}

# Strand names as used in the assay. ON1/ON2 are the DNA oligos, mON1/mON2 the same
# sequences as fully 2'-O-methyl RNA (T -> U). Scenario keys are <ON1 chemistry>-<ON2 chemistry>.
STRANDS = {'DNA-DNA':('ON1','ON2'),  'XNA-DNA':('mON1','ON2'),
           'DNA-XNA':('ON1','mON2'), 'XNA-XNA':('mON1','mON2')}
NAME    = {sc:f"{a} : {b}" for sc,(a,b) in STRANDS.items()}
# hue = chemistry (blue DNA, orange 2'-OMe); shade = strand (ON1 dark, ON2 light), so the
# two strands stay distinguishable in the DNA:DNA and 2'-OMe:2'-OMe duplexes as well
SCOL    = {'ON1':"#184f9c", 'ON2':"#7db5ee", 'mON1':"#c9480f", 'mON2':"#f7a56e"}
# same hues darkened for text, so labels on the light strands stay readable on white
SCOL_INK= {'ON1':"#184f9c", 'ON2':"#2f72c4", 'mON1':"#b23f0c", 'mON2':"#d96a2a"}
SEQ     = {'ON1':"GTTTCCACGGGA", 'ON2':"TCCCGTGGAAAC", 'mON1':"GUUUCCACGGGA", 'mON2':"UCCCGUGGAAAC"}

def apply():
    plt.rcParams.update({
        'font.family'      : 'sans-serif',
        'font.sans-serif'  : ['Helvetica','Arial','DejaVu Sans'],
        'font.size'        : 8,
        'axes.labelsize'   : 8,
        'axes.titlesize'   : 9,
        'xtick.labelsize'  : 7.5,
        'ytick.labelsize'  : 7.5,
        'legend.fontsize'  : 8,
        'axes.linewidth'   : 0.7,
        'xtick.major.width': 0.7,
        'ytick.major.width': 0.7,
        'xtick.major.size' : 3,
        'ytick.major.size' : 3,
        'axes.edgecolor'   : INK2,
        'text.color'       : INK,
        'axes.labelcolor'  : INK2,
        'xtick.color'      : INK2,
        'ytick.color'      : INK2,
        'figure.facecolor' : SURF,
        'axes.facecolor'   : SURF,
        'savefig.facecolor': SURF,
        'pdf.fonttype'     : 42,     # embed as TrueType so editors can still edit text
        'ps.fonttype'      : 42,
        'svg.fonttype'     : 'none',
        # keep maths in the same face -- the default mathtext falls back to DejaVu,
        # which shows up as a second font in the PDF and reads as sloppy typesetting
        'mathtext.fontset' : 'custom',
        'mathtext.rm'      : 'Helvetica',
        'mathtext.it'      : 'Helvetica:italic',
        'mathtext.bf'      : 'Helvetica:bold',
    })

def panel_letter(ax, letter, dx=-0.13, dy=1.045):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=11, fontweight='bold',
            color=INK, ha='left', va='top')

def save(fig, stem):
    for ext, kw in (('png', dict(dpi=600)), ('pdf', {})):
        fig.savefig(f'../figures/{stem}.{ext}', bbox_inches='tight', pad_inches=0.03, **kw)
    print(f"  wrote ../figures/{stem}.png and .pdf")


def curved_polar_text(ax, text, r, theta_center_deg, color, fontsize,
                      flip=False, halo=1.8, zorder=8):
    """Lay `text` out along the arc of radius `r` on a polar axes, one glyph at a time.

    Assumes the axes uses set_theta_zero_location('N') and set_theta_direction(-1),
    for which a point at theta maps to screen angle (90 - theta), so text tangent to
    the circle needs rotation = -theta (or -theta + 180 to read the other way round).

    Glyph widths are measured with the real renderer rather than estimated, and the
    per-glyph angular step is width_px / r_px -- a ratio, so it is dpi-independent and
    survives saving at a different dpi.
    """
    import numpy as np
    import matplotlib.patheffects as pe
    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    bb = ax.get_window_extent()
    R_px = min(bb.width, bb.height) / 2.0
    r_px = (r / ax.get_ylim()[1]) * R_px

    widths = []
    for ch in text:
        probe = ax.text(0, 0, ch, fontsize=fontsize)
        widths.append(probe.get_window_extent(rend).width or fontsize * 0.30)
        probe.remove()

    span = np.degrees(sum(widths) / r_px)
    seq = list(zip(text, widths))
    if flip:
        seq = seq[::-1]
    a = theta_center_deg - span / 2.0
    for ch, w in seq:
        wdeg = np.degrees(w / r_px)
        th = a + wdeg / 2.0
        ax.text(np.radians(th), r, ch,
                rotation=(-th + 180) if flip else -th,
                rotation_mode='anchor', ha='center', va='center',
                fontsize=fontsize, color=color, zorder=zorder,
                path_effects=[pe.withStroke(linewidth=halo, foreground='white')])
        a += wdeg
