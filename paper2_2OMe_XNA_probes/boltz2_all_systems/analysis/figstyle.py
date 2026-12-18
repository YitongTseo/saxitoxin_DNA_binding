"""Shared look for the Boltz-2 size figures: palette, names, ordering, helpers."""
import os, sys, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..",
                                                 "af3_capture_probe_jobs", "analysis")))
import pubstyle as ps                                         # noqa: E402  (repo-wide style)

ps.apply()
INK, INK2, MUTED, FAINT = ps.INK, ps.INK2, ps.MUTED, ps.FAINT
DNA_C, OME_C = ps.DNA_C, ps.OME_C
LNA_C, TEAL_C = "#7b4fbd", "#2a9d8f"
DNA_L, OME_L = "#9cc9f5", "#f5b99c"
GOLD = "#e6d7a3"

# Colour = identity of a system in the charts and in the overlays (structure renders use the
# chemistry palette instead: blue DNA, orange 2'-OMe, purple LNA).
SYSCOL = {
    "ss_ON1": DNA_C, "ss_ON2": DNA_C, "ss_mON1": OME_C, "ss_mON2": OME_C,
    "duplex_ON1_ON2": DNA_C, "duplex_mON1_ON2": TEAL_C,
    "duplex_ON1_mON2": LNA_C, "duplex_mON1_mON2": OME_C,
    "ss_capture_ON": DNA_C, "ss_capture_mON": OME_C, "ss_capture_L5_ON": LNA_C,
    "ss_capture_m5_ON": TEAL_C, "ss_sxtA4": DNA_L,
    "duplex_capture_ON_sxtA4": DNA_C, "duplex_capture_mON_sxtA4": OME_C,
    "duplex_capture_L5_ON_sxtA4": LNA_C, "duplex_capture_m5_ON_sxtA4": TEAL_C,
}
NAME = {   # label as written in the manuscript; primes for 2'-OMe
    "ss_ON1": "ON1", "ss_ON2": "ON2", "ss_mON1": "mON1", "ss_mON2": "mON2",
    "duplex_ON1_ON2": "ON1 : ON2", "duplex_mON1_ON2": "mON1 : ON2",
    "duplex_ON1_mON2": "ON1 : mON2", "duplex_mON1_mON2": "mON1 : mON2",
    "ss_capture_ON": "Capture ON", "ss_capture_mON": "Capture mON",
    "ss_capture_L5_ON": "Capture L5-ON", "ss_capture_m5_ON": "Capture m5-ON",
    "ss_sxtA4": "sxtA4",
    "duplex_capture_ON_sxtA4": "ON : sxtA4", "duplex_capture_mON_sxtA4": "mON : sxtA4",
    "duplex_capture_L5_ON_sxtA4": "L5-ON : sxtA4 †",
    "duplex_capture_m5_ON_sxtA4": "m5-ON : sxtA4",
}
FLAGGED = {"duplex_capture_L5_ON_sxtA4"}       # Boltz-2 tears the LNA bridge in these models
DAGGER = ("† Boltz-2 stretches the LNA O2′–C6′ bridge bond in the duplex models "
          "(up to 3.2 Å, reference 1.42 Å): overall size is unaffected, the tail geometry is not.")

# display order, top to bottom / left to right: free strands then duplexes, 25-mer then 12-mer
ORDER_25 = ["ss_capture_ON", "ss_capture_mON", "ss_capture_L5_ON", "ss_capture_m5_ON",
            "ss_sxtA4", "duplex_capture_ON_sxtA4", "duplex_capture_mON_sxtA4",
            "duplex_capture_L5_ON_sxtA4", "duplex_capture_m5_ON_sxtA4"]
ORDER_12 = ["ss_ON1", "ss_ON2", "ss_mON1", "ss_mON2", "duplex_ON1_ON2", "duplex_mON1_ON2",
            "duplex_ON1_mON2", "duplex_mON1_mON2"]
FIGDIR = os.path.normpath(os.path.join(HERE, "..", "figures"))


def load_sizes(name="sizes.csv"):
    with open(os.path.join(HERE, "..", "data_export", name)) as fh:
        rows = list(csv.DictReader(fh))
    num = ("plddt", "dmax", "rg", "rg_P", "length", "width", "thickness", "anisotropy",
           "height", "stack", "end_to_end", "tail_offset", "seed", "model")
    for r in rows:
        for k in num:
            r[k] = float(r[k]) if r[k] not in ("", None) else np.nan
    return rows


def vals(rows, system, key):
    v = np.array([r[key] for r in rows if r["system"] == system], dtype=float)
    return v[~np.isnan(v)]


def save(fig, stem, dpi=500):
    os.makedirs(FIGDIR, exist_ok=True)
    fig.savefig(os.path.join(FIGDIR, f"{stem}.png"), dpi=dpi, bbox_inches="tight",
                pad_inches=0.04)
    fig.savefig(os.path.join(FIGDIR, f"{stem}.pdf"), bbox_inches="tight", pad_inches=0.04)
    print(f"wrote figures/{stem}.png and .pdf")
