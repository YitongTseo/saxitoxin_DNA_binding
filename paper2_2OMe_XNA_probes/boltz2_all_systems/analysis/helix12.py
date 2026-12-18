#!/usr/bin/env python3
"""
The helical quantities quoted in the 12-mer manuscript text, for the Boltz-2 AND the AlphaFold 3
models of the four ON1:ON2 duplexes, computed by the same code (af3_duplex_jobs/analysis/duplexutil.py;
strands identified by sequence, never by chain letter) -> ../data_export/helix_12mer.csv

  twist_deg, helical_rise_A     mean over the 11 base-pair steps (screw-axis definition)
  hollow_core_radius_A          shortest distance from any base-ring atom to the helical axis
  pct_north_ON1, pct_north_ON2  share of each strand's sugars in the C3'-endo (North) sector,
                                P in [270,360) u [0,90)   (Altona-Sundaralingam pseudorotation)
  median_P_ON1, median_P_ON2    circular median would be needed for a mean; the plain median of
                                the 12 phase angles is reported only as a rough guide
  charge_density_e_per_A        2e / helical rise  (two phosphate charges per base pair)
  manning_xi, condensed_fraction_theta, residual_charge_e
                                xi = l_B * lambda / e with l_B = 7.13 A;  theta = 1 - 1/xi;
                                residual = -24 (1 - theta) e

Run from inside analysis/:   python3 helix12.py
"""
import os, sys, glob, csv, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DUP = os.path.normpath(os.path.join(HERE, "..", "..", "af3_duplex_jobs", "analysis"))
sys.path.insert(0, DUP)                      # NOT geom.py: that one puts a different cifutil first
import duplexutil as du                      # noqa: E402

LB = 7.13
AF3_NAME = {"DNA-DNA": "ON1:ON2", "XNA-DNA": "mON1:ON2", "DNA-XNA": "ON1:mON2", "XNA-XNA": "mON1:mON2"}
BZ_NAME = {"duplex_ON1_ON2": "ON1:ON2", "duplex_mON1_ON2": "mON1:ON2",
           "duplex_ON1_mON2": "ON1:mON2", "duplex_mON1_mON2": "mON1:mON2"}


def hollow_core(D):
    c, z, _ = du.helix_axis(D)
    B = np.array([D[s][i]["atoms"][a] for s in ("ON1", "ON2") for i in sorted(D[s])
                  for a in du.RING[du.CANON[D[s][i]["comp"]]] if a in D[s][i]["atoms"]])
    w = B - c
    return float(np.linalg.norm(w - np.outer(w @ z, z), axis=1).min())


def north(P):
    P = np.asarray(P) % 360
    return 100.0 * float(np.mean((P >= 270) | (P < 90)))


def measure(path):
    D, _ = du.load(path)
    tw, hr = du.helical(D)[:2]
    lam = 2.0 / hr.mean()
    xi = LB * lam
    th = 1 - 1 / xi
    p1, p2 = du.puckers(D, "ON1"), du.puckers(D, "ON2")
    return dict(twist_deg=tw.mean(), helical_rise_A=hr.mean(), hollow_core_radius_A=hollow_core(D),
                pct_north_ON1=north(p1), pct_north_ON2=north(p2),
                median_P_ON1=float(np.median(p1 % 360)), median_P_ON2=float(np.median(p2 % 360)),
                charge_density_e_per_A=lam, manning_xi=xi, condensed_fraction_theta=th,
                residual_charge_e=-24 * (1 - th))


def main():
    jobs = []
    for f in sorted(glob.glob(os.path.join(DUP, "..", "structures", "*_seed*_model*.cif"))):
        b = os.path.basename(f)
        jobs.append(("AlphaFold 3", AF3_NAME[b.split("_")[0]], int(b.split("_seed")[1].split("_model")[0]),
                     int(b.split("_model")[1][:-4]), f))
    for key, name in BZ_NAME.items():
        for f in sorted(glob.glob(os.path.join(HERE, "..", "structures", key, "*.cif"))):
            b = os.path.basename(f)
            jobs.append(("Boltz-2", name, int(b.split("_seed")[1].split("_model")[0]),
                         int(b.split("_model")[1][:-4]), f))
    rows = []
    for src, name, seed, model, f in jobs:
        r = measure(f)
        rows.append(dict(source=src, duplex=name, seed=seed, model=model,
                         **{k: round(float(v), 4) for k, v in r.items()}))
    out = os.path.join(HERE, "..", "data_export", "helix_12mer.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote data_export/helix_12mer.csv ({len(rows)} models)\n")

    cols = [("helical_rise_A", "rise Å", "{:.2f}"), ("twist_deg", "twist°", "{:.1f}"),
            ("hollow_core_radius_A", "core Å", "{:.1f}"), ("pct_north_ON1", "%N ON1", "{:.0f}"),
            ("pct_north_ON2", "%N ON2", "{:.0f}"), ("charge_density_e_per_A", "λ e/Å", "{:.3f}"),
            ("manning_xi", "ξ", "{:.2f}"), ("condensed_fraction_theta", "θ", "{:.3f}")]
    print(f"{'duplex':12s}{'source':13s}{'n':>3s}" + "".join(f"{c[1]:>12s}" for c in cols))
    for name in BZ_NAME.values():
        for src in ("AlphaFold 3", "Boltz-2"):
            g = [r for r in rows if r["duplex"] == name and r["source"] == src]
            cells = "".join(f"{c[2].format(np.mean([r[c[0]] for r in g])):>7s}±{np.std([r[c[0]] for r in g]):<4.2f}" for c in cols)
            print(f"{name:12s}{src:13s}{len(g):>3d}{cells}")


if __name__ == "__main__":
    main()
