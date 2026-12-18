#!/usr/bin/env python3
"""
Helical twist and rise of the four Boltz-2 25-mer duplexes, per model -> ../data_export/helix_25mer.csv

Uses the same base-pair frames and screw-axis definition as the AlphaFold 3 capture-probe study
(af3_capture_probe_jobs/analysis/helixutil.py), so the numbers are comparable with it:
  twist_deg_per_step   mean rotation about the local helical axis per base-pair step
  rise_A               mean translation along that axis per step ("helical rise", not step rise)
  total_twist_deg      the sum over the 24 steps: how far the free end has turned relative to the
                       electrode end, which sets how far two helices drift out of register
  bp_per_turn          360 / twist

Run from inside analysis/:   python3 helix25.py
"""
import os, sys, glob, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "boltz2_partial_mod_25mer", "analysis")))
sys.argv = sys.argv[:1]
import compare as cp                                   # noqa: E402  (also registers the m5 sequence)

SYSTEMS = ["duplex_capture_ON_sxtA4", "duplex_capture_mON_sxtA4",
           "duplex_capture_L5_ON_sxtA4", "duplex_capture_m5_ON_sxtA4"]


def main():
    rows = []
    for key in SYSTEMS:
        for f in sorted(glob.glob(os.path.join(HERE, "..", "structures", key, "*.cif"))):
            base = os.path.basename(f)[:-4]
            seed = int(base.split("_seed")[1].split("_model")[0])
            model = int(base.split("_model")[1])
            D = cp.summarise(f)["_D"]
            tw, hr = cp.hu.helical(D)[:2]
            rows.append(dict(system=key, seed=seed, model=model,
                             twist_deg_per_step=round(float(tw.mean()), 3),
                             rise_A=round(float(hr.mean()), 3),
                             total_twist_deg=round(float(tw.sum()), 1),
                             bp_per_turn=round(360 / float(tw.mean()), 3)))
    out = os.path.join(HERE, "..", "data_export", "helix_25mer.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote data_export/helix_25mer.csv ({len(rows)} models)\n")
    print(f"{'system':30s}{'twist/step':>11s}{'rise':>7s}{'total twist':>13s}{'bp/turn':>9s}")
    ref = None
    for key in SYSTEMS:
        r = [x for x in rows if x["system"] == key]
        m = lambda c: float(np.mean([x[c] for x in r]))
        ref = ref or m("total_twist_deg")
        print(f"{key:30s}{m('twist_deg_per_step'):10.1f}°{m('rise_A'):7.2f}{m('total_twist_deg'):9.0f}°"
              f" ({m('total_twist_deg') - ref:+4.0f}°){m('bp_per_turn'):6.1f}")


if __name__ == "__main__":
    main()
