#!/usr/bin/env python3
"""
Measure the size and shape of every Boltz-2 model and write ../data_export/sizes.csv.

One row per model. Columns:
  system, label, group, seed, model, chemistry, n_res, plddt
  dmax          longest atom-atom distance (A): the largest dimension of the fold
  rg            radius of gyration over all heavy atoms (A)
  rg_P          radius of gyration over phosphorus atoms only (A); one point per residue, so
                not biased by base size -- the definition used in the AF3 capture-probe study
  length        extent of all atoms along their longest principal axis (A)
  width         extent along the second principal axis (A)
  thickness     extent along the third (A)
  anisotropy    length / width: 1 is a ball, large is a rod
  height        height standing on the electrode, anchored by the probe's 5' end (A):
                extent along "up", where up is the helix axis for a duplex and the vector
                from the 5' phosphorus to the centroid for a single strand
  stack         extent of the C1' atoms (one per sugar) along the same "up" axis (A). For a
                duplex this is the length of the base-pair stack and tracks helical rise;
                it differs from `height` because terminal phosphate oxygens overhang the
                ends of an A-form stack (see REPORT.md)
  end_to_end    5' to 3' distance, C1' of the first to C1' of the last residue of the probe (A)
  tail_offset   25-mer probes only: distance from the centroid of residues 1-20 to the
                centroid of residues 21-25 (A); where the terminal five bases sit
  file

sxtA4 has no thiol, so its "up" is its own long axis and `height` equals `length`.

Run from inside analysis/:   python3 sizes.py
"""
import os, glob, csv
import numpy as np
from scipy.spatial.distance import pdist
from geom import (SYSTEMS, load, probe_first, all_atoms, p_atoms, pca_axes, up_vector,
                  c1_list, chemistry, mean_plddt, NO_ANCHOR)


def measure(path, system):
    return measure_chains(probe_first(load(path), system), system)


def measure_chains(ch, system):
    """`ch`: chains with the probe FIRST (see geom.probe_first)."""
    A = all_atoms(ch)
    P = p_atoms(ch)
    axes, ext = pca_axes(A)
    probe = ch[next(iter(ch))]
    keys = sorted(probe)
    u = up_vector(ch, system)
    proj = A @ u

    c1 = c1_list(probe)
    allc1 = np.vstack([c1_list(ch[c]) for c in ch])
    row = {
        "chemistry": chemistry(ch),
        "n_res": sum(len(ch[c]) for c in ch),
        "plddt": mean_plddt(ch),
        "dmax": float(pdist(A).max()),
        "rg": float(np.sqrt(((A - A.mean(0)) ** 2).sum(1).mean())),
        "rg_P": float(np.sqrt(((P - P.mean(0)) ** 2).sum(1).mean())),
        "length": float(ext[0]), "width": float(ext[1]), "thickness": float(ext[2]),
        "anisotropy": float(ext[0] / ext[1]),
        "height": float(proj.max() - proj.min()),
        "stack": float((allc1 @ u).max() - (allc1 @ u).min()),
        "end_to_end": float(np.linalg.norm(c1[0] - c1[-1])),
        "tail_offset": float("nan"),
    }
    if len(probe) == 25 and system not in NO_ANCHOR:
        row["tail_offset"] = float(np.linalg.norm(c1[20:].mean(0) - c1[:20].mean(0)))
    return row


def main():
    rows = []
    for key, label, group in SYSTEMS:
        files = sorted(glob.glob(f"../structures/{key}/*.cif"))
        if not files:
            print(f"  (no models yet for {key})")
            continue
        for f in files:
            base = os.path.basename(f)[:-4]
            seed = int(base.split("_seed")[1].split("_model")[0])
            model = int(base.split("_model")[1])
            r = measure(f, key)
            r.update(system=key, label=label, group=group, seed=seed, model=model,
                     file=os.path.basename(f))
            rows.append(r)
        print(f"  {label:24s} {len(files):3d} models")

    if not rows:
        raise SystemExit("no structures found -- run collect.py first")

    cols = ["system", "label", "group", "seed", "model", "chemistry", "n_res", "plddt",
            "dmax", "rg", "rg_P", "length", "width", "thickness", "anisotropy", "height",
            "stack", "end_to_end", "tail_offset", "file"]
    os.makedirs("../data_export", exist_ok=True)
    with open("../data_export/sizes.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: ("" if (isinstance(r.get(c), float) and np.isnan(r[c]))
                            else r.get(c, "")) for c in cols})
    print(f"\nwrote ../data_export/sizes.csv  ({len(rows)} models)\n")

    print(f"{'system':24s}{'n':>4}{'pLDDT':>7}{'Dmax':>11}{'Rg':>7}{'width':>7}"
          f"{'height':>8}{'stack':>7}{'5-3 dist':>9}")
    for key, label, _ in SYSTEMS:
        g = [r for r in rows if r["system"] == key]
        if not g:
            continue
        f = lambda k: np.mean([r[k] for r in g])
        s = lambda k: np.std([r[k] for r in g])
        print(f"{label:24s}{len(g):>4}{f('plddt'):7.1f}{f('dmax'):7.1f}±{s('dmax'):<3.0f}"
              f"{f('rg'):7.1f}{f('width'):7.1f}{f('height'):8.1f}{f('stack'):7.1f}"
              f"{f('end_to_end'):9.1f}")
    print()


if __name__ == "__main__":
    main()
