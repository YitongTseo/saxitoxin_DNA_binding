#!/usr/bin/env python3
"""
Orient the Boltz-2 models for rendering. Writes to ../structures/oriented/:

  <system>_stand.pdb     EVERY model of the system, as a multi-MODEL file, each standing on the
                         electrode anchored by the probe's 5' end (geom.standing_frame) and
                         spun about the vertical to best match the first model. MODEL 1 is the
                         model with the highest mean pLDDT; the rest are the spread.
  <system>_overlay.pdb   duplexes only: the best model of each system of a group in one frame.
                         Every duplex is already standing on its own helix axis with its
                         5' anchor at the bottom, so the axes coincide and only the azimuth
                         about the vertical is free; it is fitted on the first four base
                         pairs at the anchored end. Differences in length and in accumulated
                         twist then show up at the free tip, which is what a tethered probe
                         presents to the solution. (Fitting rotation and tilt on those few
                         atoms instead pivots the whole helix: tried, and wrong.)
  _info.json             the numbers the figure scripts need (best model, pLDDT, RMSDs)

Roles go into the segid column, which is four characters wide: PROB = the probe, PART = its
partner strand. Chain A is always the probe, chain B the partner (geom.probe_first).

Run from inside analysis/:  python3 orient.py
"""
import os, glob, json
import numpy as np
from geom import (SYSTEMS, LABEL, GROUP, load, probe_first, mean_plddt, standing_frame,
                  apply, kabsch, spin_about_y, spin_matrix, c1_list, all_atoms)

ELEM = {"C": "C", "N": "N", "O": "O", "P": "P"}
OVERLAY = {   # group -> (systems in display order, reference system)
    "25-mer duplex": (["duplex_capture_ON_sxtA4", "duplex_capture_mON_sxtA4",
                       "duplex_capture_L5_ON_sxtA4", "duplex_capture_m5_ON_sxtA4"],
                      "duplex_capture_ON_sxtA4"),
    "12-mer duplex": (["duplex_ON1_ON2", "duplex_mON1_ON2", "duplex_ON1_mON2",
                       "duplex_mON1_mON2"], "duplex_ON1_ON2"),
}
ANCHOR_BP = 4


def write_pdb(models, path):
    with open(path, "w") as fh:
        for m, ch in enumerate(models, 1):
            fh.write(f"MODEL     {m:>4}\n")
            n = 0
            for ci, c in enumerate(ch):
                cid = "AB"[ci]
                segi = "PROB" if ci == 0 else "PART"
                for i in sorted(ch[c]):
                    res = ch[c][i]
                    for name, xyz in res["atoms"].items():
                        n += 1
                        el = ELEM.get(name[0], name[0])
                        an = name if len(name) == 4 else f" {name:<3}"
                        fh.write(f"ATOM  {n:>5} {an}{res['comp']:>4} {cid}{i:>4}    "
                                 f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                                 f"{1.0:6.2f}{np.mean(res['b']):6.2f}      "
                                 f"{segi:<4}{el:>2}\n")
                fh.write("TER\n")
            fh.write("ENDMDL\n")


def anchor_atoms(ch):
    """C1' of the first ANCHOR_BP base pairs at the probe's 5' end (and their partners)."""
    chains = list(ch)
    probe = c1_list(ch[chains[0]])
    partner = c1_list(ch[chains[1]])
    return np.vstack([probe[:ANCHOR_BP], partner[::-1][:ANCHOR_BP]])


def main():
    out = "../structures/oriented"
    os.makedirs(out, exist_ok=True)
    info = {}

    for key, label, group in SYSTEMS:
        files = sorted(glob.glob(f"../structures/{key}/*.cif"))
        if not files:
            continue
        models = []
        for f in files:
            ch = probe_first(load(f), key)
            models.append((mean_plddt(ch), f, ch))
        models.sort(key=lambda x: -x[0])

        stand = []
        ref_c1 = None
        for pl, f, ch in models:
            R, t = standing_frame(ch, key)
            ch2 = apply(ch, R, t)
            if ref_c1 is None:
                ref_c1 = np.vstack([c1_list(ch2[c]) for c in ch2])
            else:
                Ry = spin_about_y(ch2, ref_c1)
                ch2 = apply(ch2, Ry, np.zeros(3))
                low = all_atoms(ch2)[:, 1].min()          # keep it resting on the surface
                ch2 = apply(ch2, np.eye(3), np.array([0, -low, 0]))
            stand.append(ch2)
        write_pdb(stand, f"{out}/{key}_stand.pdb")
        info[key] = {"label": label, "group": group, "n_models": len(models),
                     "best": os.path.basename(models[0][1]), "best_plddt": models[0][0],
                     "plddt_all": [m[0] for m in models]}
        print(f"  {label:24s} {len(models):3d} models  best {os.path.basename(models[0][1]):52s}"
              f" pLDDT {models[0][0]:.1f}")

    # ---------------- duplex overlays, anchored at the probe's 5' end
    for group, (systems, ref) in OVERLAY.items():
        if ref not in info:
            continue
        refbest = sorted(glob.glob(f"../structures/{ref}/*.cif"))
        best = {k: info[k]["best"] for k in systems if k in info}
        rch = probe_first(load(f"../structures/{ref}/{best[ref]}"), ref)
        R0, t0 = standing_frame(rch, ref)
        rch = apply(rch, R0, t0)
        ref_anchor = anchor_atoms(rch)
        ref_all = np.vstack([c1_list(rch[c]) for c in rch])
        for k in systems:
            if k not in best:
                continue
            ch = probe_first(load(f"../structures/{k}/{best[k]}"), k)
            if k == ref:
                ch2 = rch
            else:
                R, t = standing_frame(ch, k)
                ch2 = apply(ch, R, t)
                Ry = spin_matrix(anchor_atoms(ch2), ref_anchor)
                ch2 = apply(ch2, Ry, np.zeros(3))
            write_pdb([ch2], f"{out}/{k}_overlay.pdb")
            # how far this model sits from the reference, by all C1' after a global fit
            mine = np.vstack([c1_list(ch2[c]) for c in ch2])
            Rg_, tg = kabsch(mine, ref_all)
            rmsd = float(np.sqrt((((mine @ Rg_.T + tg) - ref_all) ** 2).sum(1).mean()))
            info[k]["overlay_rmsd_global"] = rmsd
            info[k]["overlay_rmsd_anchored"] = float(np.sqrt(
                ((anchor_atoms(ch2) - ref_anchor) ** 2).sum(1).mean()))
            print(f"  overlay [{group}] {LABEL[k]:24s} C1' RMSD to {LABEL[ref]} after global fit: "
                  f"{rmsd:5.2f} A")

    with open(f"{out}/_info.json", "w") as fh:
        json.dump(info, fh, indent=1)
    print(f"\nwrote {len(info)} systems to {out}/\n")


if __name__ == "__main__":
    main()
