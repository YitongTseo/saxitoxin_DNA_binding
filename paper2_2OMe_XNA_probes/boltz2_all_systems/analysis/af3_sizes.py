#!/usr/bin/env python3
"""
The same size metrics, measured on the AlphaFold 3 models that already exist in this repository,
so Boltz-2 and AF3 can be compared like for like.  Writes ../data_export/sizes_af3.csv (same
columns as sizes.csv, system keys renamed to the Boltz-2 ones) and prints the comparison.

  12-mer duplexes  af3_duplex_jobs/structures/<ON1>-<ON2>_seed{1-5}_model{0-4}.cif   (25 each)
                   DNA-DNA, XNA-DNA, DNA-XNA, XNA-XNA. The probe is ON2, found by its sequence: AF3 emits the
                   DNA entity first, so in the XNA-DNA (mON1 : ON2) models chain A is ON2
  25-mer           af3_capture_probe_jobs/structures/{duplex,ss}_*.cif  seed{1-3} (15 each)
                   Capture ON / mON duplexes and free strands, and free sxtA4. The AF3 jobs list
                   sxtA4 first, so the probe is NOT chain A there: it is found by its sequence.
The 12-mer single strands and the L5 / m5 probes were never run in AF3 (the server cannot express
the chimeric chains), so they have no AF3 row.

Run from inside analysis/:   python3 af3_sizes.py
"""
import os, re, glob, csv, collections
import numpy as np
from geom import load, SYSTEMS
from sizes import measure_chains

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
BASE = {"DA": "A", "DC": "C", "DG": "G", "DT": "T", "A2M": "A", "OMC": "C", "OMG": "G", "OMU": "T"}
PROBE_5P = "ACGCC"                                  # 5' end of the capture probe; sxtA4 starts ACATC
ON2 = "TCCCGTGGAAAC"                                # the thiolated 12-mer (U read as T for the 2'-OMe one)

MAP12 = {"DNA-DNA": "duplex_ON1_ON2", "XNA-DNA": "duplex_mON1_ON2",
         "DNA-XNA": "duplex_ON1_mON2", "XNA-XNA": "duplex_mON1_mON2"}
MAP25 = {"duplex_capture_on_sxta4": "duplex_capture_ON_sxtA4",
         "duplex_capture_mon_sxta4": "duplex_capture_mON_sxtA4",
         "ss_capture_on": "ss_capture_ON", "ss_capture_mon": "ss_capture_mON",
         "ss_sxta4": "ss_sxtA4"}
LABEL = {k: l for k, l, _ in SYSTEMS}
GROUP = {k: g for k, _, g in SYSTEMS}


def seq(res):
    return "".join(BASE.get(res[i]["comp"], "N") for i in sorted(res))


def probe_first_af3(ch, key):
    if key.startswith("duplex_") and "capture" not in key:      # 12-mer: ON2 is the probe. AF3 puts the
        order = sorted(ch, key=lambda c: seq(ch[c]) != ON2)     # DNA entity first, so in the mON1 : ON2
                                                                # models chain A is ON2: go by sequence
    elif key.startswith("duplex_"):                             # 25-mer: find the capture probe
        order = sorted(ch, key=lambda c: not seq(ch[c]).startswith(PROBE_5P))
    else:
        order = list(ch)
    return collections.OrderedDict((c, ch[c]) for c in order)


def main():
    jobs = []
    for f in sorted(glob.glob(os.path.join(REPO, "af3_duplex_jobs", "structures", "*_seed*_model*.cif"))):
        m = re.match(r"(.+?)_seed(\d+)_model(\d)\.cif", os.path.basename(f))
        if m and m.group(1) in MAP12:
            jobs.append((f, MAP12[m.group(1)], int(m.group(2)), int(m.group(3))))
    for f in sorted(glob.glob(os.path.join(REPO, "af3_capture_probe_jobs", "structures", "*_seed*_model*.cif"))):
        m = re.match(r"(.+?)_seed(\d+)_model(\d)\.cif", os.path.basename(f))
        if m and m.group(1) in MAP25:
            jobs.append((f, MAP25[m.group(1)], int(m.group(2)), int(m.group(3))))
    rows = []
    for f, key, seed, model in jobs:
        ch = probe_first_af3(load(f), key)
        r = measure_chains(ch, key)
        r.update(system=key, label=LABEL[key], group=GROUP[key], seed=seed, model=model,
                 file=os.path.basename(f))
        rows.append(r)
    cols = ["system", "label", "group", "seed", "model", "chemistry", "n_res", "plddt", "dmax", "rg",
            "rg_P", "length", "width", "thickness", "anisotropy", "height", "stack", "end_to_end",
            "tail_offset", "file"]
    out = os.path.join("..", "data_export", "sizes_af3.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: ("" if (isinstance(r.get(c), float) and np.isnan(r[c])) else r.get(c, ""))
                        for c in cols})
    print(f"wrote {out}  ({len(rows)} AF3 models, {len({r['system'] for r in rows})} systems)\n")

    bz = collections.defaultdict(list)
    with open(os.path.join("..", "data_export", "sizes.csv")) as fh:
        for r in csv.DictReader(fh):
            bz[r["system"]].append(r)
    af = collections.defaultdict(list)
    for r in rows:
        af[r["system"]].append(r)

    def med(rs, k):
        v = np.array([float(r[k]) for r in rs if r[k] not in ("", None) and not (isinstance(r[k], float) and np.isnan(r[k]))])
        return float(np.median(v)) if len(v) else float("nan")

    print(f"{'system':28s}{'':>4}  {'Dmax':>14}{'Rg':>14}{'height':>14}{'stack':>14}{'5-3 dist':>14}")
    print(f"{'':28s}{'':>4}  " + "AF3 / Boltz-2".rjust(14) * 5)
    for key, label, _ in SYSTEMS:
        if key not in af:
            continue
        cells = "".join(f"{med(af[key], k):6.1f}/{med(bz[key], k):<6.1f} " for k in ("dmax", "rg", "height", "stack", "end_to_end"))
        print(f"{label:28s}{len(af[key]):>4}  {cells}")


if __name__ == "__main__":
    main()
