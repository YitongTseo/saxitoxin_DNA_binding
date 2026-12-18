#!/usr/bin/env python3
"""
Compare Boltz-2 models of the 25-mer systems against the AlphaFold 3 models of the same
system, and report the geometry of the modified residues.

  python3 compare.py <dir-of-boltz-cifs> [--af3 <glob of AF3 cifs>]

Reuses the analysis stack written for the AF3 capture-probe study
(../../af3_capture_probe_jobs/analysis): same pair detection, same pseudorotation and
helical-rise code, so the numbers are directly comparable. CANON is extended with the LNA
components, which that study never saw.

Reports per model:
  pLDDT                 mean over all atoms (Boltz writes pLDDT*100 in the B-factor column)
  WC pairs              canonical Watson-Crick pairs between the two strands, of 25
  %N (probe / target)   percentage of sugars in the North (C3'-endo, A-form) sector,
                        P in [270,360) u [0,90). The rest are South (C2'-endo, B-form).
                        A fraction, not a mean: P is circular and the partially modified
                        probes are genuinely bimodal, so a mean P of ~80 deg would describe
                        no residue that exists.
  rise                  mean helical rise per base pair (A); B-form ~3.3, A-form ~2.8
  bond breaks           backbone O3'(i)-P(i+1) distances outside 1.3-2.0 A
and, if an AF3 reference is given, the C1' RMSD of the best-matching AF3 model.
"""
import sys, os, glob, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AF3A = os.path.normpath(os.path.join(HERE, "..", "..", "af3_capture_probe_jobs", "analysis"))
sys.path.insert(0, AF3A)

import strandutil as su                      # noqa: E402
from cifutil import pseudorotation           # noqa: E402
from kabsch import kabsch                    # noqa: E402
import helixutil as hu                       # noqa: E402

# LNA components, absent from the AF3 study's table
LNA = {"LCA": "A", "LCG": "G", "TLN": "T", "LCC": "C", "ATL": "T"}
su.CANON.update(LNA)
LNA_SET = set(LNA)

# The partially modified probes read as new sequences once the components are canonicalised:
# the 2'-OMe tail turns T into U at positions 23 and 25, while the LNA tail keeps T, so the
# L5 probe is spelled exactly like the plain DNA probe.
su.SEQ["CAP"] = set(su.SEQ["CAP"]) | {"ACGCCGTCGCACACGTAGGTGAUGU"}


def chemistry(res):
    """Per-strand chemistry label from the component names actually present."""
    comps = {res[i]["comp"] for i in res}
    tags = []
    if comps & LNA_SET:
        tags.append("LNA")
    if comps & su.OME:
        tags.append("2'-OMe")
    if comps & {"DA", "DC", "DG", "DT"}:
        tags.insert(0, "DNA")
    return "+".join(tags) or "?"


def bond_breaks(res):
    """Indices i where the O3'(i)-P(i+1) distance is not a phosphodiester bond."""
    bad = []
    ks = sorted(res)
    for a, b in zip(ks, ks[1:]):
        A, B = res[a]["atoms"], res[b]["atoms"]
        if "O3'" not in A or "P" not in B:
            bad.append((a, None))
            continue
        d = float(np.linalg.norm(A["O3'"] - B["P"]))
        if not (1.3 <= d <= 2.0):
            bad.append((a, round(d, 2)))
    return bad


def north(P):
    """Percentage of sugars in the North (C3'-endo / A-form) sector."""
    p = np.asarray(P) % 360
    return 100.0 * float(np.mean((p < 90) | (p >= 270)))


def c1(D, s):
    return np.array([D[s][i]["atoms"]["C1'"] for i in sorted(D[s])])


def summarise(path):
    D, _ = su.load(path)
    names = sorted(D, key=lambda n: n != "SXT")      # probe first, target second
    probe = next((n for n in D if n != "SXT"), None)
    out = {"file": os.path.basename(path), "strands": {n: chemistry(D[n]) for n in D}}
    out["plddt"] = float(np.mean([D[s][i]["plddt"] for s in D for i in D[s]]))
    for s in D:
        P = np.array([pseudorotation(D[s][i]["atoms"])[0] for i in sorted(D[s])])
        out[f"P_{s}"] = P
    out["breaks"] = {s: bond_breaks(D[s]) for s in D}
    if len(D) == 2 and probe and "SXT" in D:
        pairs = su.wc_pairs(D)
        out["wc"] = sum(1 for a, b in pairs if a[0] != b[0])
        try:
            out["rise"] = float(np.mean(hu.helical(D)[1]))
        except Exception as e:                        # geometry too broken to fit a helix
            out["rise"] = float("nan")
            out["rise_error"] = str(e)
    out["_D"] = D
    return out


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    boltz = sorted(glob.glob(os.path.join(sys.argv[1], "*.cif")))
    if not boltz:
        sys.exit(f"no .cif files in {sys.argv[1]}")
    af3 = []
    if "--af3" in sys.argv:
        af3 = sorted(glob.glob(sys.argv[sys.argv.index("--af3") + 1]))

    rows = [summarise(p) for p in boltz]
    refs = [summarise(p) for p in af3]

    s0 = rows[0]["strands"]
    print(f"\nstrands: " + ", ".join(f"{k} = {v}" for k, v in s0.items()))
    hdr = f"{'model':<46}{'pLDDT':>7}{'WC/25':>7}"
    for s in s0:
        hdr += f"{'%N ' + s:>10}"
    hdr += f"{'rise':>7}{'breaks':>8}"
    if refs:
        hdr += f"{'RMSD(AF3)':>11}"
    print(hdr)

    def line(r, tag=""):
        t = f"{tag + r['file']:<46}{r['plddt']:7.1f}"
        t += f"{r.get('wc', '-') if 'wc' in r else '-':>7}"
        for s in s0:
            P = r.get(f"P_{s}")
            t += f"{north(P):9.0f}%" if P is not None else f"{'-':>10}"
        t += f"{r.get('rise', float('nan')):7.2f}"
        nb = sum(len(v) for v in r["breaks"].values())
        t += f"{nb:>8}"
        return t

    for r in rows:
        t = line(r)
        if refs:
            best = min(
                (kabsch(np.vstack([c1(r["_D"], s) for s in sorted(r["_D"])]),
                        np.vstack([c1(q["_D"], s) for s in sorted(q["_D"])]))[2]
                 for q in refs))
            t += f"{best:11.2f}"
        print(t)
        for s, b in r["breaks"].items():
            if b:
                print(f"      !! {s} backbone: " +
                      ", ".join(f"{i}->{i+1} {d if d else 'missing atom'} A" for i, d in b))

    if refs:
        print()
        for q in refs:
            print(line(q, tag="AF3  "))

    print()
    for s in s0:
        P = np.concatenate([r[f"P_{s}"] for r in rows])
        msg = f"  {s:5s} {north(P):3.0f}% North over all residues  ({s0[s]})"
        if s != "SXT":
            head = np.concatenate([r[f"P_{s}"][:20] for r in rows])
            tail = np.concatenate([r[f"P_{s}"][20:] for r in rows])
            msg += (f"   | positions 1-20: {north(head):3.0f}% North"
                    f"   | positions 21-25: {north(tail):3.0f}% North")
        print(msg)
    print()


if __name__ == "__main__":
    main()
