#!/usr/bin/env python3
"""
Measure any nucleic-acid model the way this study measures its 255: overall size, standing
height, base-pair stack, end-to-end distance. For your own sequences, or to put another
predictor's model on the same footing.

    python3 measure_cif.py MODEL.cif [MODEL2.cif ...] [--probe-chain B] [--no-anchor] [--csv OUT.csv]

Input: an mmCIF from Boltz or AlphaFold 3 (not PDB), nucleic-acid chains only, with pLDDT in the
B-factor column, which is where both put it.

What it assumes (the full definitions are in geom.py and sizes.py):
  * Two or more chains = a duplex, and "up" is the helix axis (the longest principal axis).
    One chain = a free strand, and "up" runs from its 5' phosphorus (where the thiol linker
    would attach) to its centroid. --no-anchor uses the longest axis instead, for a strand that
    has no tether, as the study does for sxtA4.
  * The PROBE is the strand tethered to the surface in the assay: the first chain in the file
    unless --probe-chain says otherwise. (The 12-mer duplexes write ON2, the thiolated strand,
    second, so use --probe-chain B for those.) It sets end_to_end and, for 25-nt probes, tail_offset.

Columns (Angstrom unless noted):
  dmax        largest distance between any two heavy atoms
  rg          radius of gyration of all heavy atoms
  height      extent along "up" (what a tethered probe would present to the solution)
  stack       extent of the C1' atoms along "up" (tracks the helical rise)
  end_to_end  distance from the probe's first to its last C1'
  tail_offset distance between the C1' centroids of probe nucleotides 1-20 and 21-25 (25-nt probes only)
  plddt       mean over all residues

Example, checked against data_export/sizes.csv:
    python3 measure_cif.py ../structures/duplex_capture_ON_sxtA4/*_seed1_model0.cif
"""
import argparse
import csv
import statistics
import sys

import geom
from sizes import measure

COLS = ["n_res", "chemistry", "plddt", "dmax", "rg", "height", "stack", "end_to_end", "tail_offset"]


def key_for(n_chains, probe_chain, anchored):
    """A system key that makes geom/sizes treat the model as asked. Their rules read the name
    ('duplex_...' means helix axis) and two small tables, so register a throwaway entry."""
    key = ("duplex_" if n_chains > 1 else "ss_") + ("custom" if anchored else "custom_free")
    geom.PROBE_CHAIN[key] = probe_chain
    if not anchored:
        geom.NO_ANCHOR.add(key)
    return key


W = 13                                           # column width


def fmt(v):
    if isinstance(v, float):
        return "-" if v != v else f"{v:.1f}"
    return str(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cif", nargs="+", help="mmCIF model(s)")
    ap.add_argument("--probe-chain", default="A", help="chain of the tethered strand (default A)")
    ap.add_argument("--no-anchor", action="store_true",
                    help="the strand has no tether: stand it on its longest axis")
    ap.add_argument("--csv", help="also write every row to this CSV")
    a = ap.parse_args()

    rows = []
    for path in a.cif:
        ch = geom.load(path)
        if a.probe_chain not in ch:
            sys.exit(f"{path}: no chain {a.probe_chain!r} (chains: {', '.join(ch)})")
        key = key_for(len(ch), a.probe_chain, not a.no_anchor)
        r = measure(path, key)
        r["file"] = path.split("/")[-1]
        r["chains"] = len(ch)
        rows.append(r)

    kind = "duplex" if rows[0]["chains"] > 1 else "free strand"
    print(f"{len(rows)} model(s), read as: {kind}, probe chain {a.probe_chain}"
          f"{', no anchor' if a.no_anchor else ''}\n")
    print(f"{'file':44s}" + "".join(f"{c:>{W}s}" for c in COLS))
    for r in rows:
        print(f"{r['file'][:43]:44s}" + "".join(f"{fmt(r[c]):>{W}s}" for c in COLS))
    if len(rows) > 1:
        med = {c: statistics.median([r[c] for r in rows if r[c] == r[c]] or [float('nan')])
               for c in COLS if c != "chemistry"}
        print(f"{'median':44s}" + "".join(
            f"{'':>{W}s}" if c == "chemistry" else f"{fmt(med[c]):>{W}s}" for c in COLS))

    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["file", "chains"] + COLS, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"\nwrote {a.csv}")


if __name__ == "__main__":
    main()
