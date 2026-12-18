#!/usr/bin/env python3
"""
Sanity-check a predicted partially modified probe: is the chain really continuous across the
DNA -> LNA / 2'-OMe junction, and did the modified residues come out with the right sugar?

  python3 check_junction.py ../structures/ss_capture_m5_ON_seed1_model0.cif [chain]

Prints, for every consecutive residue pair of the chain, the O3'(i) -- P(i+1) distance (a
normal phosphodiester bond is 1.5-1.7 A), flags any gap, and lists the residue names with
whether each carries O2' (ribose / 2'-OMe / LNA) and C2'' (the 2'-O,4'-C-methylene bridge of
LNA, named C6' or C2'' depending on the component).

No dependencies beyond the standard library.
"""
import sys, math
from collections import OrderedDict

BOND_MAX = 2.0          # A; above this the backbone is broken


def read_atoms(path):
    """Minimal mmCIF atom_site reader -> list of dicts."""
    cols, rows, in_loop = [], [], False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
                in_loop = True
                continue
            if in_loop:
                if s.startswith("#") or s == "" or s.startswith("loop_"):
                    if rows:
                        break
                    continue
                f = s.split()
                if len(f) != len(cols):
                    if rows:
                        break
                    continue
                rows.append(dict(zip(cols, f)))
    if not rows:
        sys.exit(f"no _atom_site records parsed from {path}")
    return rows


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    path = sys.argv[1]
    want_chain = sys.argv[2] if len(sys.argv) > 2 else None

    atoms = read_atoms(path)
    ch_key = "label_asym_id" if "label_asym_id" in atoms[0] else "auth_asym_id"
    seq_key = "label_seq_id" if "label_seq_id" in atoms[0] else "auth_seq_id"

    chains = OrderedDict()
    for a in atoms:
        if a.get("group_PDB", "ATOM") not in ("ATOM", "HETATM"):
            continue
        chains.setdefault(a[ch_key], OrderedDict()).setdefault(
            (int(a[seq_key]), a["label_comp_id"]), {}
        )[a["label_atom_id"].strip('"')] = (
            float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"]))

    for cid, residues in chains.items():
        if want_chain and cid != want_chain:
            continue
        print(f"\nchain {cid}  ({len(residues)} residues)")
        print(f"{'pos':>4} {'res':<6} {'sugar':<10} {'O3\'(i)-P(i+1)':>14}")
        keys = list(residues)
        for i, (pos, name) in enumerate(keys):
            at = residues[(pos, name)]
            has_o2 = "O2'" in at
            bridge = next((n for n in ("C6'", "C2''", "C7'") if n in at), None)
            sugar = ("LNA/bridged" if bridge and has_o2 else
                     "2'-O-subst" if has_o2 else "deoxy")
            d = ""
            if i + 1 < len(keys):
                nxt = residues[keys[i + 1]]
                if "O3'" in at and "P" in nxt:
                    a0, a1 = at["O3'"], nxt["P"]
                    dist = math.dist(a0, a1)
                    d = f"{dist:8.2f}" + ("  <-- BROKEN" if dist > BOND_MAX else "")
                else:
                    d = "   missing atom  <-- BROKEN"
            print(f"{pos:>4} {name:<6} {sugar:<10} {d:>14}")


if __name__ == "__main__":
    main()
