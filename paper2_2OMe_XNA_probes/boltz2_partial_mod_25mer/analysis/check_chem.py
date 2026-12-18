#!/usr/bin/env python3
"""
Validate the chemistry of every MODIFIED residue in a predicted structure.

Boltz-2 is known to distort CCD-modified polymer residues (upstream issue #518: modified
polymer residues go through a residue-level tokenization path and reach the model only via
atom-level reference features).  This checks the three things that would make the L5/m5 models
worthless, per residue:

  sugar RMSD   RMSD of the SUGAR atoms only (ring + O2' + the methyl or bridge carbon)
               against the CCD reference conformer from Boltz's own component cache, after
               optimal superposition. Sugar only on purpose: a whole-residue RMSD is dominated
               by the glycosidic torsion, which legitimately differs from the CCD conformer --
               AlphaFold 3 models of the same duplex score 1.7-2.1 A on a whole-residue test,
               so that test says nothing. Pucker is also free to differ, so read this together
               with the pseudorotation phase from compare.py.
  bonds        the bonds that define the modification:
                 2'-OMe   O2'-CM2 (or O2'-CM' in A2M)         ~1.42 A
                 LNA      O2'-C6' and C6'-C4' (the 2'-O,4'-C-methylene bridge)  ~1.43 / 1.52 A
  chirality    sign of the tetrahedral volume at C1', C3' and C4' compared with the reference
               conformer; a flipped sign is an inverted stereocentre.

Usage:
  python3 check_chem.py <structure.cif> [more.cif ...]
  python3 check_chem.py <dir>                 # every .cif in the directory

Needs the boltz2 conda env (it reads the RDKit pickles in ~/.boltz/mols):
  conda run -n boltz2 python check_chem.py ...
"""
import sys, os, glob, pickle
import numpy as np

CACHE = os.environ.get("BOLTZ_CACHE", os.path.expanduser("~/.boltz"))
STANDARD = {"DA", "DC", "DG", "DT", "A", "C", "G", "U"}
BACKBONE_IGNORE = {"P", "OP1", "OP2", "OP3", "O3'"}     # differ between free and in-chain
# Sugar + modification atoms: the ring, the 2'-substituent and the LNA bridge carbon.
SUGAR = {"C1'", "C2'", "C3'", "C4'", "O4'", "C5'", "O2'", "CM2", "CM'", "C6'"}
RMSD_WARN = 0.60     # AF3's own 2'-OMe models reach 0.89 A at a terminal residue
BOND_TOL = 0.12
# Bonds that define each modification. The expected length is measured from that
# component's own CCD reference conformer, never hard-coded.
BONDS = {
    "OMG": [("O2'", "CM2")], "OMC": [("O2'", "CM2")], "OMU": [("O2'", "CM2")],
    "A2M": [("O2'", "CM'")],
    # LNA: the 2'-O,4'-C-methylene bridge
    "LCG": [("O2'", "C6'"), ("C6'", "C4'")], "LCA": [("O2'", "C6'"), ("C6'", "C4'")],
    "TLN": [("O2'", "C6'"), ("C6'", "C4'")], "LCC": [("O2'", "C6'"), ("C6'", "C4'")],
}
CHIRAL = {"C1'": ("O4'", "C2'", "N9|N1"), "C3'": ("C2'", "C4'", "O3'"),
          "C4'": ("O4'", "C3'", "C5'")}


def ref_conformer(code):
    """Atom name -> ideal xyz, from Boltz's own CCD component pickle."""
    with open(os.path.join(CACHE, "mols", f"{code}.pkl"), "rb") as fh:
        mol = pickle.load(fh)
    conf = mol.GetConformer()
    return {a.GetProp("name"): np.array(conf.GetAtomPosition(a.GetIdx()))
            for a in mol.GetAtoms()}


def residues(path):
    """[(chain, seq, comp, {atom: xyz})] from an mmCIF, by column name."""
    cols, out, cur = [], [], None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
                continue
            if not cols:
                continue
            if s.startswith(("#", "loop_", "data_", "_")) or not s:
                if out:
                    break
                continue
            f = s.split()
            if len(f) != len(cols):
                if out:
                    break
                continue
            r = dict(zip(cols, f))
            key = (r["label_asym_id"], int(r["label_seq_id"]), r["label_comp_id"])
            if cur is None or cur[0] != key:
                cur = (key, {})
                out.append(cur)
            cur[1][r["label_atom_id"].strip('"')] = np.array(
                [float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])])
    return [(k[0], k[1], k[2], a) for k, a in out]


def kabsch_rmsd(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return float(np.sqrt(((Pc @ R.T - Qc) ** 2).sum() / len(P)))


def volume(at, centre, nbrs):
    """Signed tetrahedral volume at a stereocentre; None if an atom is missing."""
    pts = []
    for n in nbrs:
        hit = next((x for x in n.split("|") if x in at), None)
        if hit is None:
            return None
        pts.append(at[hit] - at[centre])
    return float(np.dot(pts[0], np.cross(pts[1], pts[2])))


def check(path):
    bad = 0
    rows = []
    measured = {}
    for chain, seq, comp, at in residues(path):
        if comp in STANDARD:
            continue
        try:
            ref = ref_conformer(comp)
        except FileNotFoundError:
            rows.append((chain, seq, comp, None, [f"no CCD pickle for {comp}"]))
            bad += 1
            continue
        shared = [n for n in at if n in ref and n in SUGAR]
        rmsd = kabsch_rmsd(np.array([at[n] for n in shared]),
                           np.array([ref[n] for n in shared]))
        notes = []
        if rmsd > RMSD_WARN:
            notes.append(f"sugar distorted vs CCD ideal ({rmsd:.2f} A)")
        missing = [n for n in ref if n not in at and n not in ("OP3", "OXT", "HOP3")]
        if missing:
            notes.append("missing atoms: " + ",".join(sorted(missing)))
        for a, b in BONDS.get(comp, []):
            ideal = (float(np.linalg.norm(ref[a] - ref[b]))
                     if a in ref and b in ref else None)
            if ideal is None:
                notes.append(f"{a}-{b} not in the CCD component")
            elif a in at and b in at:
                d = float(np.linalg.norm(at[a] - at[b]))
                measured.setdefault(f"{a}-{b}", []).append((d, ideal))
                if abs(d - ideal) > BOND_TOL:
                    notes.append(f"{a}-{b} = {d:.2f} A (CCD {ideal:.2f})")
            else:
                notes.append(f"{a}-{b} absent")
        for centre, nbrs in CHIRAL.items():
            if centre not in at or centre not in ref:
                continue
            v1, v2 = volume(at, centre, nbrs), volume(ref, centre, nbrs)
            if v1 is not None and v2 is not None and np.sign(v1) != np.sign(v2):
                notes.append(f"{centre} inverted")
        rows.append((chain, seq, comp, rmsd, notes))
        bad += bool(notes)

    name = os.path.basename(path)
    if not rows:
        print(f"{name}: no modified residues")
        return 0
    worst = max(r[3] for r in rows if r[3] is not None)
    print(f"\n{name}: {len(rows)} modified residues, worst sugar-RMSD {worst:.2f} A, "
          f"{bad} flagged")
    for key, vals in sorted(measured.items()):
        ds = [d for d, _ in vals]
        ide = np.mean([i for _, i in vals])
        print(f"   bond {key:<10} {np.mean(ds):.2f} A mean, range {min(ds):.2f}-"
              f"{max(ds):.2f}, CCD {ide:.2f}  ({len(ds)} bonds)")
    for chain, seq, comp, rmsd, notes in rows:
        flag = "  <-- " + "; ".join(notes) if notes else ""
        print(f"   {chain}{seq:>3} {comp:<4} rmsd {rmsd:5.2f}{flag}" if rmsd is not None
              else f"   {chain}{seq:>3} {comp:<4}   -  {flag}")
    return bad


def main():
    args = sys.argv[1:]
    if not args:
        sys.exit(__doc__)
    paths = []
    for a in args:
        paths += sorted(glob.glob(os.path.join(a, "*.cif"))) if os.path.isdir(a) else [a]
    total = sum(check(p) for p in paths)
    print(f"\n{len(paths)} structures, {total} flagged residues in total")
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
