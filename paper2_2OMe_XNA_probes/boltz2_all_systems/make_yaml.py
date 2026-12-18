#!/usr/bin/env python3
"""
Boltz-2 YAML inputs for EVERY oligonucleotide in this study: both length classes, every
backbone chemistry, free strands and duplexes.  17 systems in all.

  12-mer (ON1 / ON2)                 4 single strands + 4 duplexes
  25-mer (capture probe / sxtA4)     3 single strands + 2 duplexes
  25-mer terminally modified          2 single strands + 2 duplexes   (L5 = LNA, m5 = 2'-OMe)

Chemistry conventions, identical to the AlphaFold 3 jobs elsewhere in this repository:
  DNA            a `dna` entity, unmodified
  fully 2'-OMe   an `rna` entity (T -> U) with a 2'-O-methyl CCD component at every position
  L5 / m5        a `dna` entity whose 3'-terminal five residues carry LNA or 2'-OMe components
The 5'-thiol-C6 surface linker is never modelled.

One system per file, deliberately: Boltz groups entities by (type, sequence) and reads
`modifications` from the first match, so two chains with the same bases but different
modifications in one file are silently merged (upstream PR #728, open).

Usage:  python3 make_yaml.py          -> writes yaml/12mer/*.yaml and yaml/25mer/*.yaml
"""
import os

# ----------------------------------------------------------------- sequences
ON1 = "GTTTCCACGGGA"                     # 12-mer, DNA
ON2 = "TCCCGTGGAAAC"                     # 12-mer, DNA (5'-thiol in the assay)
CAP = "ACGCCGTCGCACACGTAGGTGATGT"        # 25-mer capture probe (5'-thiol in the assay)
SXT = "ACATCACCTACGTGTGCGACGGCGT"        # 25-mer sxtA4 target, revcomp of CAP
MOD_FROM = 21                            # L5/m5 modify the 3'-terminal five: GATGT

OME = {"A": "A2M", "C": "OMC", "G": "OMG", "T": "OMU", "U": "OMU"}   # 2'-O-methyl
LNA = {"A": "LCA", "G": "LCG", "T": "TLN", "C": "LCC"}               # beta-D-LNA


def chain(kind, cid, seq, mods=None):
    out = [f"  - {kind}:", f"      id: {cid}", f"      sequence: {seq}"]
    if mods:
        out.append("      modifications:")
        for pos, ccd in mods:
            out += [f"        - position: {pos}", f"          ccd: {ccd}"]
    return out


def dna(cid, seq):
    """Unmodified DNA chain."""
    return chain("dna", cid, seq)


def ome(cid, dna_seq):
    """Fully 2'-O-methyl RNA chain, written from the DNA sequence (T -> U)."""
    rna = dna_seq.replace("T", "U")
    return chain("rna", cid, rna, [(i + 1, OME[b]) for i, b in enumerate(rna)])


def tail(cid, dna_seq, table):
    """DNA chain with the 3'-terminal five residues modified."""
    mods = [(MOD_FROM + i, table[b]) for i, b in enumerate(dna_seq[MOD_FROM - 1:])]
    return chain("dna", cid, dna_seq, mods)


# ----------------------------------------------------------------- the systems
SYSTEMS = {
    # ---- 12-mer single strands
    "12mer/ss_ON1":  (["ON1, free. DNA 12-mer."], dna("A", ON1)),
    "12mer/ss_ON2":  (["ON2, free. DNA 12-mer; 5'-thiol-C6 in the assay, not modelled."],
                      dna("A", ON2)),
    "12mer/ss_mON1": (["mON1, free. Fully 2'-O-methyl RNA 12-mer (T -> U)."], ome("A", ON1)),
    "12mer/ss_mON2": (["mON2, free. Fully 2'-O-methyl RNA 12-mer (T -> U)."], ome("A", ON2)),
    # ---- 12-mer duplexes, all four backbone combinations
    "12mer/duplex_ON1_ON2":   (["ON1 : ON2 -- DNA : DNA. 12/12 Watson-Crick."],
                               dna("A", ON1) + dna("B", ON2)),
    "12mer/duplex_mON1_ON2":  (["mON1 : ON2 -- 2'-OMe : DNA."],
                               ome("A", ON1) + dna("B", ON2)),
    "12mer/duplex_ON1_mON2":  (["ON1 : mON2 -- DNA : 2'-OMe."],
                               dna("A", ON1) + ome("B", ON2)),
    "12mer/duplex_mON1_mON2": (["mON1 : mON2 -- 2'-OMe : 2'-OMe."],
                               ome("A", ON1) + ome("B", ON2)),
    # ---- 25-mer single strands
    "25mer/ss_capture_ON":  (["Capture ON, free. DNA 25-mer."], dna("A", CAP)),
    "25mer/ss_capture_mON": (["Capture mON, free. Fully 2'-O-methyl RNA 25-mer."],
                             ome("A", CAP)),
    "25mer/ss_sxtA4":       (["sxtA4 target, free. DNA 25-mer."], dna("A", SXT)),
    # ---- 25-mer duplexes
    "25mer/duplex_capture_ON_sxtA4":  (["Capture ON : sxtA4 -- DNA : DNA. 25/25 Watson-Crick."],
                                       dna("A", CAP) + dna("B", SXT)),
    "25mer/duplex_capture_mON_sxtA4": (["Capture mON : sxtA4 -- fully 2'-OMe : DNA."],
                                       ome("A", CAP) + dna("B", SXT)),
    # ---- 25-mer terminally modified probes
    "25mer/ss_capture_L5_ON": (["Capture L5-ON, free. DNA 1-20 + LNA 21-25 (+G+A+T+G+T)."],
                               tail("A", CAP, LNA)),
    "25mer/ss_capture_m5_ON": (["Capture m5-ON, free. DNA 1-20 + 2'-OMe 21-25 (mGmAmU mGmU)."],
                               tail("A", CAP, OME)),
    "25mer/duplex_capture_L5_ON_sxtA4": (["Capture L5-ON : sxtA4. Probe DNA 1-20 + LNA 21-25."],
                                         tail("A", CAP, LNA) + dna("B", SXT)),
    "25mer/duplex_capture_m5_ON_sxtA4": (["Capture m5-ON : sxtA4. Probe DNA 1-20 + 2'-OMe 21-25."],
                                         tail("A", CAP, OME) + dna("B", SXT)),
}


def main():
    rc = SXT.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert rc == CAP, "sxtA4 must be the reverse complement of the capture probe"
    assert ON2.translate(str.maketrans("ACGT", "TGCA"))[::-1] == ON1, "ON2 revcomp must be ON1"
    assert CAP[MOD_FROM - 1:] == "GATGT"

    for path, (comment, chains) in SYSTEMS.items():
        full = os.path.join("yaml", path + ".yaml")
        os.makedirs(os.path.dirname(full), exist_ok=True)
        with open(full, "w") as fh:
            fh.write("\n".join([f"# {c}" for c in comment]
                               + ["version: 1", "sequences:"] + chains) + "\n")
    print(f"wrote {len(SYSTEMS)} YAMLs under yaml/")
    for path in SYSTEMS:
        print("   ", path + ".yaml")


if __name__ == "__main__":
    main()
