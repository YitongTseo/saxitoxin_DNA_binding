#!/usr/bin/env python3
"""
Write Boltz-2 YAML inputs for the 25-mer capture-probe systems.

Boltz-2 is the fallback for the structures the AlphaFold Server cannot express: a chain that is
part DNA and part LNA or 2'-O-methyl RNA (see ../af3_partial_mod_25mer_jobs/README.md).  Boltz
takes per-residue CCD modifications on a `dna` entity with no whitelist and no polymer-type
check, so the chimeric probes go in directly.

Six YAMLs, in two groups:

  calibration/   the two duplexes AlphaFold 3 has already predicted, re-run here so the Boltz-2
                 models can be compared against them before anything new is believed:
                   calib_duplex_capture_ON_sxtA4    DNA : DNA
                   calib_duplex_capture_mON_sxtA4   fully 2'-OMe : DNA
  requested/     the four new systems:
                   ss_capture_L5_ON, ss_capture_m5_ON,
                   duplex_capture_L5_ON_sxtA4, duplex_capture_m5_ON_sxtA4

One system per file on purpose: boltz groups entities by (type, sequence) and reads
`modifications` from the first match, so two chains with the same bases but different
modifications in one file are silently merged (upstream PR #728, still open).

Run them with:
  boltz predict <file.yaml> --accelerator mps --use_potentials \
      --diffusion_samples 5 --seed <N> --out_dir <dir>
`--use_potentials` matters here: it is the only thing that applies chirality constraints to
modified residues, and it lifts Boltz-2's physical-validity score from 0.38 to 0.94.
"""
import os

PROBE_DNA = "ACGCCGTCGCACACGTAGGTGATGT"        # Capture ON
PROBE_RNA = PROBE_DNA.replace("T", "U")         # Capture mON, fully 2'-OMe
SXTA4     = "ACATCACCTACGTGTGCGACGGCGT"
MOD_FROM  = 21                                   # 3'-terminal five: GATGT

LNA = {"A": "LCA", "G": "LCG", "T": "TLN"}                  # beta-D-LNA
OME = {"A": "A2M", "C": "OMC", "G": "OMG", "T": "OMU", "U": "OMU"}


def chain(kind, cid, seq, mods=None, indent="  "):
    out = [f"{indent}- {kind}:",
           f"{indent}    id: {cid}",
           f"{indent}    sequence: {seq}"]
    if mods:
        out.append(f"{indent}    modifications:")
        for pos, ccd in mods:
            out += [f"{indent}      - position: {pos}",
                    f"{indent}        ccd: {ccd}"]
    return out


def tail(table, seq=PROBE_DNA):
    """CCD modifications for the 3'-terminal five residues only."""
    return [(MOD_FROM + i, table[b]) for i, b in enumerate(seq[MOD_FROM - 1:])]


def whole(table, seq):
    """CCD modifications for every residue."""
    return [(i + 1, table[b]) for i, b in enumerate(seq)]


def doc(comment, chains):
    return "\n".join([f"# {c}" for c in comment] + ["version: 1", "sequences:"] + chains) + "\n"


SYSTEMS = {
    "calibration/calib_duplex_capture_ON_sxtA4": (
        ["Capture ON : sxtA4 -- plain DNA duplex.",
         "Calibration only: compare with the AlphaFold 3 models in",
         "../af3_capture_probe_jobs/structures/duplex_capture_on_sxta4_*.cif."],
        chain("dna", "A", PROBE_DNA) + chain("dna", "B", SXTA4)),

    "calibration/calib_duplex_capture_mON_sxtA4": (
        ["Capture mON : sxtA4 -- fully 2'-O-methyl probe against the DNA target.",
         "Calibration only: compare with duplex_capture_mon_sxta4_*.cif from AlphaFold 3.",
         "Every residue of chain A is a modified residue, which is the hardest case for",
         "Boltz-2's residue-level tokenization of modifications -- that is the point of",
         "running it."],
        chain("rna", "A", PROBE_RNA, whole(OME, PROBE_RNA)) + chain("dna", "B", SXTA4)),

    "requested/ss_capture_L5_ON": (
        ["Capture L5-ON, free: DNA 1-20 + LNA 21-25 (+G+A+T+G+T).",
         "5'-thiol-C6 linker not modelled."],
        chain("dna", "A", PROBE_DNA, tail(LNA))),

    "requested/ss_capture_m5_ON": (
        ["Capture m5-ON, free: DNA 1-20 + 2'-O-methyl 21-25 (mGmAmU mGmU).",
         "5'-thiol-C6 linker not modelled."],
        chain("dna", "A", PROBE_DNA, tail(OME))),

    "requested/duplex_capture_L5_ON_sxtA4": (
        ["Capture L5-ON : sxtA4. Probe is DNA 1-20 + LNA 21-25; target is plain DNA.",
         "sxtA4 is the exact reverse complement of the probe: 25/25 Watson-Crick."],
        chain("dna", "A", PROBE_DNA, tail(LNA)) + chain("dna", "B", SXTA4)),

    "requested/duplex_capture_m5_ON_sxtA4": (
        ["Capture m5-ON : sxtA4. Probe is DNA 1-20 + 2'-OMe 21-25; target is plain DNA."],
        chain("dna", "A", PROBE_DNA, tail(OME)) + chain("dna", "B", SXTA4)),
}


def main():
    rc = SXTA4.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert rc == PROBE_DNA and len(PROBE_DNA) == 25
    assert PROBE_DNA[MOD_FROM - 1:] == "GATGT"

    for path, (comment, chains) in SYSTEMS.items():
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path + ".yaml", "w") as fh:
            fh.write(doc(comment, chains))
        print(f"wrote {path}.yaml")

    codes = sorted({c for t in (LNA, OME) for c in t.values()})
    print("\nCCD codes used:", " ".join(codes))
    print("Boltz validates these only by looking for <cache>/mols/<CODE>.pkl, so check:")
    print("  ls ~/.boltz/mols/{" + ",".join(codes) + "}.pkl")


if __name__ == "__main__":
    main()
