#!/usr/bin/env python3
"""
Build AlphaFold-3 server JSONs for the ON1:ON2 duplex in four backbone combinations.

ON1 = 5'-GTTTCCACGGGA-3'
ON2 = 5'-TCCCGTGGAAAC-3'   (in the real assay: 5'-SH-C6-...; the linker is dropped, see README)

ON2 is the reverse complement of ON1 -- both are written 5'->3' and pair antiparallel
with 12/12 Watson-Crick pairs. Neither strand gets reversed.

"XNA" here = fully 2'-O-methyl RNA, matching the previous 50-mer jobs: T -> U on the base,
and every position carries a CCD 2'-O-methyl component.
"""
import json, sys

ON1 = "GTTTCCACGGGA"
ON2 = "TCCCGTGGAAAC"

# 2'-O-methyl CCD codes, keyed by RNA base
OME = {"A": "A2M", "C": "OMC", "G": "OMG", "U": "OMU"}


def dna_entity(seq):
    return {"dnaSequence": {"sequence": seq, "count": 1}}


def ome_entity(dna_seq):
    """DNA sequence -> fully 2'-O-methyl RNA entity (T becomes U)."""
    rna = dna_seq.replace("T", "U")
    mods = [{"modificationType": "CCD_" + OME[b], "basePosition": i + 1}
            for i, b in enumerate(rna)]
    return {"rnaSequence": {"sequence": rna, "count": 1, "modifications": mods}}


def job(name, on1_xna, on2_xna, seeds):
    return {
        "name": name,
        "modelSeeds": seeds,
        "sequences": [
            ome_entity(ON1) if on1_xna else dna_entity(ON1),
            ome_entity(ON2) if on2_xna else dna_entity(ON2),
        ],
        "dialect": "alphafoldserver",
        "version": 1,
    }


SCENARIOS = [
    ("duplex_ON1_DNA_ON2_DNA", False, False),
    ("duplex_ON1_XNA_ON2_DNA", True,  False),
    ("duplex_ON1_DNA_ON2_XNA", False, True),
    ("duplex_ON1_XNA_ON2_XNA", True,  True),
]


def main():
    seeds = [int(a) for a in sys.argv[1:]]          # e.g. ./make_af3_jobs.py 1 2 3
    tag = "_seeds-" + "-".join(map(str, seeds)) if seeds else ""

    for name, a, b in SCENARIOS:                     # one file per scenario
        with open(f"{name}{tag}.json", "w") as fh:
            json.dump([job(name, a, b, seeds)], fh, indent=2)

    allj = [job(name, a, b, seeds) for name, a, b in SCENARIOS]
    with open(f"all_four_scenarios{tag}.json", "w") as fh:   # all four in one upload
        json.dump(allj, fh, indent=2)

    print(f"wrote 4 single-job files + all_four_scenarios{tag}.json")
    print(f"modelSeeds = {seeds if seeds else '[] (server assigns a random seed)'}\n")
    for name, a, b in SCENARIOS:
        j = job(name, a, b, seeds)
        for who, e in zip(("ON1", "ON2"), j["sequences"]):
            k = "rnaSequence" if "rnaSequence" in e else "dnaSequence"
            s = e[k]
            n = len(s.get("modifications", []))
            print(f"  {name:26s} {who}: {k:12s} {s['sequence']}  "
                  f"{'%d mods' % n if n else 'unmodified'}")
        print()


if __name__ == "__main__":
    main()
