#!/usr/bin/env python3
"""
Build AlphaFold-3 server JSONs for the four 12-mer SINGLE strands.

Companion to make_af3_jobs.py, which builds the four ON1:ON2 duplexes.  Same strands,
same chemistry conventions, one chain per job:

  ss_ON1    5'-GTT TCC ACG GGA-3'                      DNA
  ss_ON2    5'-/5ThioMC6-D/TCC CGT GGA AAC-3'          DNA  (linker not modelled)
  ss_mON1   5'-mGmUmU mUmCmC mAmCmG mGmGmA-3'          fully 2'-O-methyl RNA
  ss_mON2   5'-/5ThioMC6-D/mUmC mCmCmG mUmGmG mAmAmA mC-3'   fully 2'-O-methyl RNA

"XNA"/"m" = fully 2'-O-methyl RNA: T -> U on the base, and every position carries a CCD
2'-O-methyl component (A2M / OMC / OMG / OMU).  The 5'-thiol-C6 surface linker has no CCD
component on the server and is dropped, exactly as in the duplex jobs.

Usage:
  python3 make_af3_ss_jobs.py          -> 4 jobs, empty modelSeeds (server picks a random
                                          seed).  This matches how the duplexes were run:
                                          upload the same file 5 times for 5 independent
                                          seeds x 5 models = 25 models per strand.
  python3 make_af3_ss_jobs.py 1 2 3 4 5 -> 20 jobs, one per strand x seed, named
                                          <strand>_seed<k> (the server takes one seed/job).
"""
import json, sys

ON1 = "GTTTCCACGGGA"
ON2 = "TCCCGTGGAAAC"

OME = {"A": "A2M", "C": "OMC", "G": "OMG", "U": "OMU"}   # 2'-O-methyl CCD codes


def dna_entity(seq):
    return {"dnaSequence": {"sequence": seq, "count": 1}}


def ome_entity(dna_seq):
    """DNA sequence -> fully 2'-O-methyl RNA entity (T becomes U)."""
    rna = dna_seq.replace("T", "U")
    mods = [{"modificationType": "CCD_" + OME[b], "basePosition": i + 1}
            for i, b in enumerate(rna)]
    return {"rnaSequence": {"sequence": rna, "count": 1, "modifications": mods}}


def job(name, entity, seeds):
    return {"name": name, "modelSeeds": seeds, "sequences": [entity],
            "dialect": "alphafoldserver", "version": 1}


STRANDS = [
    ("ss_ON1",  lambda: dna_entity(ON1)),
    ("ss_ON2",  lambda: dna_entity(ON2)),
    ("ss_mON1", lambda: ome_entity(ON1)),
    ("ss_mON2", lambda: ome_entity(ON2)),
]


def main():
    seeds = [int(a) for a in sys.argv[1:]]

    if not seeds:
        jobs = [job(name, ent(), []) for name, ent in STRANDS]
        combined = "all_four_single_strands.json"
        for j in jobs:
            with open(f"{j['name']}.json", "w") as fh:
                json.dump([j], fh, indent=2)
    else:
        jobs = [job(f"{name}_seed{s}", ent(), [s]) for name, ent in STRANDS for s in seeds]
        combined = (f"all_four_single_strands_{len(seeds)}reps_"
                    f"seeds-{'-'.join(map(str, seeds))}.json")

    with open(combined, "w") as fh:
        json.dump(jobs, fh, indent=2)

    print(f"wrote {len(jobs)} jobs -> {combined}")
    print(f"seeds = {seeds if seeds else '[] (server assigns a random seed)'}\n")
    for j in jobs:
        e = j["sequences"][0]
        k = "rnaSequence" if "rnaSequence" in e else "dnaSequence"
        s = e[k]
        n = len(s.get("modifications", []))
        print(f"  {j['name']:22s} {k:12s} {s['sequence']}  "
              f"{'%d 2-OMe mods' % n if n else 'unmodified DNA'}")
    print()


if __name__ == "__main__":
    main()
