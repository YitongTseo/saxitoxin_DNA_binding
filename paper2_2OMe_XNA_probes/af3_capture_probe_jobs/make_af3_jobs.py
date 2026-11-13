#!/usr/bin/env python3
"""
Build AlphaFold-3 server JSONs for the sxtA4 capture-probe systems (collaborator request).

Capture ON   = 5'-SH-C6-ACGCCGTCGCACACGTAGGTGATGT-3'      (DNA, 25 nt)
Capture mON  = /5ThioMC6-D/ mAmCmGmCmCmGmUmCmGmCmAmCmAmCmGmUmAmGmGmUmGmAmUmGmU
             = 5'-ACGCCGUCGCACACGUAGGUGAUGU-3'              (fully 2'-O-methyl RNA, 25 nt)
sxtA4        = 5'-ACATCACCTACGTGTGCGACGGCGT-3'              (DNA, 25 nt)

sxtA4 is the exact reverse complement of Capture ON (25/25 Watson-Crick pairs), and Capture mON
is Capture ON with T -> U on a 2'-OMe backbone.  All strands are written 5'->3' and are NOT
reversed; two 5'->3' reverse-complement strands pair antiparallel automatically.

The 5'-thiol-C6 linker is dropped (no CCD component on the server), same as the ON1:ON2 jobs.

Five jobs:
  ss_capture_ON            single strand, DNA
  ss_capture_mON           single strand, 2'-OMe
  ss_sxtA4                 single strand, DNA
  duplex_capture_ON_sxtA4  DNA : DNA
  duplex_capture_mON_sxtA4 2'-OMe : DNA

Usage:
  python3 make_af3_jobs.py            -> 5 jobs, random seeds (all_five_systems.json + singles)
  python3 make_af3_jobs.py 1 2 3      -> 15 jobs, one per system x seed (the server allows only
                                         one seed per job, so replicates are separate jobs)
"""
import json, sys

CAPTURE_ON  = "ACGCCGTCGCACACGTAGGTGATGT"
CAPTURE_mON = "ACGCCGUCGCACACGUAGGUGAUGU"      # transcribed from the IDT mX notation
SXTA4       = "ACATCACCTACGTGTGCGACGGCGT"

OME = {"A": "A2M", "C": "OMC", "G": "OMG", "U": "OMU"}   # 2'-O-methyl CCD codes


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def dna_entity(seq):
    return {"dnaSequence": {"sequence": seq, "count": 1}}


def ome_entity(rna):
    mods = [{"modificationType": "CCD_" + OME[b], "basePosition": i + 1}
            for i, b in enumerate(rna)]
    return {"rnaSequence": {"sequence": rna, "count": 1, "modifications": mods}}


def job(name, entities, seeds):
    return {"name": name, "modelSeeds": seeds, "sequences": entities,
            "dialect": "alphafoldserver", "version": 1}


def check():
    assert len(CAPTURE_ON) == len(CAPTURE_mON) == len(SXTA4) == 25
    assert CAPTURE_mON == CAPTURE_ON.replace("T", "U"), "mON must be ON with T->U"
    assert SXTA4 == revcomp(CAPTURE_ON), "sxtA4 must be the reverse complement of Capture ON"
    print("checks passed: 25 nt each; mON == ON(T->U); sxtA4 == revcomp(Capture ON)\n")


def main():
    check()
    seeds = [int(a) for a in sys.argv[1:]]

    systems = [
        ("ss_capture_ON",            lambda: [dna_entity(CAPTURE_ON)]),
        ("ss_capture_mON",           lambda: [ome_entity(CAPTURE_mON)]),
        ("ss_sxtA4",                 lambda: [dna_entity(SXTA4)]),
        ("duplex_capture_ON_sxtA4",  lambda: [dna_entity(CAPTURE_ON), dna_entity(SXTA4)]),
        ("duplex_capture_mON_sxtA4", lambda: [ome_entity(CAPTURE_mON), dna_entity(SXTA4)]),
    ]

    if not seeds:
        # one job per system, server picks a random seed
        jobs = [job(name, ents(), []) for name, ents in systems]
        for j in jobs:
            with open(f"{j['name']}.json", "w") as fh:
                json.dump([j], fh, indent=2)
        combined = "all_five_systems.json"
    else:
        # The AlphaFold Server accepts only ONE seed per job, so each replicate is its own job:
        # 5 systems x N seeds = 5N jobs, named <system>_seed<k>.
        jobs = [job(f"{name}_seed{s}", ents(), [s]) for name, ents in systems for s in seeds]
        combined = f"all_five_systems_{len(seeds)}reps_seeds-{'-'.join(map(str, seeds))}.json"

    with open(combined, "w") as fh:
        json.dump(jobs, fh, indent=2)

    print(f"wrote {len(jobs)} jobs -> {combined}")
    print(f"seeds = {seeds if seeds else '[] (server assigns a random seed)'}\n")
    for j in jobs:
        print(f"  {j['name']:36s} modelSeeds={j['modelSeeds']}")
        for e in j["sequences"]:
            k = "rnaSequence" if "rnaSequence" in e else "dnaSequence"
            s = e[k]
            n = len(s.get("modifications", []))
            print(f"      {k:12s} {s['sequence']}  {'%d 2-OMe mods' % n if n else 'unmodified DNA'}")
    print()


if __name__ == "__main__":
    main()
