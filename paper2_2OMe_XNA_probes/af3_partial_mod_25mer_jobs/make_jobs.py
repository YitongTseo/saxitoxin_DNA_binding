#!/usr/bin/env python3
"""
Build AlphaFold-3 job files for the TERMINALLY modified 25-mer capture probes.

  Capture L5-ON  /5ThioMC6-D/ AC GCC GTC GCA CAC GTA GGT +G+A+T +G+T
                 = 20 nt DNA + 5 nt LNA at the 3' end
  Capture m5-ON  /5ThioMC6-D/ AC GCC GTC GCA CAC GTA GGT mGmAmU mGmU
                 = 20 nt DNA + 5 nt 2'-O-methyl RNA at the 3' end
  sxtA4          5'-ACATCACCTACGTGTGCGACGGCGT-3'   (DNA, reverse complement of the probe)

Four systems: ss_capture_L5_ON, ss_capture_m5_ON, duplex_capture_L5_ON_sxtA4,
duplex_capture_m5_ON_sxtA4.

!! These jobs CANNOT be run on the public AlphaFold Server (alphafoldserver.com). !!
A server `dnaSequence` accepts only the nine DNA modifications
CCD_5CM, CCD_C34, CCD_5HC, CCD_6OG, CCD_6MA, CCD_1CC, CCD_8OG, CCD_5FC, CCD_3DR,
and a server `rnaSequence` only the fourteen RNA ones
CCD_PSU, CCD_5MC, CCD_OMC, CCD_4OC, CCD_5MU, CCD_OMU, CCD_UR3, CCD_A2M, CCD_MA6,
CCD_6MZ, CCD_2MG, CCD_OMG, CCD_7MG, CCD_RSQ.
There is no LNA component on either list, the 2'-OMe components exist only for RNA chains,
and the server dialect has no bondedAtomPairs, so a chain that is part deoxyribose and part
2'-OMe ribose (or LNA) cannot be expressed at all.  See README.md.

So this script writes **local / open-source AlphaFold 3** inputs (dialect "alphafold3"),
where a modification may be any CCD code.  The residues used:

  LNA   LCG  LNA-guanosine        TLN  LNA-thymidine       LCA  LNA-adenosine
  2'-OMe  OMG / A2M / OMU        (same components as the fully modified Capture mON jobs)

All are 'RNA linking' components placed inside a chain declared as DNA.  AlphaFold 3's input
layer does not check that a modification's polymer type matches the chain's, so the result is
one covalently continuous 25-mer with deoxyribose at 1-20 and the bridged / 2'-OMe sugar at
21-25.  This is undocumented behaviour: check the connectivity of the output mmCIF before
trusting a production run (analysis/check_junction.py).

Usage:
  python3 make_jobs.py            -> 4 job files, modelSeeds [1, 2, 3], + all_four_systems.json
  python3 make_jobs.py 1 2 3 4 5  -> same four systems with the seeds given
"""
import json, sys

PROBE_DNA = "ACGCCGTCGCACACGTAGGTGATGT"        # Capture ON, the unmodified parent
SXTA4     = "ACATCACCTACGTGTGCGACGGCGT"
MOD_FROM  = 21                                  # first modified position, 1-based
TAIL      = PROBE_DNA[MOD_FROM - 1:]            # "GATGT"

# CCD codes for the modified residues, keyed by the DNA base they replace.
LNA  = {"A": "LCA", "G": "LCG", "T": "TLN"}                 # beta-D-LNA
OME  = {"A": "A2M", "C": "OMC", "G": "OMG", "T": "OMU"}     # 2'-OMe RNA (T -> 2'-OMe-U)


def dna_chain(chain_id, seq, mods=None, description=None):
    d = {"id": chain_id, "sequence": seq}
    if mods:
        d["modifications"] = mods
    if description:
        d["description"] = description
    return {"dna": d}


def tail_mods(table):
    """Modifications for the 3'-terminal five residues, from a base -> CCD table."""
    return [{"modificationType": table[b], "basePosition": MOD_FROM + i}
            for i, b in enumerate(TAIL)]


def probe_chain(chain_id, chemistry):
    table, label = {"LNA": (LNA, "LNA"), "OME": (OME, "2'-O-methyl RNA")}[chemistry]
    return dna_chain(
        chain_id, PROBE_DNA, tail_mods(table),
        f"Capture probe, 25 nt: DNA 1-20, {label} 21-25 (3' terminal five). "
        f"5'-thiol-C6 linker not modelled.")


def job(name, chains, seeds):
    return {"name": name, "modelSeeds": seeds, "sequences": chains,
            "dialect": "alphafold3", "version": 4}


def systems():
    return [
        ("ss_capture_L5_ON",          lambda: [probe_chain("A", "LNA")]),
        ("ss_capture_m5_ON",          lambda: [probe_chain("A", "OME")]),
        ("duplex_capture_L5_ON_sxtA4",
         lambda: [probe_chain("A", "LNA"),
                  dna_chain("B", SXTA4, description="sxtA4 target, DNA")]),
        ("duplex_capture_m5_ON_sxtA4",
         lambda: [probe_chain("A", "OME"),
                  dna_chain("B", SXTA4, description="sxtA4 target, DNA")]),
    ]


def check():
    rc = SXTA4.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert len(PROBE_DNA) == len(SXTA4) == 25
    assert rc == PROBE_DNA, "sxtA4 must be the reverse complement of the capture probe"
    assert TAIL == "GATGT", TAIL
    assert all(b in LNA and b in OME for b in TAIL)
    print("checks passed: 25 nt each; sxtA4 == revcomp(probe); modified tail = "
          f"{TAIL} at positions {MOD_FROM}-25\n")


def main():
    check()
    seeds = [int(a) for a in sys.argv[1:]] or [1, 2, 3]

    jobs = []
    for name, chains in systems():
        j = job(name, chains(), seeds)
        jobs.append(j)
        with open(f"{name}.json", "w") as fh:
            json.dump(j, fh, indent=2)          # local AF3 takes one job object or a list

    with open("all_four_systems.json", "w") as fh:
        json.dump(jobs, fh, indent=2)

    print(f"wrote {len(jobs)} job files + all_four_systems.json, modelSeeds={seeds}\n")
    for j in jobs:
        print(f"  {j['name']}")
        for c in j["sequences"]:
            d = c["dna"]
            mods = ", ".join(f"{m['modificationType']}@{m['basePosition']}"
                             for m in d.get("modifications", [])) or "unmodified DNA"
            print(f"      chain {d['id']}  {d['sequence']}  [{mods}]")
    print()


if __name__ == "__main__":
    main()
