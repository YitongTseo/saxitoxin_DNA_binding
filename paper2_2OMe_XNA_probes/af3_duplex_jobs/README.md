# AF3 jobs — ON1:ON2 duplex, four backbone combinations

## The strands

```
ON1  5'-G T T T C C A C G G G A-3'
        | | | | | | | | | | | |          12/12 Watson-Crick, no mismatches
ON2  3'-C A A A G G T G C C C T-5'
```

- `ON1` = `GTTTCCACGGGA`
- `ON2` = `TCCCGTGGAAAC`  (in the assay: `5'-SH-C6-TCCCGTGGAAAC-3'`)

### Strand names

| Name | Sequence (5′→3′) | Chemistry | Notation in the assay |
|---|---|---|---|
| ON1 | `GTTTCCACGGGA` | DNA | `5′-GTT TCC ACG GGA-3′` |
| ON2 | `TCCCGTGGAAAC` | DNA | `5′-/5ThioMC6-D/TCC CGT GGA AAC-3′` |
| mON1 | `GUUUCCACGGGA` | fully 2′-OMe RNA | `5′-mGmUmU mUmCmC mAmCmG mGmGmA-3′` |
| mON2 | `UCCCGUGGAAAC` | fully 2′-OMe RNA | `5′-/5ThioMC6-D/mUmC mCmCmG mUmGmG mAmAmA mC-3′` |

The four duplexes are therefore **ON1 : ON2**, **mON1 : ON2**, **ON1 : mON2** and
**mON1 : mON2**. File names keep the older keys `DNA-DNA`, `XNA-DNA`, `DNA-XNA`, `XNA-XNA`
(ON1 chemistry first, "XNA" = 2′-OMe).

**ON2 is already the reverse complement of ON1.** Both are written 5′→3′, which is the
convention AF3 expects, and two 5′→3′ sequences that are reverse complements pair antiparallel
automatically. **Do not reverse either strand** — reversing ON2 would give
`CAAAGGTGCCCT`, which is the complement read backwards and would produce a non-complementary
input.

`ON2` is positions **21–32 of the original 50-mer aptamer**
(`GGCGGGTTTTGAGGGTCGCATCCCGTGGAAACAGGTTCATTGTTCCCGCC`). `ON1` does not appear in the aptamer —
it is the added complementary strand.

## The four jobs

| File | ON1 | ON2 |
|---|---|---|
| `duplex_ON1_DNA_ON2_DNA.json` | DNA | DNA |
| `duplex_ON1_XNA_ON2_DNA.json` | 2′-OMe | DNA |
| `duplex_ON1_DNA_ON2_XNA.json` | DNA | 2′-OMe |
| `duplex_ON1_XNA_ON2_XNA.json` | 2′-OMe | 2′-OMe |
| `all_four_scenarios.json` | all four jobs in one upload | |

Each 2′-OMe strand is submitted as an `rnaSequence` with all 12 positions carrying a CCD
2′-O-methyl component (`CCD_OMG` / `CCD_OMC` / `CCD_OMU` / `CCD_A2M`), matching the convention
used in `../XNA_AF3_Structures/af3_2OMe_server.json`.

## The four single-strand jobs

The same four strands on their own, for the single-strand reference structures (and for the
noninteracting-single-strand CD comparison):

| File | Strand | Entity |
|---|---|---|
| `ss_ON1.json` | ON1 | `dnaSequence` |
| `ss_ON2.json` | ON2 | `dnaSequence` |
| `ss_mON1.json` | mON1 | `rnaSequence`, 12 × 2′-OMe |
| `ss_mON2.json` | mON2 | `rnaSequence`, 12 × 2′-OMe |
| `all_four_single_strands.json` | all four jobs in one upload, `modelSeeds: []` | |
| `all_four_single_strands_5reps_seeds-1-2-3-4-5.json` | **the one to upload**: 20 jobs, 4 strands × seeds 1–5 | |

Written by `make_af3_ss_jobs.py`, same chemistry conventions as the duplexes. The server takes
only one seed per job, so replicates are separate jobs: 4 strands × 5 seeds × 5 models = 100
models, matching the duplexes, whose finished runs used seeds 1–5 explicitly (confirmed from the
`*_job_request.json` in `unz/`). The `modelSeeds: []` files are the alternative — upload one of
them five times and let the server randomise instead.

A 12-mer single strand is a *hard* target: it has no defined fold, so expect low pLDDT and models
that disagree with each other. That is the honest answer, not a failure — report the spread rather
than a single "structure", and treat these mainly as the reference state for the duplexes.

## Two decisions worth knowing about

**1. The SH-C6 linker is dropped.** The AF3 server has no CCD component for a 5′-hexanethiol
linker, so it cannot be modelled. This costs nothing structurally — the linker is a flexible
aliphatic tether to the gold surface and does not touch the duplex. Just remember the models are
of the bare 12-mer duplex, not of the surface-tethered construct.

**2. T becomes U in the 2′-OMe strands.** Converting a DNA strand to 2′-OMe RNA changes thymine
to uracil, which *also removes the base's 5-methyl group*. So a DNA↔2′-OMe comparison technically
confounds two changes: the 2′-sugar modification and the loss of the 5-methyl on every T. ON1 has
three T's and ON2 has two, so this is not negligible.

This is faithful **if** your actual oligos are standard 2′-OMe-U. If they are
2′-OMe-5-methyl-U (ribothymidine), the models understate the real construct. Worth checking your
synthesis spec.

## Regenerating / setting seeds

```bash
python3 make_af3_jobs.py            # modelSeeds: []  -> server picks a random seed
python3 make_af3_jobs.py 1 2 3      # modelSeeds: [1, 2, 3]
```

`modelSeeds: []` is the format proven to work in the previous submissions — the server assigned
seed `1302094788` to the DNA job that way. For replicates, either pin seeds explicitly or just
upload `all_four_scenarios.json` several times and let the server randomise.

## Note on the earlier 50-mer analysis

This is a different system: a 12-bp duplex, not a folded aptamer. From
`../XNA_AF3_Structures/REPORT.md`, what **carries over** is the local chemistry — sugar pucker,
helical rise, A- vs B-form, the 2′-OMe stereochemistry check. What **does not** carry over is
anything about the three-way junction or inter-stem packing; there are no stems or junction here.

A duplex is also a much easier prediction than a folded aptamer, so expect substantially higher
pLDDT this time — and the DNA:2′-OMe hybrids are the interesting cases, since hybrid duplexes
typically adopt an intermediate geometry between A- and B-form.
