# AF3 jobs — sxtA4 capture probes (collaborator request, Oct 2026)

## The strands

```
Capture ON   5'-A C G C C G T C G C A C A C G T A G G T G A T G T-3'
                | | | | | | | | | | | | | | | | | | | | | | | | |     25/25 Watson-Crick
sxtA4        3'-T G C G G C A G C G T G T G C A T C C A C T A C A-5'
```

| Name | Sequence (5′→3′) | Chemistry | Source notation |
|---|---|---|---|
| Capture ON | `ACGCCGTCGCACACGTAGGTGATGT` | DNA | `5′-SH-C6-ACGCCGTCGCACACGTAGGTGATGT-3′` |
| Capture mON | `ACGCCGUCGCACACGUAGGUGAUGU` | fully 2′-OMe RNA | `/5ThioMC6-D/mAmC mGmCmC mGmUmC …` |
| sxtA4 | `ACATCACCTACGTGTGCGACGGCGT` | DNA | gene target |

- sxtA4 is the **exact reverse complement** of Capture ON. Both are written 5′→3′ and are
  **not reversed** in the JSON — AF3 pairs them antiparallel on its own.
- Capture mON is Capture ON with T→U on a 2′-OMe backbone. In the JSON it is an `rnaSequence`
  with all 25 positions carrying a CCD 2′-O-methyl component
  (`CCD_A2M` / `CCD_OMC` / `CCD_OMG` / `CCD_OMU`), the same convention as
  `../XNA_AF3_Structures/af3_2OMe_server.json` and `../af3_duplex_jobs/`.
- The 5′-thiol-C6 linker (`SH-C6` / `/5ThioMC6-D/`) is **dropped** — the server has no CCD
  component for it. Models are of the bare oligos, not the surface-tethered construct.

## The five jobs

| File | System | Entities |
|---|---|---|
| `ss_capture_ON.json` | single strand | DNA |
| `ss_capture_mON.json` | single strand | 2′-OMe |
| `ss_sxtA4.json` | single strand | DNA |
| `duplex_capture_ON_sxtA4.json` | Capture ON / sxtA4 | DNA : DNA |
| `duplex_capture_mON_sxtA4.json` | Capture mON / sxtA4 | 2′-OMe : DNA |
| `all_five_systems.json` | all five in one upload, random seeds | |
| `all_five_systems_3reps_seeds-1-2-3.json` | **15 jobs**: all five systems × seeds 1, 2, 3 | |

## Regenerating / setting seeds

```bash
python3 make_af3_jobs.py          # 5 jobs, modelSeeds: []  -> server picks a random seed
python3 make_af3_jobs.py 1 2 3    # 15 jobs, one per system x seed, named <system>_seed<k>
```

The AlphaFold Server honours **one seed per job**, so pinned replicates have to be separate
jobs rather than a single job with `modelSeeds: [1, 2, 3]`. Each job still returns 5 ranked
models (diffusion samples from that one seed), so 3 seeds x 5 samples = 15 models per system.
The 15-job file fits inside the server's daily cap of 30 jobs.

The script asserts that the three strands are 25 nt, that mON == ON with T→U, and that
sxtA4 == revcomp(Capture ON) before writing anything.

## Caveats carried over from the ON1:ON2 work

- **Single-stranded predictions will be low-confidence.** AF3 is not an MD engine; a 25-mer
  with no partner has no stable fold to find, so expect low pLDDT and treat the ss models as
  starting coordinates for MD rather than as structures in their own right.
- **T→U removes the 5-methyl group.** The Capture ON vs mON comparison confounds the 2′-OMe
  sugar with loss of the thymine methyl at 6 positions. Faithful if the real oligo is standard
  2′-OMe-U; if it is 2′-OMe-5-Me-U, the model understates the construct.
- **The collaborator asked for MD.** These AF3 runs give the starting structures; the actual
  simulations still need to be set up separately (e.g. the HADDOCK/MD pipeline already in this
  repo).

## Results

All 15 jobs ran (Oct 2026). Raw output is in `fold_*.zip` / `unz/`, the 75 models renamed in
`structures/`, and the analysis in `analysis/` with figures in `figures/`.

**Read `REPORT.md`.** Short version: both duplexes form 25/25 pairs and converge to < 1 Å; the
2′-OMe probe switches the whole duplex to A-form (as in the 12-mer study); all three single
strands fold back on themselves in AF3, but nearest-neighbour thermodynamics says those folds are
marginal (−3 to −7 kcal/mol), so the pLDDT of 88 for single-stranded sxtA4 is not evidence of a
stable structure. Medoid models for MD are in `structures/oriented/`.
