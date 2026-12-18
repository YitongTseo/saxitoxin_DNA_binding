# AF3 jobs — terminally modified 25-mer capture probes (L5-ON, m5-ON)

Future-work structures requested for the 25-mer sensing system: capture probes in which only the
**3′-terminal five bases are modified**, as LNA (`Capture L5-ON`) or as 2′-O-methyl RNA
(`Capture m5-ON`), free and hybridised to the sxtA4 target.

| Name | Written as | Modelled as |
|---|---|---|
| Capture L5-ON | `/5ThioMC6-D/AC GCC GTC GCA CAC GTA GGT +G+A+T +G+T` | DNA 1–20 + LNA 21–25 |
| Capture m5-ON | `/5ThioMC6-D/AC GCC GTC GCA CAC GTA GGT mGmAmU mGmU` | DNA 1–20 + 2′-OMe 21–25 |
| sxtA4 (target) | `5′-ACATCACCTACGTGTGCGACGGCGT-3′` | DNA, unmodified |

The parent sequence is the same `Capture ON` as in `../af3_capture_probe_jobs`
(`ACGCCGTCGCACACGTAGGTGATGT`); the modified tail is `GATGT`, positions 21–25. sxtA4 is its exact
reverse complement, so both strands are written 5′→3′ and neither is reversed. The 5′-thiol-C6
linker is dropped, as in every other job in this repository.

Four systems: `ss_capture_L5_ON`, `ss_capture_m5_ON`, `duplex_capture_L5_ON_sxtA4`,
`duplex_capture_m5_ON_sxtA4` — plus `all_four_systems.json` with all four.

## These cannot be run on the public AlphaFold Server

This is the one thing to know before planning the runs. The `alphafoldserver` dialect fixes a
chain's sugar chemistry by its entity type and allows only a short whitelist of modifications:

- `dnaSequence` → `CCD_5CM`, `CCD_C34`, `CCD_5HC`, `CCD_6OG`, `CCD_6MA`, `CCD_1CC`, `CCD_8OG`, `CCD_5FC`, `CCD_3DR`
- `rnaSequence` → `CCD_PSU`, `CCD_5MC`, `CCD_OMC`, `CCD_4OC`, `CCD_5MU`, `CCD_OMU`, `CCD_UR3`, `CCD_A2M`, `CCD_MA6`, `CCD_6MZ`, `CCD_2MG`, `CCD_OMG`, `CCD_7MG`, `CCD_RSQ`

Consequences:

1. **No LNA at all.** No bridged-sugar component appears on either list, so `Capture L5-ON` is
   out of reach of the server in any form.
2. **2′-OMe only inside an RNA chain.** `CCD_OMG` and friends are accepted only inside an
   `rnaSequence`, so they cannot be placed at positions 21–25 of a DNA strand. That is exactly
   why the already-completed `Capture mON` jobs are *fully* 2′-OMe.
3. **No way to splice two chains.** The server dialect has no `bondedAtomPairs`, so a 20-mer
   `dnaSequence` plus a 5-mer `rnaSequence` would be two separate, unlinked molecules — not one
   probe.

So the JSONs here use the **local / open-source AlphaFold 3** dialect (`"dialect":
"alphafold3"`, `"version": 4`), which accepts any CCD code as a modification.

## The modified residues

| Position | Base | LNA | 2′-OMe |
|---|---|---|---|
| 21 | G | `LCG` | `OMG` |
| 22 | A | `LCA` | `A2M` |
| 23 | T | `TLN` | `OMU` |
| 24 | G | `LCG` | `OMG` |
| 25 | T | `TLN` | `OMU` |

`LCA` / `LCG` / `TLN` are the β-D-LNA adenosine, guanosine and thymidine components — the name
`2,5-dioxabicyclo[2.2.1]heptane` in the CCD entry *is* the 2′-O,4′-C-methylene bridge. (`ATL` is
the α-L-LNA thymidine diastereomer; don't use it unless the probe really is α-L. There is no
unmethylated LNA-C in the CCD — `LCC`/`LKC` are LNA 5-methyl-C — but the tail has no C, so it
does not matter here.) The 2′-OMe codes are the same ones used for `Capture mON`.

## Caveat on how the chimera is expressed

All of these are `RNA linking` components placed inside a chain declared as DNA. AlphaFold 3's
input layer does not check that a modification's polymer type matches its chain's, so position
*i* is simply overwritten with the component given and the chain stays one covalent polymer. It
works, but it is **undocumented behaviour, not a stated feature**. Before a production run,
predict one single strand and check the backbone:

```bash
cd analysis
python3 check_junction.py ../structures/ss_capture_m5_ON_seed1_model0.cif
```

It prints the O3′(i)–P(i+1) distance for every step (a phosphodiester bond is 1.5–1.7 Å) and
flags any break, and it labels each residue's sugar as deoxy / 2′-O-substituted / bridged — so
the DNA→LNA junction at 20→21 is visible in one line. If the junction ever comes out broken, the
documented alternative is to define the five residues in `userCCD`, which AF3 explicitly
supports for polymer modifications.

Two further caveats, inherited from the other studies here:

- **T→U in the 2′-OMe tail** also removes the thymine 5-methyl group (two T's in `GATGT`). If the
  real oligo is 2′-OMe-5-methyl-U, the model understates it. LNA-T (`TLN`) keeps the methyl, so
  the L5 and m5 probes are not modified-for-modified equivalents in that respect.
- **AF3 has no energy function.** It will not tell you whether a five-base LNA clamp raises Tm,
  and pLDDT is geometric confidence, not stability. Expect it to over-idealise the modified tail
  towards A-form, as it does for the full hybrids. ΔG/Tm estimates have to come from
  nearest-neighbour thermodynamics (and the usual NN parameters do not cover LNA well either).

## If local AF3 is not available

Running these needs the open-source AlphaFold 3 code, the model parameters (a request form to
DeepMind) and a GPU. Two alternatives, in order of how little work they are:

1. **Boltz-2**, which this repository already uses (`../../BOLTZ-2_folds/`) — it takes per-residue
   CCD modifications in its YAML input and runs on a local GPU with openly available weights.
2. **userCCD + local AF3**, if the plain modification route above ever misbehaves.

Say the word and the Boltz-2 YAMLs can be generated from the same sequence definitions.

## Regenerating

```bash
python3 make_jobs.py            # modelSeeds [1, 2, 3], matching ../af3_capture_probe_jobs
python3 make_jobs.py 1 2 3 4 5  # five seeds
```
