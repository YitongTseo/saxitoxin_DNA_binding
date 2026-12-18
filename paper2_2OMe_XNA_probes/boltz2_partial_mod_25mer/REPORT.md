# Boltz-2 models of the terminally modified 25-mer capture probes

**Bottom line: three of the four requested structures are usable with caveats; the LNA duplex
is not usable from Boltz-2 — use the Boltz-1 models of it instead.** In `Capture L5-ON : sxtA4`,
Boltz-2 tears the LNA bridge open — the O2′–C6′ bond reaches 3.16 Å against a reference 1.42 Å —
in order to force the locked sugars into the B-form pucker of the surrounding DNA duplex. Those
models are chemically invalid at exactly the five residues the experiment is about. Boltz-1 keeps
the bridge closed (1.45–1.56 Å) and the tail locked North. The other three Boltz-2 structures
reproduce sensible geometry.

This folder exists because the AlphaFold Server cannot express a chain that is part DNA and part
LNA or 2′-OMe (see [`../af3_partial_mod_25mer_jobs/README.md`](../af3_partial_mod_25mer_jobs/README.md)).
Boltz-2 can, so it was run locally on an Apple M3 Pro — about 1 min per job (5 diffusion samples
of a 50-token duplex) with `--accelerator mps --use_potentials`.

## What was run

| System | Chains | Seeds × models |
|---|---|---|
| `calib_duplex_capture_ON_sxtA4` | Capture ON (DNA) : sxtA4 | 1 × 5 |
| `calib_duplex_capture_mON_sxtA4` | Capture mON (fully 2′-OMe) : sxtA4 | 3 × 5 |
| `ss_capture_m5_ON` | DNA 1–20 + 2′-OMe 21–25, free | 3 × 5 |
| `ss_capture_L5_ON` | DNA 1–20 + LNA 21–25, free | 3 × 5 |
| `duplex_capture_m5_ON_sxtA4` | m5 probe : sxtA4 | 3 × 5 |
| `duplex_capture_L5_ON_sxtA4` | L5 probe : sxtA4 | 3 × 5 |

The first two are **calibration**: AlphaFold 3 has already predicted them, so they say whether
Boltz-2 can be trusted on this system at all before anything new is believed. All CCD components
needed (`A2M OMC OMG OMU` for 2′-OMe, `LCA LCG TLN` for LNA) are present in Boltz's component
cache.

## Calibration against AlphaFold 3 — passed

| | pLDDT | WC pairs | rise (Å) | % North sugars | C1′ RMSD to AF3 |
|---|---|---|---|---|---|
| **Capture ON : sxtA4** Boltz-2 | 97.6 | 25/25 | 3.26–3.31 | 8 % (probe) | 1.45–1.85 Å |
| same, AF3 | 85–88 | 25/25 | 3.28–3.35 | 0 % | — |
| **Capture mON : sxtA4** Boltz-2 | 89.0 | 25/25 | 2.78–2.81 | 100 % | 0.71–1.51 Å |
| same, AF3 | 95–96 | 25/25 | 2.75–2.79 | 100 % | — |

Boltz-2 reproduces both: a B-form DNA duplex (South pucker, rise ≈ 3.3 Å) and an A-form 2′-OMe
hybrid (North pucker, rise ≈ 2.8 Å), within 0.7–1.9 Å of the AF3 models. That holds even for the
*fully* 2′-OMe probe, where all 25 residues are modified — the hardest case for Boltz-2's
residue-level handling of modifications.

"% North" is the fraction of sugars with pseudorotation phase in the C3′-endo (A-form) sector,
not a mean P: the partially modified probes are genuinely bimodal, and a mean P of ~80° would
describe no residue that exists.

## The four requested structures

| System | pLDDT | WC pairs | rise (Å) | % North, 1–20 | % North, 21–25 | verdict |
|---|---|---|---|---|---|---|
| `ss_capture_m5_ON` | 65.9 | — | — | 88 % | 100 % | usable, low confidence |
| `ss_capture_L5_ON` | 79.0 | — | — | 95 % | 100 % | usable, low confidence |
| `duplex_capture_m5_ON_sxtA4` | 90.8 | 25/25 | 3.27 | 21 % | 63 % | usable with caveats |
| `duplex_capture_L5_ON_sxtA4` | 87.5 | 25/25 | 3.30 | 9 % | 24 % | **not usable** |

Backbone continuity across the DNA→modified junction is intact in every model of all four
systems: O3′(i)–P(i+1) stays at 1.56–1.63 Å right across position 20→21, so the chimeric chain is
one covalent polymer, as intended.

### The m5 duplex behaves as a terminally modified probe should

25/25 Watson–Crick pairs, overall rise 3.27 Å (B-form), a DNA body that stays South (21 % North)
and a modified tail that goes largely North (63 %) — local A-form character confined to the five
2′-OMe residues, sitting on an otherwise B-form duplex. That is the structural answer the
experiment is asking for, and it is the expected one.

### The L5 duplex is broken at the modified residues

LNA's 2′-O,4′-C-methylene bridge physically locks the sugar at C3′-endo (P ≈ 17°). Boltz-2
gets this right in the **free** L5 strand — the tail sits at P = 18–21°, 100 % North, with the
sugar matching the CCD reference conformer to 0.12–0.16 Å. In the **duplex** it does not:

| | free L5-ON | L5-ON : sxtA4 |
|---|---|---|
| P at positions 21–25 | 18–21° (locked North) | 76–174° (South/East) |
| O2′–C6′ bridge bond | 1.57–1.58 Å | **1.57–3.16 Å** |
| sugar RMSD to CCD ideal | 0.12–0.16 Å | 0.39–0.76 Å |

A 3.1 Å "bond" is not a bond. The model has pulled the bridge apart so the LNA sugars can adopt
the B-form pucker of the neighbouring DNA, which is the one thing LNA cannot do. Anything derived
from these models about the modified tail — pucker, local helix form, how the clamp sits against
the target — would be an artefact.

**Boltz-1 does not have this problem.** The same L5 duplex, same input, 3 seeds × 5 samples
(15 models, `run_boltz1.sh`, kept in [`structures_boltz1/`](structures_boltz1)):

| | Boltz-2 | Boltz-1 |
|---|---|---|
| O2′–C6′ bridge bond (CCD 1.42 Å) | 1.57–3.16 Å | **1.45–1.56 Å** |
| sugar RMSD to CCD ideal, worst residue | 0.39–0.76 Å | **0.08 Å** |
| positions 21–25 North | 24 % | **100 %** (locked, as LNA must be) |
| positions 1–20 North | 9 % | 0 % |
| 25/25 Watson–Crick pairs, backbone breaks | yes, none | yes, none |
| helical rise | 3.30 Å | 3.20–3.28 Å |
| pLDDT | 87.5 | 83.3–83.8 |

So the chemistry of the modified tail is recoverable: Boltz-1 keeps the bridge closed, the five
LNA sugars North and the DNA body B-form. It is a lower-confidence model overall (pLDDT ≈ 84 against
87), and it was only run on this one system, so treat it as the usable answer for the L5
duplex rather than as a general substitute. (Its remaining "flags" in `check_chem.py` are
O2′–C6′ at 1.54–1.56 Å against 1.42 Å, 0.12–0.14 Å long, which is bond-length noise, not a torn bridge.)

This is a known Boltz-2 weakness, not a surprise: upstream issue #518 reports distorted geometry
for CCD-modified polymer residues, because modified residues go through a residue-level
tokenization path and reach the model only through atom-level reference features. The free
strand gets away with it; the duplex, where neighbouring DNA imposes a competing geometry, does
not.

### 2′-OMe methyl bond lengths are sloppy throughout

Independent of the above, and present in every 2′-OMe model including the calibration case that
matched AF3 well:

| O2′–CH₃ bond | range over 15 models |
|---|---|
| AlphaFold 3 | 1.41–1.45 Å |
| Boltz-2 | 1.21–1.60 Å |

The CCD reference is 1.41 Å. Global geometry (pucker, rise, pairing) is unaffected, but no claim
should rest on the methyl group's own position in a Boltz-2 model.

## What to do with this

- **`duplex_capture_m5_ON_sxtA4`, `ss_capture_m5_ON`, `ss_capture_L5_ON`** — fine as a first
  look. Treat the single strands as a conformational spread, not a structure: pLDDT 66–79 on a
  free 25-mer means the model has no confident fold, which is the honest answer for a single
  strand, as in the AF3 study.
- **`duplex_capture_L5_ON_sxtA4`** — use the Boltz-1 models (above). To cross-check with a third
  predictor, re-run with local open-source AlphaFold 3, for which the job
  file is already written
  ([`../af3_partial_mod_25mer_jobs/duplex_capture_L5_ON_sxtA4.json`](../af3_partial_mod_25mer_jobs/duplex_capture_L5_ON_sxtA4.json)).
  That needs an NVIDIA GPU and the model parameters from DeepMind, so it means a cluster or
  cloud machine, not a laptop. Do not patch the Boltz-2 models: a stretched bridge cannot be
  fixed by picking a better model out of the five.

## Reproducing

```bash
conda create -n boltz2 python=3.12 && conda activate boltz2 && pip install boltz-community
python3 make_yaml.py                                    # writes the six YAMLs
./run.sh requested/ss_capture_m5_ON.yaml <out> 1 5       # one system, one seed, 5 samples
./run_all.sh [out]                                      # everything else, seeds 1-3 (-> ./boltz_out)
./run_all_boltz1.sh [out]                               # the Boltz-1 control (-> ./boltz1_out)
```

Conda environment and accelerator are set in `../boltz2_all_systems/env.sh` (`BOLTZ_ENV=`,
`ACCELERATOR=`); only Apple silicon (`mps`) has been run.

`boltz-community` rather than upstream `boltz`: it adds `--accelerator mps` and fixes a precision
bug that makes upstream CPU/Mac runs produce distorted structures. First run downloads ~6.2 GB
into `~/.boltz`. Nucleic-acid-only inputs need no MSA and make no network calls at prediction
time.

Validation, run on every model above:

```bash
python3 analysis/compare.py structures/<system> [--af3 '<glob of AF3 cifs>']
conda run -n boltz2 python analysis/check_chem.py structures/<system>
python3 ../af3_partial_mod_25mer_jobs/analysis/check_junction.py structures/<system>/<model>.cif
```

`compare.py` reuses the AF3 capture-probe analysis code (`../af3_capture_probe_jobs/analysis`)
so the numbers are directly comparable; `check_chem.py` measures every modified residue against
the CCD reference conformer from Boltz's own component cache, taking expected bond lengths from
that component rather than from a hand-written table.

One YAML per system is deliberate: Boltz groups entities by (type, sequence) and reads
`modifications` from the first match, so two chains with the same bases but different
modifications in one file are silently merged (upstream PR #728, open).
