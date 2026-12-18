# Size and relative position of every 12-mer and 25-mer system — Boltz-2

17 systems × 3 seeds × 5 diffusion samples = **255 Boltz-2 models**, every one measured the same
way and drawn to scale. The question was how big each fold is and where the pieces sit relative
to each other, for the DNA, 2′-OMe and partly modified (LNA, 2′-OMe on the last five bases)
oligonucleotides, free and hybridised.

![Fig. 1](figures/fig_structures.png)

![Fig. 2](figures/fig_distributions.png)

## Headline

1. **A 2′-OMe strand shortens a duplex by about a tenth; modifying only the last five bases does
   not change it at all.** 25-mer duplex, DNA → 2′-OMe: Dmax 84.4 → 76.2 Å, standing height
   83 → 76 Å, base-pair stack 79.5 → 69.2 Å. With the last five bases as LNA or 2′-OMe the duplex
   is the DNA duplex again: Dmax 84.5 / 85.0 Å, stack 79.5 / 79.3 Å, tip within 1 Å, C1′ RMSD to
   the DNA duplex 1.8 / 1.0 Å (against 6.8 Å for the fully 2′-OMe one).
2. **The 12-mer duplexes stack shorter but do not stand shorter.** The base-pair stack goes from
   38.4 Å (DNA) to 32.0–33.5 Å (any 2′-OMe strand), yet Dmax (41–42 Å) and standing height
   (40–41 Å) are the same for all four, because in an A-form stack the terminal phosphate oxygens
   overhang the ends. Quote the stack length if the point is helical rise, the envelope if the
   point is how much room the duplex takes up on the surface.
3. **Free strands are compact, not extended.** A 25-mer probe is 45–48 Å across and 30–43 Å
   tall, against 151 Å if stretched out, with its two ends 8–11 Å apart; a free 12-mer is
   29–36 Å across. These are the numbers to expect for a probe collapsed on itself, and they are
   the least reliable numbers here (see *Caveats*).
4. **Boltz-2 and AlphaFold 3 agree on the duplexes and not on the free strands.** Across the six
   duplexes that exist in both, Dmax, standing height and stack length agree to within 2.9 Å.
   For the free strands, standing height differs by up to 13.6 Å (sxtA4: 55 against 41 Å) and
   even the order of the chemistries flips (Capture ON 43 vs mON 30 Å in Boltz-2, 33 vs 35 Å in
   AF3).

## The numbers

Median (min–max) over the 15 models of each system, in Å. *Standing height* is the extent along
the helix axis (duplexes) or from the 5′ phosphorus to the centroid (free strands), with the
molecule resting on the surface; *stack* is the C1′ extent along the helix axis; *5′→3′* is the
C1′–C1′ distance between the two ends of the probe strand. Raw values:
[`data_export/sizes.csv`](data_export/sizes.csv).

| system | Dmax | Rg | standing height | base-pair stack (C1′) | 5′→3′ distance | pLDDT |
|---|---|---|---|---|---|---|
| **25-mer duplexes** | | | | | | |
| Capture ON : sxtA4 | 84.4 (83.7–85.4) | 24.8 (24.6–25.0) | 83.2 (82.1–83.8) | 79.5 (78.7–80.1) | 79.3 (78.7–80.2) | 98 |
| Capture mON : sxtA4 | 76.2 (75.3–77.4) | 21.4 (21.1–21.6) | 75.7 (74.5–77.1) | 69.2 (67.8–70.4) | 65.7 (64.1–66.9) | 89 |
| Capture L5-ON : sxtA4 † | 84.5 (82.9–85.2) | 24.9 (24.5–25.2) | 82.5 (81.4–83.6) | 79.5 (77.8–80.4) | 78.9 (77.6–80.1) | 87 |
| Capture m5-ON : sxtA4 | 85.0 (82.8–87.1) | 24.8 (24.4–25.1) | 83.5 (81.2–85.6) | 79.3 (77.2–80.6) | 79.5 (77.6–80.4) | 91 |
| **25-mer free strands** | | | | | | |
| Capture ON | 47.8 (45.9–50.2) | 14.2 (13.9–14.5) | 42.9 (39.4–45.9) | — | 8.2 (7.4–9.4) | 89 |
| Capture mON | 45.1 (43.6–49.7) | 13.4 (13.2–13.7) | 30.3 (28.6–32.9) | — | 10.7 (10.6–10.8) | 75 |
| Capture L5-ON | 45.6 (42.8–50.3) | 13.6 (13.4–14.1) | 36.9 (34.8–40.9) | — | 10.5 (10.4–10.6) | 79 |
| Capture m5-ON | 45.1 (44.2–46.4) | 13.5 (13.1–13.8) | 34.5 (32.0–37.5) | — | 10.6 (10.4–10.7) | 67 |
| sxtA4 | 55.2 (37.2–58.6) | 17.1 (11.7–17.5) | 55.1 (34.5–58.1) | — | 30.2 (26.5–35.2) | 60 |
| **12-mer duplexes** | | | | | | |
| ON1 : ON2 | 41.6 (40.5–43.0) | 13.2 (13.1–13.4) | 39.9 (39.2–40.5) | 38.4 (37.7–39.1) | 34.4 (33.0–36.0) | 95 |
| mON1 : ON2 | 41.2 (40.4–41.7) | 12.5 (12.4–12.6) | 40.7 (39.7–41.1) | 33.5 (32.7–34.1) | 27.8 (27.1–28.5) | 95 |
| ON1 : mON2 | 41.6 (40.8–42.1) | 12.4 (12.3–12.6) | 41.1 (40.2–41.5) | 32.1 (30.9–33.1) | 26.3 (25.1–26.9) | 93 |
| mON1 : mON2 | 41.7 (41.0–42.5) | 12.4 (12.3–12.6) | 41.5 (40.9–42.3) | 32.0 (31.0–33.0) | 27.2 (25.8–28.1) | 90 |
| **12-mer free strands** | | | | | | |
| ON1 | 36.4 (33.7–37.6) | 13.1 (12.6–13.3) | 32.9 (29.4–34.3) | — | 33.2 (29.3–34.8) | 80 |
| ON2 | 34.5 (30.3–36.9) | 12.6 (11.9–12.9) | 30.0 (26.2–33.5) | — | 32.2 (26.1–34.6) | 88 |
| mON1 | 29.9 (28.4–31.1) | 9.7 (9.5–9.9) | 27.4 (26.3–29.8) | — | 16.7 (15.6–17.5) | 78 |
| mON2 | 29.3 (27.2–31.9) | 10.3 (9.7–11.0) | 26.5 (24.1–28.8) | — | 16.5 (13.8–19.5) | 52 |

† Boltz-2 stretches the LNA bridge in these models; size is unaffected, tail geometry is not
(*Caveats*).

## Relative positions

**Overlays** (Fig. 1b, c): the best model of each duplex, each standing on its own helix axis
and spun about it so the first four base pairs (the electrode end) coincide.

| | tip height vs DNA duplex | C1′ RMSD to DNA duplex |
|---|---|---|
| mON : sxtA4 | −7 Å | 6.8 Å |
| L5-ON : sxtA4 | 0 Å | 1.8 Å |
| m5-ON : sxtA4 | +1 Å | 1.0 Å |
| mON1 : ON2 | +1 Å | 3.8 Å |
| ON1 : mON2 | +1 Å | 4.6 Å |
| mON1 : mON2 | +1 Å | 4.8 Å |

The fully 2′-OMe 25-mer departs from the DNA duplex progressively along its length: the stack is
shorter *and* the helix is less wound, so the two are in register at the electrode and out of
phase at the free end. Measured on the 15 models of each system
([`data_export/helix_25mer.csv`](data_export/helix_25mer.csv)):

| | twist per step | helical rise | bp per turn | total twist over 24 steps |
|---|---|---|---|---|
| Capture ON : sxtA4 | 34.7° | 3.28 Å | 10.4 | 833° |
| Capture mON : sxtA4 | 30.8° | 2.78 Å | 11.7 | 739° (**−94°**, a quarter turn) |
| Capture L5-ON : sxtA4 | 33.7° | 3.29 Å | 10.7 | 810° (−23°) |
| Capture m5-ON : sxtA4 | 33.5° | 3.27 Å | 10.7 | 805° (−28°) |

The L5 and m5 duplexes stay on top of the DNA duplex all the way up: the five modified bases
unwind the free end by only 23–28°, and the rise is the B-form 3.3 Å.

**Where the modified tail sits** (Fig. 2g; distance between the centroid of nucleotides 1–20
and of 21–25 of the probe):

| | probe alone | in duplex with sxtA4 |
|---|---|---|
| Capture ON | 21.6 Å | 41.4 Å |
| Capture mON | 17.2 Å | 35.0 Å |
| Capture L5-ON | 17.1 Å | 41.4 Å |
| Capture m5-ON | 17.2 Å | 41.3 Å |

In the duplex the tail sits where an ideal helix puts it (12.5 base-pair steps from the centroid
of the body: 42.5 Å for B-form at 3.4 Å per step, 35 Å for A-form at 2.8). Of the partially
modified probes, both L5 and m5 are B-form-like; none is A-form-like.

## Boltz-2 against AlphaFold 3

Same code, applied to the AF3 models already in this repository (`af3_duplex_jobs`,
`af3_capture_probe_jobs`; [`data_export/sizes_af3.csv`](data_export/sizes_af3.csv)). Median over
models, AF3 / Boltz-2, in Å.

| system | AF3 models | Dmax | Rg | standing height | stack | 5′→3′ distance |
|---|---|---|---|---|---|---|
| ON1 : ON2 | 25 | 44.4 / 41.6 | 13.4 / 13.2 | 39.9 / 39.9 | 37.2 / 38.4 | 36.0 / 34.4 |
| mON1 : ON2 | 25 | 42.1 / 41.2 | 12.7 / 12.5 | 41.3 / 40.7 | 33.9 / 33.5 | 29.6 / 27.8 |
| ON1 : mON2 | 25 | 43.3 / 41.6 | 12.9 / 12.4 | 42.7 / 41.1 | 35.0 / 32.1 | 30.1 / 26.3 |
| mON1 : mON2 | 25 | 42.2 / 41.7 | 12.7 / 12.4 | 42.0 / 41.5 | 32.9 / 32.0 | 28.3 / 27.2 |
| Capture ON : sxtA4 | 15 | 84.2 / 84.4 | 24.7 / 24.8 | 83.5 / 83.2 | 79.1 / 79.5 | 79.5 / 79.3 |
| Capture mON : sxtA4 | 15 | 75.2 / 76.2 | 21.3 / 21.4 | 74.6 / 75.7 | 68.4 / 69.2 | 64.3 / 65.7 |
| Capture ON | 15 | 41.3 / 47.8 | 12.5 / 14.2 | 33.3 / 42.9 | — | 9.3 / 8.2 |
| Capture mON | 15 | 46.0 / 45.1 | 13.6 / 13.4 | 35.4 / 30.3 | — | 12.2 / 10.7 |
| sxtA4 | 15 | 44.1 / 55.2 | 12.2 / 17.1 | 41.4 / 55.1 | — | 37.5 / 30.2 |

- **Duplexes: agreement.** Both predict the same shortening for 2′-OMe (25-mer stack −10.3 Å in
  Boltz-2, −10.7 Å in AF3; 12-mer −4.9 to −6.4 Å and −2.2 to −4.3 Å), and the same
  Dmax-and-height sameness for the four 12-mers. The largest difference in any of Dmax, height
  and stack is 2.9 Å (ON1 : mON2 stack). The 12-mer Dmax is 0.5–2.8 Å larger in AF3.
- **Free strands: disagreement.** AF3 folds Capture ON into a more compact object than Boltz-2
  does (Dmax 41 vs 48 Å) and curls its tail back onto the body (centroid offset 6 Å against
  22 Å); for sxtA4 Boltz-2 mostly predicts an extended 55-Å helical fold where AF3 predicts a
  44-Å one. Two of Boltz-2's 15 sxtA4 models are compact (Dmax 37–39 Å) and the rest extended
  (54–59 Å), so the median sits on the extended mode.
- pLDDT is not compared: the two models are not calibrated the same way (for the 12-mer
  duplexes AF3 gives DNA : DNA 82.6 and the 2′-OMe ones 97–98; Boltz-2 gives 95 and 90–95).

## The helical numbers of the 12-mer manuscript text, with a second predictor

The rise, hollow-core radius and sugar-pucker values quoted for the 12-bp duplexes come from the
AF3 models; [`analysis/helix12.py`](analysis/helix12.py) recomputes them with the same code
(`af3_duplex_jobs/analysis/duplexutil.py`) on the AF3 models, which reproduces the quoted values
exactly, and on the 15 Boltz-2 models of each duplex
([`data_export/helix_12mer.csv`](data_export/helix_12mer.csv)). AF3 / Boltz-2:

| duplex | helical rise (Å) | twist (°/step) | hollow core (Å) | DNA-strand sugars in North (%) |
|---|---|---|---|---|
| ON1 : ON2 | 3.32 / 3.29 | 34.5 / 34.5 | 1.1 / 0.4 | 0 / 8–9 |
| mON1 : ON2 | 2.86 / 2.81 | 30.8 / 31.3 | 3.7 / 2.3 | 92 / 74 |
| ON1 : mON2 | 2.93 / 2.82 | 30.6 / 31.2 | 3.7 / 4.0 | 92 / 100 |
| mON1 : mON2 | 2.73 / 2.70 | 30.6 / 29.9 | 4.3 / 4.1 | — |

Both predictors give the same B-to-A transition from one 2′-OMe strand: rise 3.3 → 2.7–2.9 Å, twist
34.5 → 30–31°, the unmodified DNA strand pulled into C3′-endo. They differ in detail: the
hollow-core radius is sensitive to the model (mON1 : ON2 gives 2.3 Å in Boltz-2, 3.7 Å in AF3),
and the share of DNA sugars that flip North is 74–100 % in Boltz-2 against 92 % in AF3. That the
two agree is a check that the A-form result is not an AF3 quirk; it is not independent evidence
that solution is A-form, since both are trained on the same structural database and neither has
an energy function.

## Caveats

- **Free strands are not structures.** Median pLDDT is 52–89 per system (mON2: 52, sxtA4: 60,
  m5-ON: 67) and Boltz-2 and AF3 disagree by up to 14 Å on how tall they are. What both agree
  on is that a free 25-mer is not stretched out. Do not infer a chemistry-dependent size
  difference between free probes from these models.
- **The 15 models are not an ensemble.** They are 15 draws of one sampler from one input, so
  their spread measures the sampler's noise, not conformational flexibility or a Boltzmann
  distribution. Use them for "how reproducible is this prediction", not "how flexible is this
  strand".
- **The L5-ON : sxtA4 duplex is chemically wrong in Boltz-2.** The LNA O2′–C6′ bridge is
  stretched to as much as 3.16 Å (CCD 1.42 Å) in some models. Boltz's own structure check agrees:
  `structure_checks_passed` is false in the confidence file of 14 of these 15 models and of none
  of the other 240. The overall size is not affected: the 15 Boltz-1 models of the same duplex,
  whose bridge is intact, give Dmax 84.7 Å, standing height 83.7 Å, stack 79.1 Å and tail offset
  40.3 Å, against 84.5 / 82.5 / 79.5 / 41.4 Å here. But anything about the pucker or position of
  the five LNA residues is not usable from the Boltz-2 models; use the Boltz-1 ones
  ([`../boltz2_partial_mod_25mer/structures_boltz1/`](../boltz2_partial_mod_25mer/structures_boltz1), bridge
  1.45–1.56 Å; [report](../boltz2_partial_mod_25mer/REPORT.md)). Boltz-2's O2′–CH₃ bond is also loose in every 2′-OMe model (1.21–1.60 Å against
  1.41 Å), so no claim should rest on the position of a methyl group.
- **"Standing" is a convention, not a simulation.** The surface is a plane; the 5′-thiol-C6
  linker, gold, MCH backfill, ions, hydration and the electric field are not modelled. Each
  structure is rotated so the helix axis (duplex) or the 5′-phosphorus-to-centroid vector (free
  strand) is vertical and the lowest atom rests on y = 0; height is then the extent along that
  axis. A real probe tilts and is held by a ~1 nm linker that adds to its height. sxtA4 has no
  thiol, so it is drawn on its own long axis.
- **Two things that look like size but are not.** The all-atom envelope (Dmax, standing height)
  includes the terminal phosphate oxygens and the bases; the stack length (C1′ atoms only)
  tracks the helical rise. They differ most for A-form ends (point 2 of the headline).
- **T → U in every 2′-OMe strand**, so the 5-methyl of thymine is absent from the models.

## Method

- Boltz-2 2.15.3 (`boltz-community`, which adds Apple-silicon support), conda env `boltz2`,
  `--accelerator mps --use_potentials --diffusion_samples 5`, seeds 1, 2, 3; no MSA. All 17 systems
  take about 14 minutes per seed on an M3 Pro, 40 minutes in total.
- Inputs: [`yaml/`](yaml) (written by [`make_yaml.py`](make_yaml.py)). 2′-OMe is a per-residue CCD
  modification (`A2M`, `OMC`, `OMG`, `OMU`) on an `rna` entity, as the AlphaFold Server
  does it; the partially modified probes are one `dna` entity with `LCA LCG TLN` (LNA) or
  `A2M OMC OMG OMU` (2′-OMe) at positions 21–25. All of these are in Boltz's component cache.
  Boltz-2 does not check polymer type per residue, which is what makes a chimeric chain possible.
- Calibration before believing anything new:
  [`../boltz2_partial_mod_25mer/REPORT.md`](../boltz2_partial_mod_25mer/REPORT.md). Boltz-2 reproduces the AF3
  DNA and 2′-OMe 25-mer duplexes (25/25 Watson–Crick pairs, helical rise 3.26–3.31 vs 2.78–2.81 Å,
  C1′ RMSD 0.7–1.9 Å to AF3).
- Metrics: [`analysis/sizes.py`](analysis/sizes.py) (docstring defines every column);
  AF3 on the same code: [`analysis/af3_sizes.py`](analysis/af3_sizes.py). Frames and overlays:
  [`analysis/orient.py`](analysis/orient.py); helical twist of the 25-mers:
  [`analysis/helix25.py`](analysis/helix25.py), of the 12-mers: [`analysis/helix12.py`](analysis/helix12.py); renders: [`pymol/render.py`](pymol/render.py);
  figures: [`analysis/fig_structures.py`](analysis/fig_structures.py),
  [`analysis/fig_distributions.py`](analysis/fig_distributions.py).
- Images are rendered orthographically by PyMOL at 18 px/Å with a fixed camera per row, and
  placed by matplotlib using marker spheres rendered at known positions
  ([`analysis/cameras.py`](analysis/cameras.py)), so lengths in Fig. 1 can be read off the 20-Å
  bar.
