# DNA vs. fully 2′-O-methyl ("XNA") AF3 folds of the 50-nt saxitoxin aptamer

Sequence (DNA numbering, 50 nt):

```
GGCGGGTTTTGAGGGTCGCATCCCGTGGAAACAGGTTCATTGTTCCCGCC
```

## What the four jobs actually are

| Label | AF3 job | Chemistry submitted | Seed | Models |
|---|---|---|---|---|
| `DNA` | `aptamer_DNA_unmodified` | `dnaSequence`, no modifications | 1302094788 | 5 |
| `XNA_2OMe_seed1` | `aptamer_2OMe_fully_modified` | `rnaSequence` + 50 CCD modifications | 1 | 5 |
| `XNA_2OMe_seed2` | same | same | 2 | 5 |
| `XNA_2OMe_seed3` | same | same | 3 | 5 |

The three "XNA" structures are **the same job re-run under three different seeds**, not three
different chemistries. The XNA here is **fully 2′-O-methyl RNA** (`CCD_OMG`/`OMC`/`OMU`/`A2M`
at all 50 positions) — a 2′-sugar modification on an ordinary phosphodiester backbone.

---

## 1. Are they really 2′-OMe backbones? — Yes, and the chemistry is right

Checked at four levels, all on the top-ranked model of each job:

**Composition.** Every residue is a modified component; no unmodified A/C/G/U leaked through.

| | DNA | each 2′-OMe model |
|---|---|---|
| residue names | `DG`×17 `DC`×13 `DT`×13 `DA`×7 | `OMG`×17 `OMC`×13 `OMU`×13 `A2M`×7 |
| residues carrying a 2′-oxygen | 0 / 50 | **50 / 50** |
| residues carrying the 2′-O-methyl carbon | 0 / 50 | **50 / 50** (`CM2`, or `CM'` on `A2M`) |
| `_chem_comp.type` | DNA LINKING | RNA LINKING, all four 2′-O-methylated |

**Bond geometry.** Mean over 150 modified residues:

- C2′–O2′ = **1.417 ± 0.010 Å** (ideal ≈ 1.41)
- O2′–CH₃ = **1.419 ± 0.011 Å** (ideal ≈ 1.42)

**Stereochemistry.** 46–49 of 50 residues per model have the correct *ribo* configuration at C2′
(see caveat below).

**Conformational consequence — the strongest evidence.** A real 2′-substituent locks the sugar
into C3′-endo via the gauche effect. AF3 reproduced this without being told to:

| | median pseudorotation P | % North (C3′-endo) | helical rise/bp |
|---|---|---|---|
| DNA | **146°** (C2′-endo, B-form) | 0 % | **3.33–3.60 Å** (B-form ≈ 3.4) |
| 2′-OMe ×3 | **11–13°** (C3′-endo, A-form) | 92–96 % | **2.34–2.88 Å** (A-form ≈ 2.6) |

So AF3 didn't just rename the residues — it built genuine B-form deoxyribose and genuine A-form
2′-O-methyl-ribose. See `figures/fig5_pucker_and_rise.png`.

### Helical parameters in full — twist is *not* what differs

Averaged over all base-pair steps in the three conserved stems:

| | DNA | 2′-OMe s1 | 2′-OMe s2 | 2′-OMe s3 |
|---|---|---|---|---|
| twist about the helix axis (°) | 32.4 | 32.0 | 33.2 | 33.1 |
| **helical rise** — along the screw axis (Å) | **3.48** | **2.79** | **2.77** | **2.70** |
| step rise — along the base-pair normal (Å) | 3.58 | 3.37 | 3.43 | 3.31 |
| bend (roll + tilt) per step (°) | 3.0 | 5.4 | 6.4 | 5.8 |

Two things worth noting:

- **Twist is essentially identical** (+0.4° on average). It is not a useful discriminator here —
  these are 3–6 bp stems in low-confidence models, and the DNA's 32.4° is already lower than
  canonical B-form (36°). Pucker and helical rise are what separate the two.
- **"Helical rise" and "step rise" are different quantities** and only coincide in B-form. In
  A-form the large roll (see the bend row) displaces base pairs off the helix axis, so the
  translation *along the axis* (2.7–2.8 Å) is much shorter than the translation *along the base-pair
  normal* (3.3–3.4 Å). That gap — 0.1 Å for the DNA, 0.6 Å for the 2′-OMe models — is itself an
  A-form signature. The A/B reference values of 2.6 / 3.4 Å refer to **helical** rise.

### Caveat: a few inverted C2′ stereocentres

1–4 residues per model have the 2′-O on the wrong face of the sugar (verified by superimposing each
sugar onto a reference sugar with a proper rotation and measuring where O2′ lands — 2.0–3.1 Å off,
vs. a 0.07 Å median for correct residues):

| model | inverted residues |
|---|---|
| seed1 | 27, 28, 38, 39 |
| seed2 | 38 |
| seed3 | 20, 38, 39 |

All of them sit in the lowest-confidence part of the chain (pLDDT 40–45), and residue 38 is
inverted in all three. Minor, but worth stripping those residues if you use these coordinates for
force-field work — most MD setup tools will either fail or silently "fix" them.

---

## 2. Did the 2′-OMe backbone change the fold?

**Secondary structure: essentially unchanged. Tertiary arrangement: substantially different.**

### Secondary structure is conserved

Geometric base-pair detection (≥2 H-bonds < 3.4 Å, base planes within 50°) finds the same three
helices in the DNA model *and* in all three 2′-OMe models:

| Stem | Pairs | In DNA | In all 3 XNA |
|---|---|---|---|
| I | 1–6 / 45–50 (G1:C50 … G6:C45) | ✓ | ✓ |
| II | 13–15 / 22–24 (G13:C24, G14:C23, G15:C22) | ✓ | ✓ |
| III | 31–33 / 41–43 (A31:U43, C32:G42, A33:U41) | ✓ | ✓ |

12 base pairs are shared between the DNA model and all three 2′-OMe models. Both chemistries fold
into the same three-way junction. Superimposed **one stem at a time**, the helices agree closely:

| Stem | XNA vs DNA RMSD |
|---|---|
| I (12 nt) | 2.3–2.5 Å |
| II (6 nt) | 1.3 Å |
| III (6 nt) | 1.4 Å |

### Tertiary arrangement differs

Superimposed globally (450 backbone+sugar atoms, PyMOL `pair_fit`):

| | RMSD to DNA |
|---|---|
| XNA seed1 | 10.28 Å |
| XNA seed2 | 11.19 Å |
| XNA seed3 | 9.91 Å |

That number only means something against the sampling noise, so here are the controls over all 20
models:

| Comparison | n pairs | mean RMSD | range |
|---|---|---|---|
| DNA vs DNA | 10 | 3.91 Å | 2.07–6.25 |
| XNA vs XNA | 105 | 5.41 Å | 1.76–10.56 |
| **DNA vs XNA** | 75 | **10.72 Å** | 7.96–15.28 |

Between-chemistry distance is ~2× the within-chemistry spread and the ranges barely overlap. The
same conclusion from an outlier-rejecting core superposition on C1′ atoms (4 Å cutoff):

|  | matched core |
|---|---|
| XNA vs XNA | **31–44 of 50 residues** at < 2 Å |
| DNA vs XNA | **only 18–19 of 50** |

The difference is in **how the three helical arms are packed**, not in which helices form:

| Inter-stem axis angle | DNA | XNA s1 | XNA s2 | XNA s3 |
|---|---|---|---|---|
| I vs II | 48° | 25° | 27° | 16° |
| I vs III | 50° | 65° | 67° | 54° |
| **II vs III** | **9°** | **51°** | **70°** | **48°** |

In the DNA model stems II and III are nearly **coaxially stacked** (9°); in all three 2′-OMe models
they splay apart (48–70°). The 2′-OMe models are also more compact (Rg 17.8–18.2 Å vs 20.7 Å).

---

## 3. Important caveat — read before using any of this

**Neither prediction is confident.** Mean pLDDT is ≈ 55 for *all four* structures, and large
stretches sit below 50. The junction region — exactly the part that differs — is the least
confident part of every model.

**The reported pTM values are not comparable between the two jobs.** AF3 tokenises standard
nucleotides one token per residue but non-standard (modified) residues **one token per atom**. So:

| | tokens | d₀ | pTM as reported | pTM recomputed at residue level |
|---|---|---|---|---|
| DNA | 50 | 2.26 Å | 0.26 | **0.14** |
| 2′-OMe ×3 | 1116 | 11.0 Å | 0.81–0.82 | **0.24** |

pTM's d₀ = 1.24(N−15)^⅓ − 1.8 grows steeply with token count, so the same physical error scores far
higher for the 2′-OMe job. Put on the same footing, both are poor — **the apparent "0.26 vs 0.82,
so the XNA folds better" signal is essentially a tokenisation artifact.** (The recomputation
reproduces AF3's own number for the 1116-token job, 0.80 vs 0.82, and runs low for the 50-token job,
0.14 vs 0.26, because AF3 integrates over the PAE distribution rather than its expected value — but
both columns use identical methodology, so the comparison holds.)

**Sampling is unbalanced.** 3 seeds × 5 models for the 2′-OMe job, but only 1 seed × 5 models for
the DNA. The DNA ensemble is under-sampled relative to the XNA one.

**Bottom line.** The local chemistry result (§1) is solid and worth reporting — AF3 clearly has
correct 2′-OMe priors and produces proper A-form geometry. The tertiary result (§2) is a real,
reproducible difference *between the models*, but given pLDDT ≈ 55 in the junction it is weak
evidence about the real molecules. Treat "2′-OMe changes the inter-helical packing" as a hypothesis
these models suggest, not as something they establish. If you want to push on it, running the DNA
job under ≥3 seeds would at least make the two ensembles comparable.

---

## Files

```
af3_DNA_server.json, af3_2OMe_server.json   the two AlphaFold Server job files
fold_*.zip             raw AlphaFold Server output (../unpack_raw.sh recreates the unz_* folders)
structures/            all 20 models, renamed by chemistry/seed/model
                       aligned_*.pdb  = superimposed onto the DNA model
pymol/align_xna_to_dna.pml   alignment + session      -> pymol/aligned_all.pse
pymol/make_figures.pml       renders figures 1-4
analysis/cifutil.py          CIF parser, torsions, pseudorotation
analysis/kabsch.py           proper-rotation superposition
analysis/check_chemistry.py  composition, bond lengths, pucker, chi
analysis/chirality_final.py  C2' stereochemistry by superposition
analysis/rmsd_matrix.py      all-vs-all RMSD + controls + common core
analysis/basepairs.py        geometric base-pair detection & comparison
analysis/helices.py          helical twist/rise, per-stem RMSD, inter-stem angles
analysis/ptm_fix.py          residue-level pTM recomputation
analysis/plot_chemistry.py   figure 5 (pucker + helical rise)
analysis/plot_fold.py        figure 6 (backbone overlay + inter-stem angles)
analysis/export_data.py      writes data_export/*.csv -- the numbers behind figures 5 and 6
data_export/                 CSV tables + README.md describing every column
figures/                     fig1 overlay, fig2a/b stems, fig3/4 chemistry (PyMOL)
                             fig5 pucker/rise, fig6 fold comparison (matplotlib)
```

Run anything in `analysis/` with PyMOL's bundled Python (it has numpy):
`/Applications/PyMOL.app/Contents/bin/python <script>.py`, except `plot_chemistry.py`
which needs matplotlib and runs under system `python3`.

### Note on PyMOL rendering

The installed PyMOL (`/Applications/PyMOL.app`) is an **unlicensed Schrodinger Incentive build** —
it stamps `No License File - For Evaluation Only` across every rendered image, with `draw` as well
as `ray`. So figures 1-4 carry that watermark and are fine for looking at but not for publication.
Figures 5 and 6 are matplotlib and are clean. To get publication-quality structure renders, either
install a licence file or use open-source PyMOL (`conda install -c conda-forge pymol-open-source`),
then swap the `draw W, H, antialias=2` calls in `pymol/make_figures.pml` back to `ray W, H`.

### Note on the alignment method

`align` and `super` do **not** work here: they align by sequence/residue identity, and the two
molecules use disjoint chemical components (`DA/DC/DG/DT` vs `A2M/OMC/OMG/OMU`), so PyMOL sees no
correspondence. Since the correspondence is known and exact (1:1, residues 1–50), the script uses
`pair_fit` on the nine atoms present in **both** chemistries — `P, O5', C5', C4', O4', C3', O3',
C1', C2'` — each of which occurs exactly once per residue, so PyMOL pairs them in residue order.
