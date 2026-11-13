# ON1:ON2 duplex — four backbone combinations, AF3

```
ON1  5'-G T T T C C A C G G G A-3'
        | | | | | | | | | | | |     12/12 Watson-Crick
ON2  3'-C A A A G G T G C C C T-5'
```

4 scenarios × 5 seeds × 5 models = **100 structures**.

**Strand names.** ON1 and ON2 are the DNA oligos; mON1 and mON2 are the same sequences as fully
2′-O-methyl RNA. The four duplexes below, in order, are **ON1 : ON2** (DNA : DNA),
**mON1 : ON2** (2′-OMe : DNA), **ON1 : mON2** (DNA : 2′-OMe) and **mON1 : mON2**
(2′-OMe : 2′-OMe); the first-named chemistry is always ON1's. The figures label them this way.

---

## Headline

**One 2′-O-methyl strand converts the entire duplex from B-form to A-form.** The transition is
switch-like, not additive: the two hybrids are structurally indistinguishable from the
fully-modified duplex (0.78–1.06 Å apart) and both sit ~4.7 Å from the B-form DNA:DNA duplex.
The *unmodified DNA strand* in a hybrid is dragged into C3′-endo along with its partner.

---

## 1. The runs worked

| | mean pLDDT | within-scenario RMSD | 12/12 bp formed | 2′-OMe residues | inverted C2′ |
|---|---|---|---|---|---|
| DNA : DNA | 82.6 | 0.73 Å | 100 % of models | — | — |
| 2′-OMe : DNA | 98.4 | 0.29 Å | 100 % | 300/300 | **0** |
| DNA : 2′-OMe | 98.1 | 0.32 Å | 100 % | 300/300 | **0** |
| 2′-OMe : 2′-OMe | 97.2 | 0.39 Å | 100 % | 600/600 | **0** |

Bond geometry across all 1200 modified residues: C2′–O2′ = 1.426–1.439 Å, O2′–CH₃ = 1.422–1.426 Å.

This is a completely different confidence regime from the 50-mer aptamer (pLDDT ≈ 55, inverted
stereocentres in every model). These duplexes are converged and clean.

⚠️ **Do not quote the pTM/ipTM numbers.** They read 0.13 for DNA:DNA and 0.96–0.97 for the
2′-OMe jobs, which looks like a dramatic quality difference. It is not:

- Modified residues are tokenised **per atom**, so the 2′-OMe jobs have 280–537 tokens against 24
  for DNA:DNA, and pTM's d₀ = 1.24(N−15)^⅓ − 1.8 grows steeply with token count.
- Worse, at N = 24 tokens **d₀ = 0.78 Å**, so pTM is asking whether every atom is within
  sub-Ångström of truth. It is uninformative for a system this small regardless of chemistry.

Recomputed on a common residue-level footing the values are 0.08 / 0.35 / 0.34 / 0.27 — all low,
all meaningless here. **Use pLDDT and the ensemble RMSD instead.**

---

## 2. Sugar pucker — the mechanism

Median pseudorotation phase angle P, pooled over 25 models (300 residues per strand):

| duplex | ON1 | | ON2 | |
|---|---|---|---|---|
| | chemistry | P | chemistry | P |
| DNA : DNA | DNA | **150°** | DNA | **150°** |
| 2′-OMe : DNA | 2′-OMe | 16° | **DNA** | **21°** |
| DNA : 2′-OMe | **DNA** | **21°** | 2′-OMe | 15° |
| 2′-OMe : 2′-OMe | 2′-OMe | 14° | 2′-OMe | 14° |

Reference: C3′-endo (A-form) P ≈ 18°, C2′-endo (B-form) P ≈ 162°.

In an all-DNA duplex both strands are C2′-endo. Add one 2′-OMe strand and **the DNA strand
flips to 21°** — essentially full C3′-endo — rather than staying B-form or sitting midway.

---

## 3. Helix geometry — the consequence

| duplex | twist | **helical rise** | step rise | bend | bp/turn | **hollow core** |
|---|---|---|---|---|---|---|
| DNA : DNA | 34.5° | **3.32 Å** | 3.42 Å | 2.4° | 10.4 | **1.08 ± 0.22 Å** |
| 2′-OMe : DNA | 30.8° | **2.86 Å** | 3.41 Å | 5.2° | 11.7 | **3.71 ± 0.12 Å** |
| DNA : 2′-OMe | 30.6° | **2.93 Å** | 3.43 Å | 4.6° | 11.8 | **3.73 ± 0.14 Å** |
| 2′-OMe : 2′-OMe | 30.6° | **2.73 Å** | 3.43 Å | 6.0° | 11.8 | **4.28 ± 0.22 Å** |

A-form ≈ 32° / 2.6 Å, B-form ≈ 36° / 3.4 Å.

Note again that **step rise does not discriminate** (3.41–3.43 Å everywhere) while helical rise
does. In A-form the large roll displaces base pairs off the axis, so the translation *along the
axis* shrinks even though the translation *along the base-pair normal* does not.

The **hollow core** — minimum distance from any base ring atom to the helix axis — is the
cleanest single discriminator, and needs no convention: 1.1 Å (solid, B-form) vs 3.7–4.3 Å
(hollow, A-form). See `figures/fig1_duplex_allatom.png`, bottom row.

### Sequence-dependent detail worth keeping

Per-step helical rise dips to ~2.0–2.5 Å at the **CpA and CpG steps**, and those are exactly the
steps with the largest roll (8.5–10.5° vs 2–6° elsewhere). High roll at pyrimidine–purine steps is
textbook A-form behaviour, so this is physically sensible rather than numerical noise. The
conclusion survives every averaging scheme (mean 2.73–2.93, median 2.72–3.00, excluding termini
2.67–2.86, excluding high-bend steps 2.81–3.06 — versus 3.32 for DNA:DNA in all four).

---

## 4. It is a switch, not a gradient

RMSD over the 216 backbone/sugar atoms common to all chemistries, ensemble-averaged:

| | DNA:DNA | 2′-OMe:DNA | DNA:2′-OMe | 2′-OMe:2′-OMe |
|---|---|---|---|---|
| **DNA : DNA** | 0.73 | 4.76 | 4.56 | 5.21 |
| **2′-OMe : DNA** | 4.76 | 0.29 | 0.78 | 0.89 |
| **DNA : 2′-OMe** | 4.56 | 0.78 | 0.32 | 1.06 |
| **2′-OMe : 2′-OMe** | 5.21 | 0.89 | 1.06 | 0.39 |

Everything containing a 2′-OMe strand clusters within ~1 Å. The B-form duplex sits 4.6–5.2 Å away.
Which strand carries the modification barely matters (4.76 vs 4.56 Å).

---

## 5. Connection to the EIS result

### Step 1 — the Bjerrum length

l_B = e² / (4πε₀ε_r k_BT) = **7.13 Å** in water at 25 °C. It is the separation at which two
elementary charges interact with energy exactly k_BT. Closer than l_B, electrostatics beats
thermal motion; further apart, thermal motion wins.

### Step 2 — the Manning parameter

ξ = l_B / b, where b is the **axial spacing between charges**. For a duplex each base-pair step
advances the helix axis by one rise and adds **two** phosphates, one per strand, so **b = rise/2**.
(For a single strand, b = rise — that is why the earlier aptamer numbers look different.)

### Step 3 — condensation

When ξ > 1 the chain holds counterions territorially even at infinite dilution. Manning's result is
that condensation proceeds until the effective ξ falls to 1, so the neutralised fraction is
θ = 1 − 1/ξ.

| duplex | rise | b | λ = 1/b | ξ | θ | length of 12 bp | residual charge |
|---|---|---|---|---|---|---|---|
| DNA : DNA | 3.32 Å | 1.66 Å | 0.602 e/Å | 4.29 | 0.767 | 39.9 Å | **−5.59 e** |
| 2′-OMe : DNA | 2.86 Å | 1.43 Å | 0.700 e/Å | 4.99 | 0.800 | 34.3 Å | −4.81 e |
| DNA : 2′-OMe | 2.93 Å | 1.46 Å | 0.684 e/Å | 4.87 | 0.795 | 35.1 Å | −4.92 e |
| 2′-OMe : 2′-OMe | 2.73 Å | 1.37 Å | 0.732 e/Å | 5.22 | 0.809 | 32.8 Å | **−4.60 e** |

Sanity check: canonical B-DNA (rise 3.40 Å) gives ξ = 4.19 and θ = 0.762 — the textbook ~76 %.

### Step 4 — the subtlety that kills the naive version of this argument

It is tempting to say "A-form has 22 % higher linear charge density, therefore stronger
electrostatics". **That is wrong**, and it is worth being explicit about why:

> λ_eff = λ(1 − θ) = λ/ξ = λ/(l_B λ) = **1/l_B**

The effective linear charge density after condensation is **universal** — 0.140 e/Å — for *any*
polyelectrolyte above the condensation threshold, independent of its actual charge spacing. The
higher bare charge density of the A-form duplex is exactly cancelled by the extra condensation it
induces. All four duplexes look identical to a distant test charge, per unit length.

### Step 5 — what actually survives

The same **24 phosphates** are packed into a **shorter cylinder**:

- length of the 12-mer: **39.9 Å (B-form) → 32.8 Å (A-form), 18 % shorter**
- residual charge per duplex: **−5.59 e → −4.60 e, 18 % lower**
- a surface film of these probes is correspondingly **18 % thinner**

So the structural result does change the interface — not through the line charge density, but
through the length over which a fixed number of charges is distributed, and through the film
thickness that follows from it.

### Step 6 — why a modest interfacial change can give a huge R_ct change

An anionic redox probe is Boltzmann-excluded from a negatively charged film, and R_ct scales
inversely with its concentration at the reaction plane:

> R_ct,2 / R_ct,1 = exp( |z| · Δφ / (RT/F) ),  RT/F = 25.7 mV at 25 °C

For [Fe(CN)₆]³⁻ (z = 3):

| R_ct ratio | required Δφ |
|---|---|
| 10× | 20 mV |
| 100× | 39 mV |
| **800×** | **57 mV** |

This is the important number. **An 800× signal ratio needs only ~57 mV of extra electrostatic
barrier** — it is not an implausibly large effect, it is a small interfacial potential change read
out through an exponential. That is exactly why 800× should not be read as an 800-fold affinity
change.

### Step 7 — the experiment that decides it

Manning condensation is essentially **independent of salt concentration**; Debye screening is
strongly salt-dependent (κ⁻¹ = 0.304 nm / √I). So run the EIS as a **salt titration**:

| ionic strength | Debye length |
|---|---|
| 10 mM | 3.04 nm |
| 50 mM | 1.36 nm |
| 150 mM | 0.78 nm |
| 500 mM | 0.43 nm |

The duplex is ~1 nm in radius and 3.3–4.0 nm long. At 10 mM the whole probe sits inside one Debye
length and electrostatics dominate; at 500 mM screening is sub-nanometre and electrostatics are
effectively switched off.

**If the 2′-OMe advantage collapses at high ionic strength, the mechanism is electrostatic.
If it survives, it is steric or film-quality** — probe density, orientation, packing — and no
amount of structural modelling of the free duplex will explain it.

This remains a hypothesis these models support, not something they prove.

---

## 6. Caveats

⚠️ **AF3 may be over-idealising the hybrids.** Experimentally, RNA:DNA hybrid duplexes usually put
the DNA strand at an *intermediate* pucker near O4′-endo (P ≈ 80–130°), not at full C3′-endo. AF3
puts it at 21°. 2′-OMe is a stronger A-form driver than 2′-OH, so a more A-like hybrid is
expected — but P = 21° for a deoxyribose is at the extreme end, and AF3's per-atom treatment of
modified residues may be pulling the whole duplex toward an idealised A-form.

**This is cheap to test.** CD spectroscopy distinguishes A- from B-form in solution in an
afternoon (A-form: strong positive ~260 nm, negative ~210 nm; B-form: positive ~275 nm, negative
~245 nm). Run all four duplexes. If the hybrids give A-form CD signatures, the prediction holds.
UV melting on the same samples gives you ΔTm for free, which is worth having independently.

**T → U confound.** The 2′-OMe strands use uracil, so DNA-vs-2′-OMe changes both the sugar and the
base 5-methyl (3 T's in ON1, 2 in ON2). See the README.

**The SH-C6 linker is not modelled** — these are bare duplexes, not the surface-tethered construct.

---

## Files

```
make_af3_jobs.py                 regenerates the four job JSONs
AF3_results/                     the 20 downloaded result zips
unz/                             unpacked (not in git; ../unpack_raw.sh recreates it)
structures/                      100 models, named <scenario>_seed<N>_model<M>.cif
                                 aligned_*.pdb = superimposed on the DNA:DNA duplex
pymol/align_duplexes.pml         pair_fit alignment -> pymol/duplexes_aligned.pse
analysis/duplexutil.py           strand-aware loading, bp frames, helical axis
analysis/analyze.py              confidence, duplex formation, pucker, helical params
analysis/distributions.py        pucker distributions, per-position profiles
analysis/diag_step.py            per-step diagnostics + robustness of the rise result
analysis/chem_and_rmsd.py        2'-OMe chemistry audit + RMSD matrix
analysis/charge.py               Manning axial charge density
analysis/pubstyle.py             shared publication style (Helvetica, 600 dpi PNG + vector PDF)
analysis/orient_for_pymol.py     rotates each duplex onto its helix axis, writes PDBs
pymol/render_panels.pml          PyMOL renders -> figures/panels/ (ribbon side views, sphere axial views)
analysis/fig1_pymol.py           figure 1 (composites the PyMOL panels)
analysis/fig2_pub.py             figure 2 (pucker circle, helical rise, charge density)
analysis/export_data.py          writes data_export/*.csv -- the numbers behind figures 1-3
data_export/                     CSV tables + README.md describing every column
figures/                         fig1_duplex_allatom, fig2_pucker_rise_charge (.png + .pdf)
figures/panels/                  the 8 raw PyMOL renders
figures/panels/markers/          one-sphere renders that locate each strand end for the labels
figures/superseded/              the earlier matplotlib-cartoon versions, and the figures as they
                                 were before the strands were named (*_unlabelled)
figures/style_tests/             backbone-representation trials behind the figure-1 style choice
```

### Rendering: you now need the open-source PyMOL

The `/Applications/PyMOL.app` build is an unlicensed Schrodinger Incentive build and stamps
`No License File - For Evaluation Only` across **every** image — `draw` as well as `ray` — so it
cannot produce publication figures. A watermark-free build was installed alongside it:

```bash
conda create -n pymol-os -c conda-forge pymol-open-source python=3.11
/opt/miniconda3/envs/pymol-os/bin/pymol -cq pymol/render_panels.pml
```

Nothing else was touched; remove it with `conda env remove -n pymol-os`. The figure scripts
themselves run under system `python3` (numpy + matplotlib + Pillow).

### Figure 1: which strand is which

Each strand has its own colour — hue is the chemistry (blue DNA, orange 2′-OMe), shade is the
strand (ON1/mON1 dark, ON2/mON2 light) — so the two strands can be told apart in the DNA : DNA
and 2′-OMe : 2′-OMe duplexes as well. Both ends of both strands are labelled on the side views.
The label positions are not typed in by hand: `pymol/render_panels.pml` renders a marker on
each terminal atom with the same camera, and `fig1_pymol.py` reads its position.

All four panels are now rotated the same way about the helix axis (`orient_for_pymol.py` puts
the ON1→ON2 direction of the terminal base pairs along the screen x axis), so ON1 enters on the
left and ON2 on the right in every panel and the duplexes can be compared strand for strand.
Strands are still identified by sequence, never by chain id (see the first trap below).

### Figure 1 representation

Pure all-atom sticks were unreadable at 24 residues, so the side views use a **cartoon `oval`
ribbon for the backbone** with `cartoon_ring_mode 3` filling the real **sugar and base rings**, plus
an explicit stick-and-sphere stub for each **2′-O-methyl**. So the chemistry is still drawn — these
are not abstract cartoons — but the backbone path is carried by a ribbon instead of by every atom.

`cartoon_ring_finder` matters here: **1 fills the sugar pentagons as well as the bases; 2 draws
bases only**. The trials that led to this choice are in `figures/style_tests/`.

The axial views stay as van der Waals spheres at `sphere_scale 0.78`, with `clip slab, 400` after
the zoom — `zoom` otherwise sets a tight slab that slices the atoms nearest the camera into flat
discs.

### Figure specs

Both figures are 178 mm wide (full journal double-column), written as 600 dpi PNG **and** vector
PDF with Helvetica embedded as TrueType (`pdf.fonttype 42`), so text stays editable in Illustrator.
Mathtext is forced to Helvetica too, so there is only one font in each file.

### Two traps in this dataset

**AF3 reorders entities.** It emits the DNA entity first, so in the ON1-2′-OMe / ON2-DNA job the
chains are **swapped**: chain A is ON2, chain B is ON1. Everything in `analysis/` identifies
strands by sequence, never by chain id. Aligning chain A to chain A across scenarios would
superimpose ON2 onto ON1.

**The helix axis cannot be fitted as a straight line through base-pair origins.** In A-form the
origins sit ~7 Å off the axis and spiral around it, so over ~1 turn both the fitted direction and
the centroid are wrong — that fit gave a 1.1 Å "hollow core" for an obviously hollow A-form helix.
`duplexutil.helix_axis` builds it from the per-step screw axes instead; the base-pair-origin radius
then has a scatter of ±0.45 Å instead of ±2.0 Å.
