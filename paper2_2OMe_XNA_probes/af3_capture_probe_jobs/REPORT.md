# sxtA4 capture probes — AF3 results (5 systems × 3 seeds × 5 models = 75 structures)

Systems: single-stranded Capture ON (DNA), Capture mON (fully 2′-OMe), sxtA4 target (DNA), and
the two duplexes Capture ON : sxtA4 (DNA:DNA) and Capture mON : sxtA4 (2′-OMe:DNA).
All 25 nt. Seeds 1, 2, 3 pinned; 5 diffusion samples per seed. 5′-thiol-C6 linker not modelled.

Figures: `figures/fig1_structures.png` (medoid models), `figures/fig2_quant.png` (numbers).
Everything below regenerates from `analysis/` (see **Files**).

In figure 1 the strands are named: Capture ON is blue, Capture mON orange, and the sxtA4 target
a lighter blue so it can be told from the DNA probe in the DNA : DNA duplex; the 5′ and 3′ ends
of both strands are labelled on the two duplexes. The numbers behind figures 2–5 are exported as
CSV in `data_export/` (`analysis/export_data.py`; columns described in `data_export/README.md`).

---

## Headline

1. **Both duplexes are fully formed and converged.** 25/25 Watson–Crick pairs in all 30 models,
   ensemble RMSD < 1 Å. These are clean MD starting structures.
2. **The 2′-OMe probe converts the whole 25-bp duplex to A-form**, exactly as in the 12-mer
   ON1:ON2 study. The *unmodified* sxtA4 strand is dragged into C3′-endo (P = 18°), the helix
   shortens by 12 Å and widens, and the minor groove opens from 6.7 to 9.9 Å.
3. **All three single strands fold back on themselves in AF3**, and the three folds are different:
   - sxtA4 → a compact, pseudoknot-like fold, identical in all 15 models (RMSD 1.1 Å, pLDDT 88).
   - Capture mON → a long imperfect hairpin (2–5/18–21 + 8–9/14–15), 14/15 models (pLDDT 66).
   - Capture ON → a different, shorter hairpin (10–14/19–24) with a floppy 5′ half (pLDDT 45).
4. **Do not read the sxtA4 pLDDT of 88 as "the target is stably structured".** Nearest-neighbour
   thermodynamics gives that fold ≈ −3.5 kcal/mol at 25 °C and the specific pairs AF3 built have
   ≤ 6 % Boltzmann probability. AF3 is confident about a compact conformer that the energy model
   says is marginal. The folds are real *propensities*, not stable structures.
5. **Practical consequence for the assay:** the 2′-OMe probe is the one with meaningful
   self-structure (−7 kcal/mol with RNA parameters, more for 2′-OMe). At 25 °C the 25-bp duplex
   is so stable (−35 to −39 kcal/mol) that this does not change *equilibrium* capture, but it
   will slow hybridisation kinetics and it is the thing most worth checking on the surface.

---

## 1. The runs worked

| system | pLDDT mean (min) | canonical bp | ensemble RMSD (P + C1′) | 2′-OMe residues | inverted C2′ |
|---|---|---|---|---|---|
| ss Capture ON (DNA) | 45.1 (42.3) | — | 6.9 Å (max 11.5) | — | — |
| ss Capture mON (2′-OMe) | 65.6 (63.3) | — | 2.4 Å (1.1 Å without one outlier*) | 375/375 | 4 / 375 |
| ss sxtA4 (DNA) | 88.3 (85.5) | — | 1.1 Å (max 1.6) | — | — |
| Capture ON : sxtA4 | 87.2 (83.7) | **25/25** in 15/15 | 0.93 Å (max 1.4) | — | — |
| Capture mON : sxtA4 | 95.5 (94.9) | **25/25** in 15/15 | 0.72 Å (max 1.3) | 375/375 | **0** |

\* `ss_capture_mon_seed2_model4` has the same base pairs but a different arrangement of the
unpaired 3′ tail (10.7 Å from the rest). Every other model is within 1.6 Å of the medoid.

Across-seed RMSD equals within-seed RMSD in every system, so three pinned seeds added nothing
the five samples per seed had not already covered — the ensembles are converged, not
seed-dependent. 2′-OMe geometry is clean: C2′–O2′ 1.42–1.44 Å, O2′–CH₃ 1.42 Å, no inverted
stereocentres in the duplex (4 of 375 in the single strand, all in the unpaired 3′ tail).

⚠️ **Do not quote pTM / ipTM.** They read 0.48 for DNA:DNA and 0.95 for the hybrid, and 0.13 vs
0.84 for the two single-stranded probes. As in the ON1:ON2 report this is a tokenisation artefact
(modified residues are tokenised per atom, so the 2′-OMe jobs have ~20× more tokens and a much
larger d₀). Use pLDDT and ensemble RMSD.

---

## 2. The duplexes — the A-form switch, now at 25 bp

| | twist | bp/turn | rise | helix length (24 steps) | x-displacement | minor groove | pucker CAP / sxtA4 |
|---|---|---|---|---|---|---|---|
| Capture ON : sxtA4 (DNA:DNA) | 35.7° | 10.1 | 3.29 Å | 79 Å | 3.5 Å | 6.7 Å | P = 163° / 163° (100 % S) |
| Capture mON : sxtA4 (2′-OMe:DNA) | 31.1° | 11.6 | 2.78 Å | 67 Å | 7.2 Å | 9.9 Å | P = 17° / **18°** (100 % N) |
| fibre B-DNA | 36.0° | 10.0 | 3.38 Å | 81 Å | 0 | 5.7 Å | ~155° |
| fibre A-form | 32.7° | 11.0 | 2.81 Å | 67 Å | 4.5 Å | 11.0 Å | ~18° |

The DNA:DNA duplex is textbook B-form. One 2′-OMe strand produces a textbook A-form duplex, and
the *DNA* strand in the hybrid sits at P = 18°, indistinguishable from its 2′-OMe partner. The two
duplexes are 7.7 Å apart (RMSD, all 15 × 15 pairs); within each ensemble the spread is < 1 Å, so
this is a categorical difference, not noise. It is the same switch-like result as the 12-mer
(where both hybrids collapsed onto the fully-modified duplex), now over two full helical turns.

Groove widths are P–P distances minus 5.8 Å (El Hassan & Calladine convention); x-displacement is
measured from the local screw axis. Both are approximate for the A-form case — treat the ordering
as solid and the second decimal as not.

What this means for MD: the two duplexes **start in different helical families**, with a 12 Å
length difference and a 3 Å groove-width difference. Any property that depends on the
counter-ion atmosphere, solvent-exposed surface, or axial charge density (the EIS argument from
the ON1:ON2 report, §5) will differ between them from frame 0. The same AF3 over-idealisation
caveat applies: real RNA:DNA hybrids leave the DNA strand nearer O4′-endo (P ≈ 80–130°), and
2′-OMe:DNA hybrids are expected to be more A-like than that but probably not P = 18° on every
deoxyribose. An MD run is exactly the thing that would relax this.

---

## 3. The single strands — three different folds

```
Capture ON  (DNA)     5'-ACGCCGTCGCACACGTAGGTGATGT-3'
   AF3 consensus         ........(((((((..))))).))     pLDDT 45, RMSD 6.9 A  -- 5' half disordered
   NN minimum free energy .((((..((....))..))))....    dG -2.8 (25 C)

Capture mON (2'-OMe)  5'-ACGCCGUCGCACACGUAGGUGAUGU-3'
   AF3 consensus         .(((((.((....)).)))))....     pLDDT 66, RMSD 2.4 A  -- same fold 14/15 models
   NN minimum free energy ....((((((........)))))).    dG -7.0 (RNA parameters)

sxtA4       (DNA)     5'-ACATCACCTACGTGTGCGACGGCGT-3'
   AF3 consensus         (((([.[[.[)[))).]]].]]...     pLDDT 88, RMSD 1.1 A  -- [ ] = crossing pairs
   NN minimum free energy ....(((....)))(((....))).    dG -2.2 (25 C)
```

**Capture ON vs Capture mON — same sequence, different hairpin.** The sequence has two competing
hairpins: H1 (stem 2–5/18–21 plus 8–9/14–15, loop CACA) and H2 (stem 10–14/19–24, loop GTAG).
AF3 picks H2 for the DNA strand and H1 for the 2′-OMe strand; the nearest-neighbour model picks H1
for both and gives the H2 stem a 46 % pair probability in DNA. Read this as: both hairpins are
marginal in DNA (−2.8 to −3.7 kcal/mol ensemble), and 2′-O-methylation stabilises H1 enough
(≤ −7 kcal/mol) for AF3 to lock onto it. The per-position pLDDT (Fig 2A) shows exactly this: the
mON strand is confident at its two stems (positions 3–5 and 17–20, pLDDT 70–77) and least
confident in the CACA loop (position 11, pLDDT 54).

**sxtA4 — AF3's most confident single strand is its least thermodynamically supported.** All 15
models give the same compact fold with 7–8 WC pairs: a 3-bp stem (1–3/13–15) interleaved with
pairs 7–22, 8–21 and 11–18, 12–17 that cross it. That topology is a pseudoknot. ViennaRNA puts
those specific pairs at 0–6 % probability and the whole ensemble at only −3.5 kcal/mol; at 37 °C
the centroid structure is unpaired. AF3's pLDDT is a geometric self-consistency score — it rewards
a compact fold with well-stacked bases whether or not that fold is populated. The honest summary is
that sxtA4 has weak secondary-structure propensity, and its 3′ end (positions 23–25, GCGT, which
pairs with the 5′ ACGC of the probe) is the least-structured part in every model.

All three single strands are compact (Rg ≈ 14 Å, > 80 % of consecutive bases stacked). None is
anywhere near an extended 25-mer (end-to-end would be ~70–80 Å; AF3 gives 11 Å for the two probes
and 38 Å for sxtA4).

---

## 4. Thermodynamics (sequence-based, not from AF3) and the competition

AF3 has no energy function, so ΔG and Tm come from nearest-neighbour parameters applied to the
sequence (`analysis/thermo25.py`, reusing `../af3_duplex_jobs/analysis/thermo.py`). 150 mM Na⁺,
1 µM total strand, solution phase.

| duplex | ΔH | ΔS | ΔG(25 °C) | ΔG(37 °C) | Tm | source |
|---|---|---|---|---|---|---|
| Capture ON : sxtA4 | −204.8 | −556 | −39.0 | −32.3 | 76 °C | SantaLucia 1998 + Owczarzy salt — **trust this** |
| Capture mON : sxtA4 | −228.4 | −647 | −35.5 | −27.7 | 64 °C (range 50–77) | Sugimoto 1995 hybrid + 2′-OMe / T→U increments — **estimate** |

kcal/mol, cal/mol/K. The hybrid Tm range is wide because no published NN set exists for
2′-OMe:DNA; the increments are the same tunable ones as in the ON1:ON2 report.

**Competition.** Both strands must open their own fold before they can pair:
ΔG_eff = ΔG_duplex − ΔG_fold(target) − ΔG_fold(probe).

| 25 °C | ΔG_duplex | − target fold | − probe fold | ΔG_eff | fold penalty |
|---|---|---|---|---|---|
| Capture ON : sxtA4 | −39.0 | −3.5 | −3.7 | −31.9 | 7.1 kcal/mol |
| Capture mON : sxtA4 | −35.5 | −3.5 | −7.3 | −24.8 | 10.7 kcal/mol |

Two things to take from this, and one thing not to:

- **Equilibrium capture is not the issue.** Even after the penalty, ΔG_eff ≈ −25 to −32 kcal/mol
  means both duplexes are fully formed at any realistic concentration and 25 °C. The absolute
  Kd values (10⁻¹⁹–10⁻²⁴ M) are meaningless numbers and are deliberately not quoted here.
- **Kinetics is.** A probe that spends most of its time in a −7 kcal/mol hairpin hybridises more
  slowly than one that is unstructured, because the hairpin must open first (this is the classic
  molecular-beacon regime). On a surface with a tethered probe, where the time to reach a signal
  is what the EIS experiment actually measures, the mON probe's self-structure is the likeliest
  place for a DNA-vs-2′-OMe difference to show up that has nothing to do with duplex geometry.
- **Do not** read the 7 vs 11 kcal/mol penalty as "the DNA probe is better". The mON duplex
  compensates with 2′-OMe stability in the duplex itself, and the hybrid numbers carry ±3–5 °C
  uncertainty in Tm, which is ±2–3 kcal/mol in ΔG — the same size as the difference.

---

## 5. What to hand to the MD

Use the medoid of each ensemble (already written, oriented with the long axis on z, as PDB in
`structures/oriented/`):

| system | medoid | note |
|---|---|---|
| Capture ON : sxtA4 | `duplex_capture_on_sxta4_seed2_model0` | B-form, 25/25 bp |
| Capture mON : sxtA4 | `duplex_capture_mon_sxta4_seed3_model3` | A-form, 25/25 bp |
| ss sxtA4 | `ss_sxta4_seed3_model3` | compact pseudoknot-like fold — see §3 |
| ss Capture mON | `ss_capture_mon_seed1_model3` | hairpin H1 |
| ss Capture ON | `ss_capture_on_seed2_model1` | hairpin H2, 5′ half not converged |

For the duplexes, these are good starting points and the question MD can answer is whether the
hybrid relaxes away from the idealised A-form (watch the sxtA4-strand pucker; if it drifts to
P ≈ 80–130° the AF3 model was over-idealised, as suspected).

For the single strands, be careful: an MD run started from the AF3 fold will mostly report on that
fold's stability, and a 25-mer will not sample alternatives on an accessible timescale. If the
goal is the free single strand, start **two** runs each — one from the AF3 fold and one from an
extended or stacked single helix — and compare. For sxtA4 in particular, a run started from the
pseudoknot that stays folded for 500 ns is not evidence that the pseudoknot is populated.

Residue naming in the 2′-OMe strands is CCD (`A2M`, `OMC`, `OMG`, `OMU`) with the methyl carbon
named `CM2`/`CM'`; the force field will need parameters for these (e.g. the Aduri et al. 2007
modified-nucleotide set for AMBER, or the OL3/χOL3 2′-OMe additions).

---

## 6. Caveats

- **pLDDT ≠ stability**, most acutely for ss sxtA4 (§3). Confidence here means "AF3 keeps drawing
  the same compact fold", not "this fold is populated".
- **AF3 likely over-idealises the hybrid** to full A-form on the DNA strand (as in the 12-mer).
  CD spectroscopy on the two duplexes is the cheap test; MD is the expensive one.
- **T → U confound.** The 2′-OMe strand has U at the six positions where the DNA probe has T, so
  "DNA vs 2′-OMe" also removes six 5-methyl groups. Faithful if the real oligo is 2′-OMe-U; check
  the synthesis spec.
- **Linker not modelled**; everything here is the free oligo, not the thiol-tethered construct.
- **Thermodynamics are solution-phase**, 150 mM Na⁺, with no surface crowding, no Mg²⁺, and an
  estimated 2′-OMe:DNA parameter set. The ordering of effects is robust; the numbers are not.
- **The 2′-OMe single-strand ΔG uses RNA parameters** as a proxy; 2′-OMe generally stabilises
  further, so −7 kcal/mol is a floor.

---

## 7. Additional figures (added 20 Oct 2026)

**`figures/fig3_ss_folds.png` — the distinct single-strand folds.** RMSD clustering (3 Å,
average linkage, P + C1′) of each 15-model ensemble. Capture ON (DNA) splits into 6 clusters
(7 / 3 / 2 / 1 / 1 / 1 models) — several different hairpin arrangements, none dominant, which is
what pLDDT 45 looks like structurally. Capture mON (2′-OMe) is one fold in 14/15 models (the
fifteenth has the same pairs, different tail). sxtA4 is a single fold in 15/15. Clusters are in
`analysis/_clusters.json`; renders are the medoid of each cluster.

**`figures/fig4_duplex_AB.png` — A- vs B-form, the full set of diagnostics.** Pseudorotation
wheel (every residue), the δ/χ backbone-torsion diagnostic, per-model rise and twist, and the
minor-groove width along the helix. The two duplexes separate cleanly in every one of them:

| | δ (C5′–C4′–C3′–O3′) | χ (glycosidic) | P | rise | twist | minor groove |
|---|---|---|---|---|---|---|
| DNA:DNA, both strands | 140° | −112° | 163° | 3.29 Å | 35.7° | 6.7 Å |
| 2′-OMe:DNA, 2′-OMe strand | 78° | −165° | 25° | 2.78 Å | 31.1° | 9.9 Å |
| 2′-OMe:DNA, **DNA strand** | 82° | −160° | 19° | | | |
| canonical B / A | 140° / 80° | −100° / −160° | 155° / 18° | 3.38 / 2.81 | 36 / 33 | 5.7 / 11.0 |

Only two residues out of 750 in the hybrid fall outside the A-form δ/χ box, both terminal.
(Per-step rise profiles were tried and dropped: the hybrid has a gentle overall curvature, 6° per
step, so neither a local screw axis nor a single straight axis gives a trustworthy step-by-step
rise. The per-model means are robust.)

**`figures/fig5_dimensions.png` — how tall are the folded single strands?** One panel: the
distribution of folded height over the 15 models of each strand, with dashed reference lines for
a fully stretched 25-mer, stacked single A and B helices, and the two duplexes measured along
their axes in the AF3 models. "Height" is the extent of the molecule along its 5′-anchor-to-
centroid axis, i.e. the strand standing on its thiol anchor.

| 25-mer | standing height | longest dimension | Rg |
|---|---|---|---|
| Capture ON folded (DNA) | 33 ± 3 Å | 42 ± 5 Å | 14 Å |
| Capture mON folded (2′-OMe) | 35 ± 1 Å | 46 ± 1 Å | 14 Å |
| sxtA4 folded (DNA) | 42 ± 2 Å | 43 ± 2 Å | 14 Å |
| stacked single A helix / B helix | 67 / 82 Å | | |
| DNA:DNA duplex / 2′-OMe:DNA duplex (from the models, along the axis) | 84 / 74 Å | | |
| fully stretched (6.3 Å per nt step) | 151 Å | | |

So a folded probe is roughly **40 % of a stacked single helix and ~25 % of its contour length**,
and hybridisation to the target roughly **doubles** the height of the layer (33–35 → 74–84 Å).
That height change — not the A/B geometry — is the largest single structural difference between
the probe-only and probe + target surfaces, and it is nearly the same for both probe chemistries
(the 2′-OMe duplex is 10 Å shorter than the DNA duplex, but the folded 2′-OMe probe is 2 Å taller).

Scripts: `analysis/orient_clusters.py` + `pymol/render_clusters.pml` + `analysis/fig3_ss_folds.py`;
`analysis/fig4_duplex_AB.py`; `analysis/fig5_dimensions.py` (numbers in `analysis/_dimensions.json`; `orient_anchored.py` + `pymol/render_anchored.pml` make the anchored renders in `figures/panels/anchored_*.png`, no longer used in the figure).

---

## Files

```
make_af3_jobs.py                      job builder (python3 make_af3_jobs.py 1 2 3 -> the 15 jobs)
all_five_systems_3reps_seeds-1-2-3.json   what was uploaded
fold_*.zip / unz/                     raw AF3 server output, 15 jobs (unz/ is not in git;
                                      ../unpack_raw.sh recreates it from the zips)
structures/<system>_seed<k>_model<m>.cif   the 75 models, renamed
structures/oriented/<system>.pdb      medoid of each ensemble, long axis on z (MD / PyMOL input)

analysis/strandutil.py                strand identification BY SEQUENCE (AF3 reorders chains), WC pair detection
analysis/helixutil.py                 base-pair frames, local screw axis
analysis/cifutil.py, kabsch.py, pubstyle.py   shared with af3_duplex_jobs
analysis/analyze.py                   sections A-F: confidence, pairing, RMSD, pucker, helix, chemistry, ss shape -> _results.json
analysis/thermo25.py                  ViennaRNA folding + nearest-neighbour duplex dG/Tm + competition -> _thermo.json
analysis/orient_for_pymol.py          picks medoids, writes structures/oriented/, pymol/_box.txt
analysis/fig1_structures.py           Figure 1 (composites the PyMOL panels)
analysis/fig2_quant.py                Figure 2
analysis/export_data.py               writes data_export/*.csv -- the numbers behind figures 2-5
pymol/render_panels.pml               /opt/miniconda3/envs/pymol-os/bin/pymol -cq pymol/render_panels.pml
figures/fig1_structures, fig2_quant, fig3_ss_folds, fig4_duplex_AB, fig5_dimensions  (.png + .pdf), panels/
```

Order to regenerate: `analyze.py` → `thermo25.py` → `orient_for_pymol.py` → PyMOL →
`fig1_structures.py`, `fig2_quant.py`. ViennaRNA 2.7 (`pip install ViennaRNA`) is the one new
dependency.
