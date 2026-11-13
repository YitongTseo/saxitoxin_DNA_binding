# ΔG, Tm and diffusion for the four ON1:ON2 duplexes

Companion to `REPORT.md`. Answers: can we get binding affinities, melting temperatures and
diffusion coefficients out of these AF3 results?

**Short answer.** Diffusion, yes — directly from the coordinates, and it is a real result.
ΔG and Tm, no — not from AF3. They have to come from nearest-neighbour thermodynamics applied
to the *sequence*, and for the 2′-OMe strands those parameters do not fully exist, so the
hybrid numbers are estimates with a ±5 °C band. A UV melt settles it in an afternoon.

```
python3 analysis/thermo.py  [Na+ M]  [C_T M]  [T_assay C]     # default 0.150  2e-6  25
python3 analysis/hydro.py   [T C]                             # default 25
python3 analysis/shellmodel.py                                # validates the hydrodynamics
python3 analysis/fig3_thermo_hydro.py                         # figures/fig3_thermo_hydro
```

---

## 1. Why AF3 cannot give you ΔG

AlphaFold 3 has **no energy function**. It is trained to place atoms, not to score stability,
and there is no term in it with units of kcal/mol. Three specific traps:

- **pLDDT is not stability.** It is the model's confidence in the local geometry. The DNA:DNA
  duplex scores 82.6 and the 2′-OMe duplexes 97–98, and that ordering is the *opposite* of the
  thermodynamic ordering for two of them. The 2′-OMe jobs score higher because modified residues
  are tokenised per atom, not because they are more stable.
- **pTM/ipTM even more so** — already flagged in `REPORT.md` §1.
- **There is no unbound state in an AF3 prediction.** ΔG is a difference between the duplex and
  two free single strands; AF3 only ever gives you one side of that.

Docking scores (HADDOCK, as in `HADDOCK_Results_Analysis.ipynb`) have the same problem in a
milder form: they are empirical scoring functions in arbitrary units, useful for *ranking*, not
convertible to kcal/mol.

## 2. Where ΔG actually comes from — `analysis/thermo.py`

Nearest-neighbour (NN) thermodynamics: each stacked dinucleotide step contributes a measured
ΔH and ΔS, summed along the sequence with an initiation term.

| duplex | parameter set | status |
|---|---|---|
| DNA : DNA | SantaLucia 1998 unified | **solid**, ±1–2 °C |
| 2′-OMe : DNA | Sugimoto 1995 RNA:DNA hybrid + 2′-OMe increment | estimate, ±5 °C |
| DNA : 2′-OMe | same | estimate, ±5 °C |
| 2′-OMe : 2′-OMe | Xia 1998 RNA:RNA + 2′-OMe increment | estimate, ±5 °C |

**There is no published NN set for 2′-O-methyl RNA paired to DNA.** The script models it as an
RNA:DNA hybrid and then applies a per-substitution ΔTm increment. Those increments — and the
T→U correction, which matters because converting T to 2′-OMe-U also removes the base 5-methyl —
are collected at the top of the file in `OME_DTM` and `T2U_DTM` as `(low, best, high)`. They are
the arguable part of the calculation and they are meant to be edited.

### Output, 150 mM Na⁺, 2 µM total strand, 25 °C

| duplex | ΔH | ΔS | ΔG°₃₇ | Tm | K_d (25 °C) | |
|---|---|---|---|---|---|---|
| DNA : DNA | −89.7 | −247.4 | **−12.97** | **51.6** | 2.1 pM | solid |
| 2′-OMe : DNA | −109.1 | −317.7 | −10.57 | 41.7 | 29 pM | est. 34.5–48.3 |
| DNA : 2′-OMe | −99.6 | −281.5 | −12.30 | 47.8 | 3.2 pM | est. 41.1–54.1 |
| 2′-OMe : 2′-OMe | −115.2 | −303.5 | −21.12 | 73.7 | 7 × 10⁻¹⁹ M | est. 62.1–86.5 |

ΔH kcal/mol, ΔS cal/mol/K, ΔG kcal/mol, Tm °C.

**Read this as ordering, not as three-significant-figure truth.** The one robust statement is
DNA:DNA ≈ 52 °C. Two things are worth noticing anyway:

1. **The all-2′-OMe duplex is in a different regime.** RNA-like base stacking plus the 2′-OMe
   increment puts it ~20 °C above the DNA duplex. If your assay relies on this duplex *opening*
   — strand displacement by saxitoxin, thermal dehybridisation — that is a design consideration,
   not a detail. At 25 °C it is essentially irreversibly closed.
2. **Which strand carries the modification should matter thermodynamically, even though it does
   not matter structurally.** `REPORT.md` §4 shows the two hybrids are 0.78 Å apart — structurally
   indistinguishable. The Sugimoto NN set is strand-asymmetric, and predicts they differ by ~6 °C.
   Structure and stability are decoupled here, and that is a directly testable prediction.

Salt correction is Owczarzy 2004 for DNA:DNA and the SantaLucia entropic form otherwise. Both
assume Na⁺; if you run in Mg²⁺ or phosphate buffer, convert to a monovalent-equivalent first.

## 3. Diffusion — this one really does come from the structures

`analysis/hydro.py`, with two independent routes.

**Shell model** (`analysis/shellmodel.py`, written from scratch — it is essentially HYDROPRO's
core): tile the hydrated molecular surface with beads, build the Rotne–Prager–Yamakawa mobility
supermatrix, invert it, contract against the rigid-body constraint to get the 6×6 resistance
tensor, and extrapolate to zero bead radius. No shape assumption anywhere.

**Tirado & García de la Torre** analytic cylinder formulas as a cross-check, on an equivalent
cylinder measured along the *true helix axis* (`duplexutil.helix_axis`). Cheap, so it runs on
all 100 models and gives the ensemble spread.

### Validation — `python3 analysis/shellmodel.py`

| test | shell model | exact / reference | error |
|---|---|---|---|
| sphere R = 20 Å, D_t | 1.242 | 1.227 (Stokes–Einstein) | +1.3 % |
| sphere R = 20 Å, D_r | 23.39 | 23.00 | +1.7 % |
| cylinder L/d = 5.0 | 0.973 | 0.996 (Tirado) | −2.4 % |
| cylinder L/d = 4.0 | 1.102 | 1.125 | −2.0 % |
| cylinder L/d = 2.5 | 1.162 | 1.176 | −1.2 % |
| cylinder L/d = 1.53 | 1.153 | 1.137 | +1.4 % |

### Geometry, on the helix axis

| duplex | L (dry) | d (dry) | L/d hydrated | R_g |
|---|---|---|---|---|
| DNA : DNA | 39.8 Å | 23.1 Å | 1.57 | 13.4 Å |
| 2′-OMe : DNA | 35.8 Å | 22.9 Å | 1.44 | 12.7 Å |
| DNA : 2′-OMe | 37.5 Å | 23.2 Å | 1.50 | 12.9 Å |
| 2′-OMe : 2′-OMe | 37.4 Å | 22.6 Å | 1.46 | 12.7 Å |

The A-form duplexes are 4–8 % shorter end-to-end. That is smaller than the 18 % quoted in
`REPORT.md` §5, and both are correct: 18 % is the axial rise summed over the 11 base-pair *steps*,
while this is the full atom extent, which adds a roughly constant terminal sugar-phosphate
overhang at each end that does not shrink. For charge density use the step measure; for
hydrodynamics use this one.

### Transport, water at 25 °C

| duplex | D_t | D₂₀,w | R_h | s₂₀,w | D_r ⊥ | D_r ∥ | τ_c |
|---|---|---|---|---|---|---|---|
| DNA : DNA | **1.402** | 1.225 | 17.5 Å | 1.69 S | 26.5 | 44.4 | **5.13 ns** |
| 2′-OMe : DNA | 1.447 | 1.265 | 17.0 Å | 1.82 S | 30.7 | 46.0 | 4.66 ns |
| DNA : 2′-OMe | 1.441 | 1.259 | 17.0 Å | 1.81 S | 29.6 | 46.5 | 4.73 ns |
| 2′-OMe : 2′-OMe | 1.450 | 1.267 | 16.9 Å | 1.90 S | 30.8 | 46.4 | 4.63 ns |

D in 10⁻⁶ cm² s⁻¹, D_r in 10⁶ s⁻¹. τ_c = 1/(6 D_iso), the isotropic rotational correlation
time NMR relaxation reports. Model-to-model spread is 0.2–0.6 %.

**These land on the experimental values.** NMR relaxation on DNA dodecamer duplexes gives
τ_c ≈ 4–5 ns at 25 °C, and D₂₀,w for a 12-mer duplex is ≈ 1.1–1.25 × 10⁻⁶ cm² s⁻¹. Both match.
The equivalent-cylinder route gives τ_c ≈ 10 ns and D_t ≈ 1.15, i.e. a body that is too big —
L/d ≈ 1.5 is below the range the Tirado formulas were fitted for, and the equivalent cylinder
also fills in the grooves. **Quote the shell model.**

### The result

**Diffusion is essentially unchanged: +2.7 to +3.4 % in D_t across all four.** The 2′-OMe
duplexes are slightly faster because they are shorter, but the effect is a few percent, well
under the uncertainty in any measurement you would use to detect it.

That is worth stating explicitly, because it is a *clean negative*: the B→A switch is a large
structural change, a large predicted thermodynamic change, and a negligible hydrodynamic one.
Anything in your data that tracks translational diffusion — mass transport to the electrode,
an SPR/BLI transport correction, gel or capillary mobility — cannot be explained by this switch.
Rotational tumbling is the more sensitive channel (τ_c drops 10–14 %), so a fluorescence
anisotropy experiment would see it where a diffusion measurement would not.

## 4. The saxitoxin affinity is a different question

Everything above is *hybridisation* thermodynamics — ON1 annealing to ON2. The aptamer's K_d
**for saxitoxin** is a ligand-binding equilibrium and neither AF3 nor NN thermodynamics touches
it. Measure it (ITC, MST, SPR, or a titration on the sensor itself). The connection to the
sensor is that hybridisation ΔG sets how hard saxitoxin has to work to displace ON1, so the
duplex numbers above are the *background* the binding event competes against — which is exactly
why an all-2′-OMe duplex at Tm ≈ 74 °C may be too stable to displace.

## 5. What to actually measure

**UV melting**, all four duplexes, same buffer as the EIS. It gives Tm directly, and a van 't
Hoff fit gives ΔH and ΔS, hence ΔG at any temperature — the real numbers, replacing every
estimated row above. Run a concentration series (a 1/Tm vs ln C_T plot) to check the two-state
assumption; hybrids sometimes are not two-state. Pair it with the CD spectra already recommended
in `REPORT.md` §6 — same samples, same afternoon, and CD tests the A-form prediction while the
melt tests the stability prediction.

Cross-check the DNA:DNA row against IDT OligoAnalyzer or DINAMelt before trusting the code —
that row should agree closely, since it is the same parameter set.

## 6. Caveats

- The 2′-OMe increments in `thermo.py` are the weakest link. They are a documented, editable
  table, not a measurement.
- The T→U confound from `README.md` applies to the thermodynamics too, and is corrected
  separately in `T2U_DTM`. If your oligos are 2′-OMe-5-methyl-U, set it to zero.
- Two-state melting is assumed throughout.
- Hydrodynamics uses AER = 3.2 Å (van der Waals + hydration) and treats the duplex as rigid.
  For a 12-mer, well below the ~150 bp persistence length, rigid is fine.
- The SH-C6 linker is still not modelled, and a surface-tethered duplex does not undergo free
  translational diffusion at all — the D values apply to the duplex in solution.

## Files

```
analysis/thermo.py             NN thermodynamics -- dG, Tm, Kd, melting curves
analysis/shellmodel.py         rigid-body hydrodynamics (RPY shell model) + validation
analysis/hydro.py              D_t, D_r, R_h, s20w, tau_c for the four duplexes
analysis/fig3_thermo_hydro.py  figure 3
analysis/_cache_hydro.npy      cached shell-model results (delete to recompute, ~30 s)
figures/fig3_thermo_hydro.png/.pdf
```
