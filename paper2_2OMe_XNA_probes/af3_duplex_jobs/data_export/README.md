# Data export — ON1:ON2 duplex, four backbone combinations

Plain CSV behind `figures/fig1_duplex_allatom`, `fig2_pucker_rise_charge` and
`fig3_thermo_hydro`. Regenerate with `cd analysis && python3 export_data.py`.

4 duplexes × 5 AF3 seeds × 5 models = 100 structures (`structures/*.cif`).

## Naming

| `duplex` | `backbone` | folder / file key |
|---|---|---|
| `ON1:ON2` | DNA:DNA | `DNA-DNA` |
| `mON1:ON2` | 2′-OMe:DNA | `XNA-DNA` |
| `ON1:mON2` | DNA:2′-OMe | `DNA-XNA` |
| `mON1:mON2` | 2′-OMe:2′-OMe | `XNA-XNA` |

`ON1`/`ON2` are the DNA oligos; `mON1`/`mON2` are the same sequences as fully 2′-O-methyl RNA
(T→U). ON2/mON2 carry a 5′-thiol-C6 linker in the assay, which is not modelled. Sequences and
the colours used in figure 1 are in `strands.csv`.

Every table starts with `duplex` and `backbone`; per-structure tables add `seed` (1–5) and
`model` (0–4, AF3's ranking within a seed). Rows are in figure order.

## Files

| file | rows | feeds | contents |
|---|---|---|---|
| `strands.csv` | 4 | — | sequence, chemistry, assay linker, figure colour of each strand |
| `fig1_fig2_per_model.csv` | 100 | fig 1 (hollow core), fig 2b, 2c | one row per structure |
| `summary_by_duplex.csv` | 4 | numbers printed on figs 1–2 | mean and s.d. over the 25 models of every column above |
| `fig2a_sugar_pucker_per_residue.csv` | 2400 | fig 2a | one row per nucleotide per structure |
| `fig2a_sugar_pucker_per_strand_summary.csv` | 8 | report §2 | pucker pooled per strand |
| `helix_per_base_pair_step.csv` | 1100 | report §3 | the 11 base-pair steps of each structure |
| `rmsd_between_duplexes.csv` | 16 | report §4 | ensemble RMSD matrix, long format |
| `fig3a_melting_curves.csv` | 181 | fig 3a | fraction hybridised vs temperature |
| `fig3b_thermodynamics.csv` | 4 | fig 3b | ΔH, ΔS, ΔG, Tm with estimate bounds |
| `fig3c_hydrodynamics.csv` | 4 | fig 3c | diffusion and tumbling |

## Columns

**`fig1_fig2_per_model.csv`**

- `mean_pLDDT` — AF3 confidence, mean over the 24 residues.
- `wc_pairs_formed` — Watson–Crick pairs detected, out of 12.
- `twist_deg`, `helical_rise_A`, `step_rise_A`, `bend_deg` — mean over the 11 steps.
  `helical_rise_A` (translation along the screw axis) is the quantity plotted in fig 2b and the
  one to compare with A-form 2.6 Å / B-form 3.4 Å. `step_rise_A` (along the base-pair normal)
  does not discriminate A from B.
- `bp_per_turn` — 360 / twist.
- `hollow_core_radius_A` — minimum distance from any base ring atom to the helix axis (the
  number under each axial view in fig 1).
- `helix_length_12bp_A` — 12 × helical rise.
- `charge_density_e_per_A` — λ = 2 / helical rise (two phosphates per rise); fig 2c.
- `manning_xi` — ξ = l_B λ with l_B = 7.13 Å (water, 25 °C); top axis of fig 2c.
- `condensed_fraction_theta` — θ = 1 − 1/ξ.
- `residual_charge_e` — −24 (1 − θ), net charge of the 12-mer after counter-ion condensation.

**`fig2a_sugar_pucker_per_residue.csv`**

- `strand` (ON1 / ON2 / mON1 / mON2), `strand_chemistry`, `position_5to3` (1–12), `residue`
  (PDB component: DA/DC/DG/DT or A2M/OMC/OMG/OMU), `base`.
- `pLDDT` — per residue.
- `pucker_P_deg` — pseudorotation phase angle P (0–360°). C3′-endo / A-form ≈ 18°,
  C2′-endo / B-form ≈ 162°. This is the angle plotted in fig 2a.
- `pucker_amplitude_deg`, `pucker_conformer` (10-bin name), `pucker_family` (North = P < 90°
  or > 270°).
- `chi_deg` — glycosidic torsion.
- `wc_paired` — whether this residue's Watson–Crick pair is formed.

**`helix_per_base_pair_step.csv`** — `step` 1–11 along ON1 5′→3′, `ON1_step_5to3` (the
dinucleotide), then twist, helical rise, step rise and bend for that step.

**`rmsd_between_duplexes.csv`** — RMSD over the 216 backbone/sugar atoms common to both
chemistries, all model pairs between `duplex_a` and `duplex_b` (within-duplex rows are the
ensemble spread): mean, s.d., min, max, number of pairs.

**`fig3a_melting_curves.csv`** — `temperature_C`, then one column per duplex and parameter
band: `<duplex>_best`, `_low`, `_high`. 150 mM Na⁺, 2 µM total strand.

**`fig3b_thermodynamics.csv`** — `dH_kcal_per_mol`, `dS_cal_per_mol_K`, `dG37_kcal_per_mol`
with `dG37_low`/`dG37_high`, `dG25_kcal_per_mol`, `Tm_C` with `Tm_low_C`/`Tm_high_C`,
`Kd_25C_M`, `fraction_hybridised_25C`, `parameter_source`.
These come from nearest-neighbour parameters applied to the sequence, not from the AF3
structures. Only the ON1:ON2 row uses an established parameter set; the three 2′-OMe rows are
estimates and the low/high columns are the range to show as error bars.

**`fig3c_hydrodynamics.csv`** — computed from the AF3 coordinates at 25 °C in water.
`Dt_shell_1e6_cm2_per_s` (translational diffusion, bead-shell model; the filled bars) with its
s.d. over `n_models_shell` structures, `Dt_relative_to_ON1_ON2`, `D20w_1e6_cm2_per_s`,
`tau_c_ns` (rotational correlation time; hatched bars), `Dr_perp_1e6_per_s`,
`Dr_par_1e6_per_s`, `stokes_radius_A`, `s20w_svedberg`; then the equivalent-cylinder route over
all 25 models (`Dt_cylinder_*`, `hydrated_length_A`, `hydrated_diameter_A`),
`radius_of_gyration_A`, `molecular_weight_Da`.

## Structures

`structures/<key>_seed<N>_model<M>.cif` are the 100 models. `structures/oriented/<key>.pdb` are
the four shown in figure 1 (seed 1, model 0), helix axis on z, with the strand name written in
the segment-ID column so they can be coloured by strand in PyMOL (`color blue, segi ON1`).
