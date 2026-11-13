# Data export — sxtA4 capture probes

Plain CSV behind `figures/fig2_quant`, `fig3_ss_folds`, `fig4_duplex_AB` and
`fig5_dimensions`. Regenerate with `cd analysis && python3 export_data.py`.

5 systems × 3 AF3 seeds × 5 models = 75 structures (`structures/*.cif`).

## Naming

| `system` | `backbone` | file key |
|---|---|---|
| `ss Capture ON` | DNA | `ss_capture_on` |
| `ss Capture mON` | 2′-OMe | `ss_capture_mon` |
| `ss sxtA4` | DNA | `ss_sxta4` |
| `Capture ON:sxtA4` | DNA:DNA | `duplex_capture_on_sxta4` |
| `Capture mON:sxtA4` | 2′-OMe:DNA | `duplex_capture_mon_sxta4` |

Capture ON is the DNA probe, Capture mON the same sequence as fully 2′-O-methyl RNA (T→U),
sxtA4 the DNA target. The probes carry a 5′-thiol-C6 linker in the assay, which is not
modelled. Sequences are in `strands.csv`.

Per-structure tables carry `seed` (1–3) and `model` (0–4, AF3's ranking within a seed).

## Files

| file | rows | feeds | contents |
|---|---|---|---|
| `strands.csv` | 3 | — | sequence, chemistry and role of each strand |
| `per_model.csv` | 75 | fig 2C, 4c, 5 | one row per structure |
| `summary_by_system.csv` | 5 | fig 2C, 2D | mean and s.d. of every column above, plus ensemble RMSD |
| `per_residue.csv` | 2625 | fig 2A, 2B, 4a, 4b | one row per nucleotide per structure |
| `fig2a_pLDDT_by_position.csv` | 175 | fig 2A | pLDDT averaged over the 15 models, per position |
| `fig2b_fig4a_sugar_pucker_per_strand_summary.csv` | 7 | fig 2B, 4a | pucker and torsions pooled per strand |
| `fig2e_intramolecular_pairs.csv` | 75 | fig 2E | base pairs within each single strand |
| `fig3_single_strand_fold_clusters.csv` | 9 | fig 3 | the distinct folds of each single strand |
| `fig4_duplex_per_base_pair_step.csv` | 720 | — | the 24 base-pair steps of each duplex structure |
| `fig4d_groove_width_by_position.csv` | 750 | fig 4d | groove widths along the helix |
| `thermo_single_strand_folding.csv` | 6 | report §3–4 | folding free energy of each single strand |
| `thermo_duplex.csv` | 2 | report §4 | duplex ΔH, ΔS, ΔG, Tm |
| `thermo_hybridisation_competition.csv` | 4 | report §4 | duplex ΔG net of both strands' self-folding |

## Columns

**`per_model.csv`** — columns that do not apply to a system are empty.

- all systems: `structure_file`, `mean_pLDDT`.
- single strands: `fold_cluster` (index into `fig3_single_strand_fold_clusters.csv`),
  `intramolecular_wc_pairs`, `intramolecular_gu_pairs`, `radius_of_gyration_A` (P atoms),
  `end_to_end_distance_A` (first to last C1′), `stacked_step_fraction` (consecutive bases within
  5 Å), `standing_height_A` (extent along the axis from the 5′ phosphate to the centroid, i.e.
  the strand standing on its surface anchor; fig 5), `longest_dimension_A`.
- duplexes: `interstrand_wc_pairs` (out of 25), `twist_deg`, `rise_A` (along the local screw
  axis), `bend_deg`, `bp_per_turn`, `rise_axis_projection_A` (rise along one straight axis; the
  per-model value plotted in fig 4c), `x_displacement_A`, `minor_groove_width_A`,
  `major_groove_width_A` (P–P distance across the groove minus 5.8 Å), `hollow_core_radius_A`,
  `helix_length_along_axis_A` (the duplex reference lines in fig 5).

**`summary_by_system.csv`** — `<column>_mean` and `<column>_sd` over the 15 models, then
`ensemble_rmsd_mean_A`, `ensemble_rmsd_max_A`, `ensemble_rmsd_across_seeds_A` (pairwise RMSD
on P + C1′ atoms within the ensemble; fig 2D).

**`per_residue.csv`** — `strand` (Capture ON / Capture mON / sxtA4), `strand_chemistry`,
`position_5to3` (1–25), `residue` (PDB component), `base`, `pLDDT`, `pucker_P_deg`
(pseudorotation phase; C3′-endo/A ≈ 18°, C2′-endo/B ≈ 162°), `pucker_amplitude_deg`,
`pucker_conformer`, `delta_deg` (C5′–C4′–C3′–O3′, 0–360°), `chi_deg` (glycosidic torsion,
−180–180°). `delta_deg` against `chi_deg` is fig 4b.

**`fig2e_intramolecular_pairs.csv`** — `position_i`, `position_j`, their bases, `pair_type`
(Watson-Crick / G-U wobble / non-canonical), `n_models_with_pair` out of 15 and the same as
`fraction_of_models` (arc width and opacity in fig 2E).

**`fig3_single_strand_fold_clusters.csv`** — clusters at 3 Å RMSD: `n_models`,
`medoid_structure` (the model rendered in fig 3), `dot_bracket` of that medoid (`[ ]` mark
crossing pairs), `wc_pairs`, `gu_pairs`, `mean_pLDDT`, and the consensus over all 15 models.

**`fig4d_groove_width_by_position.csv`** — `probe_position_5to3` 1–25, `minor_groove_width_A`,
`major_groove_width_A`; empty where the partner phosphate does not exist (helix ends).

**Thermodynamics** — sequence-based nearest-neighbour estimates, not derived from the AF3
structures. 150 mM Na⁺, 1 µM strand. The 2′-OMe rows use RNA or RNA:DNA parameters as a proxy
and are estimates; see `REPORT.md` §4 before quoting them.

## Structures

`structures/<key>_seed<N>_model<M>.cif` are the 75 models. `structures/oriented/<key>.pdb` are
the medoid of each ensemble (shown in fig 1), long axis on z, with the strand written in the
segment-ID column: `CAP` = Capture ON, `mCAP` = Capture mON, `SXT` = sxtA4.
