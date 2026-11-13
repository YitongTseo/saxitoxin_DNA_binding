# Data export — 50-nt aptamer, DNA vs fully 2′-O-methyl

Plain CSV behind `figures/fig5_pucker_and_rise` and `fig6_fold_comparison`. Regenerate with
`cd analysis && python3 export_data.py`.

Four AF3 jobs of the same 50-nt sequence: one as DNA, three as fully 2′-O-methyl RNA (seeds 1,
2, 3). Each job returns five ranked models, so 20 structures in `structures/`.

Every table carries `aptamer` (DNA / 2'-OMe), `af3_job`, `seed`, `model` (0–4) and
`top_ranked`. **The figures show only the top-ranked model of each job** — filter on
`top_ranked == True` to reproduce them; the other rows show the spread within a job.

| file | rows | feeds | contents |
|---|---|---|---|
| `strands.csv` | 2 | — | the two sequences |
| `per_model.csv` | 20 | report §1–2 | one row per structure |
| `fig5a_sugar_pucker_per_residue.csv` | 1000 | fig 5A | one row per nucleotide per structure |
| `fig5b_helix_per_stem.csv` | 60 | fig 5B | helical parameters of the three stems |
| `fig6a_backbone_trace_C1prime.csv` | 200 | fig 6A | superimposed backbone traces, top-ranked models |
| `fig6b_inter_stem_angles.csv` | 60 | fig 6B | angles between the stem axes |

## Columns

**`per_model.csv`** — `mean_pLDDT`; `pucker_P_circular_mean_deg`, `pucker_P_median_deg`,
`percent_north` (share of sugars with P < 90° or > 270°); `radius_of_gyration_C1prime_A`;
`end_to_end_distance_A`; `global_rmsd_to_DNA_model0_A` (after superposition on the 450
backbone/sugar atoms common to both chemistries).

**`fig5a_sugar_pucker_per_residue.csv`** — `position_5to3` (1–50), `residue` (PDB component),
`base`, `stem` (I / II / III, empty outside the stems), `pLDDT`, `pucker_P_deg`
(pseudorotation phase; C3′-endo/A ≈ 18°, C2′-endo/B ≈ 162°), `pucker_amplitude_deg`,
`pucker_conformer`, `chi_deg`.

**`fig5b_helix_per_stem.csv`** — `stem`, `base_pairs` (e.g. `1:50 2:49 …`), `n_steps`, then
means over the steps of that stem: `twist_deg`, `helical_rise_A` (along the screw axis; the
plotted value, A-form 2.6 / B-form 3.4 Å), `step_rise_A`, `bend_deg`; and
`stem_rmsd_to_DNA_model0_A` (that stem alone superimposed on the DNA model).

**`fig6a_backbone_trace_C1prime.csv`** — C1′ of each residue after superposition on the DNA
model, projected onto the DNA model's two principal axes: `x_A`, `y_A`. Plot y against x,
one line per `af3_job`.

**`fig6b_inter_stem_angles.csv`** — `stem_pair` (I vs II, I vs III, II vs III),
`inter_stem_angle_deg`.

These are low-confidence models (pLDDT ≈ 55); see the caveats in `REPORT.md`.
