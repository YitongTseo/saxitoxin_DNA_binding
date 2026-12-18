# Data export — Boltz-2 size study

Plain CSV behind `figures/fig_structures` and `fig_distributions`. Regenerate with
`./build_all.sh` (or `cd analysis && python3 sizes.py && python3 af3_sizes.py && python3 helix25.py`).
One row per model; `seed` is 1–3 and `model` 0–4 (the sample's rank within its seed).

| file | rows | contents |
|---|---|---|
| `sizes.csv` | 255 | 17 Boltz-2 systems × 15 models, every size and shape measure below |
| `sizes_af3.csv` | 175 | the same measures on the existing AlphaFold 3 models of 9 of those systems (25 per 12-mer duplex, 15 per 25-mer system), system keys renamed to the Boltz-2 ones; `seed` is 1–5 for the 12-mer duplexes |
| `helix_25mer.csv` | 60 | helical twist and rise of the four 25-mer duplexes (Boltz-2) |
| `helix_12mer.csv` | 160 | the helical, pucker and charge quantities quoted in the 12-mer manuscript text, for the 100 AF3 and the 60 Boltz-2 models of the four 12-bp duplexes (`source` column) |

## `sizes.csv`, `sizes_af3.csv`

All lengths in Å, measured on heavy atoms of the whole complex unless stated.

| column | meaning |
|---|---|
| `system`, `label`, `group` | key (`ss_…` free strand, `duplex_…`), name as printed in the figures, and one of `12-mer single`, `12-mer duplex`, `25-mer single`, `25-mer duplex` |
| `seed`, `model`, `file` | which model this row is |
| `chemistry` | the chemistries present in the complex, read from the residue names: `DNA`, `2'-OMe`, `DNA+2'-OMe`, `DNA+LNA` |
| `n_res`, `plddt` | residues in the complex; mean pLDDT over atoms (0–100) |
| `dmax` | longest atom–atom distance: the largest dimension of the fold |
| `rg` | radius of gyration |
| `rg_P` | radius of gyration over phosphorus atoms only (one point per residue; the definition used in the AF3 capture-probe study) |
| `length`, `width`, `thickness` | extent along the first, second, third principal axis of the atoms |
| `anisotropy` | `length` / `width`: 1 is a ball, large is a rod |
| `height` | standing height on the electrode: extent along "up", where up is the helix axis (duplex) or the vector from the 5′ phosphorus of the probe to the centroid (free strand) |
| `stack` | extent of the C1′ atoms along the same axis. For a duplex it is the length of the base-pair stack and tracks helical rise; it differs from `height` because the terminal phosphate oxygens overhang the ends of an A-form stack |
| `end_to_end` | distance from C1′ of the first to C1′ of the last residue of the probe strand |
| `tail_offset` | 25-mer probes only: distance from the centroid of the C1′ atoms of residues 1–20 to that of residues 21–25 |

The **probe** is the thiolated strand: ON2 / mON2 in the 12-mer duplexes (chain B in the Boltz-2
YAMLs, so `height`, `stack` and `end_to_end` follow chain B there), the capture probe in the
25-mer ones, and the only chain of a free strand. sxtA4 carries no thiol, so for it "up" is its own
long axis and `height` equals `length`. pLDDT is not comparable between AF3 and Boltz-2.

## `helix_25mer.csv`

Same base-pair frames and screw axis as `af3_capture_probe_jobs/analysis/helixutil.py`.

| column | meaning |
|---|---|
| `system`, `seed`, `model` | which model |
| `twist_deg_per_step` | mean rotation about the local helical axis per base-pair step |
| `rise_A` | mean translation along that axis per step (helical rise, not step rise) |
| `total_twist_deg` | sum of the twist over the 24 steps: how far the free end has turned relative to the electrode end |
| `bp_per_turn` | 360 / `twist_deg_per_step` |

## `helix_12mer.csv`

Computed by `af3_duplex_jobs/analysis/duplexutil.py`, strands identified by sequence (AF3 puts the
DNA entity first, so chain letters differ between the two sources). `duplex` uses ON1's chemistry
first, `ON1:mON2` meaning DNA ON1 with 2′-OMe ON2.

| column | meaning |
|---|---|
| `source`, `duplex`, `seed`, `model` | which model |
| `twist_deg`, `helical_rise_A` | mean over the 11 base-pair steps (screw-axis definition) |
| `hollow_core_radius_A` | shortest distance from any base-ring atom to the helical axis |
| `pct_north_ON1`, `pct_north_ON2` | share of the strand's 12 sugars in the C3′-endo sector, P in [270°, 360°) ∪ [0°, 90°) (Altona–Sundaralingam) |
| `median_P_ON1`, `median_P_ON2` | median phase angle of the 12 sugars, a rough guide only (P is circular) |
| `charge_density_e_per_A` | λ = 2e / helical rise: two phosphate charges per base pair |
| `manning_xi`, `condensed_fraction_theta`, `residual_charge_e` | ξ = l_B λ / e with l_B = 7.13 Å; θ = 1 − 1/ξ; residual = −24 (1 − θ) e |
