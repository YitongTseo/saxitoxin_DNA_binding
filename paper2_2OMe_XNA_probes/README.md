# Paper 2 — 2′-O-methyl (XNA) probes: AlphaFold 3 structures

Structural modelling for the follow-up study: what changes when the DNA oligonucleotides of the
sensor are replaced by fully 2′-O-methyl RNA ("XNA", "m" prefix). Everything here is separate
from the published aptasensor work in the repository root.

The first four folders below are AlphaFold 3 (AlphaFold Server) predictions; the two `boltz2_*`
folders are Boltz-2 predictions run locally, for the chimeric probes the server cannot express
and for a like-for-like size comparison of every system. 2′-O-methyl strands were
submitted as RNA with a 2′-O-methyl CCD component at every position (`A2M`, `OMC`, `OMG`,
`OMU`), so T becomes U. The 5′-thiol-C6 surface linker is not modelled.

## The studies

| Folder | System | Structures | Start with |
|---|---|---|---|
| [`XNA_AF3_Structures/`](XNA_AF3_Structures) | The 50-nt saxitoxin aptamer (TH-Apt) as DNA and as fully 2′-OMe RNA | 4 jobs × 5 models | [`REPORT.md`](XNA_AF3_Structures/REPORT.md) |
| [`af3_duplex_jobs/`](af3_duplex_jobs) | The 12-bp ON1 : ON2 duplex in all four backbone combinations | 4 duplexes × 5 seeds × 5 models | [`REPORT.md`](af3_duplex_jobs/REPORT.md), [`REPORT_thermo_hydro.md`](af3_duplex_jobs/REPORT_thermo_hydro.md) |
| [`af3_capture_probe_jobs/`](af3_capture_probe_jobs) | The 25-nt sxtA4 capture probe (DNA and 2′-OMe), the sxtA4 target, and their duplexes | 5 systems × 3 seeds × 5 models | [`REPORT.md`](af3_capture_probe_jobs/REPORT.md) |
| [`af3_partial_mod_25mer_jobs/`](af3_partial_mod_25mer_jobs) | Capture probes with only the 3′-terminal five bases modified, as LNA or 2′-OMe, free and with sxtA4 | 4 systems, jobs written for local AF3, **not yet run** | [`README.md`](af3_partial_mod_25mer_jobs/README.md) |
| [`boltz2_all_systems/`](boltz2_all_systems) | **Every system** — 12-mer and 25-mer, free strands and duplexes, including the L5 / m5 probes — with one model, measured and drawn to scale (size, standing height, relative positions, overlays) | 17 systems × 3 seeds × 5 models (Boltz-2) | [`REPORT.md`](boltz2_all_systems/REPORT.md) |
| [`boltz2_partial_mod_25mer/`](boltz2_partial_mod_25mer) | Validation behind the above: Boltz-2 against AF3, chemistry checks on the LNA / 2′-OMe residues, and a Boltz-1 control for the L5 duplex | 6 systems | [`REPORT.md`](boltz2_partial_mod_25mer/REPORT.md) |

## Strands

| Name | Sequence (5′→3′) | Chemistry | Studied in |
|---|---|---|---|
| ON1 | `GTTTCCACGGGA` | DNA | `af3_duplex_jobs` |
| ON2 | `TCCCGTGGAAAC` (5′-thiol-C6 in the assay) | DNA | `af3_duplex_jobs` |
| mON1 | `GUUUCCACGGGA` | 2′-OMe | `af3_duplex_jobs` |
| mON2 | `UCCCGUGGAAAC` (5′-thiol-C6 in the assay) | 2′-OMe | `af3_duplex_jobs` |
| Capture ON | `ACGCCGTCGCACACGTAGGTGATGT` (5′-thiol-C6 in the assay) | DNA | `af3_capture_probe_jobs` |
| Capture mON | `ACGCCGUCGCACACGUAGGUGAUGU` (5′-thiol-C6 in the assay) | 2′-OMe | `af3_capture_probe_jobs` |
| Capture L5-ON | `ACGCCGTCGCACACGTAGGTGATGT` (5′-thiol-C6 in the assay) | DNA 1–20 + LNA 21–25 | `af3_partial_mod_25mer_jobs` |
| Capture m5-ON | `ACGCCGTCGCACACGTAGGTGATGT` (5′-thiol-C6 in the assay) | DNA 1–20 + 2′-OMe 21–25 | `af3_partial_mod_25mer_jobs` |
| sxtA4 | `ACATCACCTACGTGTGCGACGGCGT` | DNA | `af3_capture_probe_jobs`, `af3_partial_mod_25mer_jobs` |
| TH-Apt | `GGCGGGTTTTGAGGGTCGCATCCCGTGGAAACAGGTTCATTGTTCCCGCC` | DNA and 2′-OMe | `XNA_AF3_Structures` |

ON2 is positions 21–32 of TH-Apt; ON1 is its complement. The four ON1 : ON2 duplexes are
**ON1 : ON2** (DNA : DNA), **mON1 : ON2** (2′-OMe : DNA), **ON1 : mON2** (DNA : 2′-OMe) and
**mON1 : mON2** (2′-OMe : 2′-OMe). Older file names use the keys `DNA-DNA`, `XNA-DNA`,
`DNA-XNA`, `XNA-XNA` for the same four, ON1's chemistry first.

Every strand in the table is also modelled in `boltz2_all_systems`, together with the four
12-mer single strands, which the AlphaFold Server jobs in
[`af3_duplex_jobs/`](af3_duplex_jobs) (`all_four_single_strands_5reps_seeds-1-2-3-4-5.json`)
are ready to produce as well.

## Layout of each study folder

```
*.json, make_af3_jobs.py    AlphaFold Server job files and the script that writes them
*.zip                       raw AlphaFold Server output
structures/                 every model as mmCIF, renamed <system>_seed<N>_model<M>.cif
structures/oriented/        the models shown in the figures, as PDB, strand name in the segi column
analysis/                   Python analysis and figure scripts (run from inside analysis/)
pymol/                      PyMOL scripts for the structure renders
figures/                    figures as PNG and vector PDF
data_export/                the numbers behind the figures as CSV, with a README per folder
REPORT.md                   what was done, the results, and the caveats
```

## Data for re-plotting

Each study has a `data_export/` folder of plain CSV files and a `README.md` that says which
figure panel each file feeds and what every column means:

- [`af3_duplex_jobs/data_export/`](af3_duplex_jobs/data_export)
- [`af3_capture_probe_jobs/data_export/`](af3_capture_probe_jobs/data_export)
- [`XNA_AF3_Structures/data_export/`](XNA_AF3_Structures/data_export)

They are written by `analysis/export_data.py` in each folder, which recomputes the values from
the structures with the same code the figures use.

## Reproducing

```bash
cd af3_duplex_jobs/analysis
python3 orient_for_pymol.py                                        # picks and orients the displayed models
(cd .. && /opt/miniconda3/envs/pymol-os/bin/pymol -cq pymol/render_panels.pml)   # structure renders
python3 fig1_pymol.py; python3 fig2_pub.py; python3 fig3_thermo_hydro.py
python3 export_data.py
```

The capture-probe folder works the same way (`analyze.py` → `thermo25.py` →
`orient_for_pymol.py` → PyMOL → `fig*.py` → `export_data.py`). Requirements: Python 3 with
numpy, scipy, pandas, matplotlib, Pillow and ViennaRNA; open-source PyMOL for the renders
(`conda create -n pymol-os -c conda-forge pymol-open-source python=3.11`). The `.pml` files
`cd` to an absolute path on the original machine — edit that line if the repository lives
elsewhere.

The unpacked AlphaFold Server folders (`unz*/`) are not in git because they duplicate the
zips; `sh unpack_raw.sh` recreates them. Only the two scripts that read the confidence JSONs
need them.

## Caveats that apply throughout

- AlphaFold 3 has no energy function. pLDDT is geometric confidence, not stability, and pTM /
  ipTM are not comparable between DNA and 2′-OMe jobs. ΔG and Tm in the reports come from
  nearest-neighbour thermodynamics on the sequence, and are estimates for the 2′-OMe strands.
- AF3 probably over-idealises DNA : 2′-OMe hybrids towards full A-form.
- T→U in the 2′-OMe strands also removes the thymine 5-methyl group.
- The partially modified probes cannot be submitted to the AlphaFold Server at all: it allows no
  LNA component, and its 2′-OMe components only inside an RNA chain. Those jobs are written for
  the local open-source AlphaFold 3 — see
  [`af3_partial_mod_25mer_jobs/README.md`](af3_partial_mod_25mer_jobs/README.md) — and were run in
  Boltz-2 instead. Boltz-2 reproduces the AF3 duplexes (sizes agree to within 3 Å), but it
  stretches the LNA bridge in the L5-ON : sxtA4 duplex (up to 3.2 Å against 1.42 Å); use the Boltz-1
  models of that one system ([`boltz2_partial_mod_25mer/REPORT.md`](boltz2_partial_mod_25mer/REPORT.md)).
- Free single strands get low confidence in every model (median Boltz-2 pLDDT 52–89 per system) and the two
  predictors disagree on their size by up to 14 Å: read them as "compact, not extended", not as a
  structure.
