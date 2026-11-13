# Saxitoxin DNA Binding

Computational work on DNA aptamers and oligonucleotide probes for saxitoxin sensing. The
repository holds the modelling for two papers:

| | Where | Status |
|---|---|---|
| **Paper 1** — structure prediction and docking of saxitoxin to the M30-f aptamer variants | this folder (everything except `paper2_2OMe_XNA_probes/`) | published |
| **Paper 2** — 2′-O-methyl (XNA) versions of the probes, AlphaFold 3 structures | [`paper2_2OMe_XNA_probes/`](paper2_2OMe_XNA_probes) | in preparation |

## Paper 1

> T. Liu, B. Zhu, Y. Tseo, J. R. D. Hervey, J. Travas-Sejdic.
> **A practical electrochemical aptasensor platform via a label-free strand-displacement
> strategy for saxitoxin detection in real samples.**
> *Biosensors and Bioelectronics* (2026), 119435.
> [doi:10.1016/j.bios.2026.119435](https://doi.org/10.1016/j.bios.2026.119435) ·
> [ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0956566326010687)

If you use these structures or energies, please cite the article above.

### Contents

| Path | What it is |
|---|---|
| `Alphafold-3_folds/` | AlphaFold 3 folds of the four aptamers, three runs each |
| `BOLTZ-2_folds/` | Boltz-2 folds of the four aptamers |
| `HADDOCK_results/` | HADDOCK docking of saxitoxin to the predicted aptamer structures |
| `HADDOCK_Results_Analysis.ipynb` | Energy analysis of the docking runs; writes the CSV and box-plot files below |
| `Energies.csv` | Interaction energies of the docked structures |
| `HADDOCK_results_Energy_Summary_Stats.csv`, `HADDOCK_results_Energy_PValues.csv`, `HADDOCK_results_Significant_PValues.csv` | Summary statistics and pairwise tests |
| `HADDOCK_results_4_Energy_BoxPlots.{png,pdf}`, `Interaction_Energies.{png,pdf,ai}` | Figures |
| `representational_pdb_structures/` | Representative docked structures |
| `beautify_dna_publication.py` | PyMOL styling script for the structure figures |
| `saxitoxin_clean.pdb` | Saxitoxin ligand used for docking |

### Sequences
Original M30-f (Apt)
`TTGAGGGTCGCATCCCGTGGAAACAGGTTCATTG`

Terminal hairpin-modified M30-f (TH-Apt)
`GGCGGGTTTTGAGGGTCGCATCCCGTGGAAACAGGTTCATTGTTCCCGCC`

4 bases mismatched-modified M30-f (4 MM-TH-Apt)
`GGCGGGTTTTGATTTTCGCATCCCGTGGAAACAGGTTTATTGTTCCCGCC`

Scrambled-modified M30-f (Scr-TH-Apt)
`TTCTCGCAGCCAGATCTGGCCAGGTTGTTACAGCGGAGGTGCTTGGCGTC`

### Binding Motifs
`TCGCATCCCGTGGAA` (for original, terminal, 4 base mismatched)

`CTGGCCAGGTTGTTA` (for scrambled)

### Ligand of Interest
Saxitoxin: https://www.rcsb.org/ligand/9SL

### Conditions
Buffer: 10 mM Tris, 140 mM NaCl, 2.7 mM KCl, 8.1 mM Na₂HPO₄, and 1.76 mM KH₂PO₄ (pH 7.4).
Temperature: 25 degrees.

## Paper 2

AlphaFold 3 models of the 2′-O-methyl versions of the aptamer, the ON1 : ON2 duplex and the
sxtA4 capture probe, with figures and the data behind them as CSV. See
[`paper2_2OMe_XNA_probes/README.md`](paper2_2OMe_XNA_probes/README.md).
