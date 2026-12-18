# Boltz-2 models of all 17 systems

Every 12-mer and 25-mer system of the 2′-OMe study — free strands and duplexes; DNA, 2′-OMe, and
the capture probes with only the last five bases modified (LNA "L5", 2′-OMe "m5") — predicted
with one model, measured the same way, and drawn to scale. **Results and caveats:
[`REPORT.md`](REPORT.md).**

| | |
|---|---|
| [`figures/fig_structures.png`](figures/fig_structures.png) (`.pdf`) | Fig. 1: all 17 systems standing on the electrode at one scale; the duplexes superposed, with tip heights and RMSDs |
| [`figures/fig_distributions.png`](figures/fig_distributions.png) (`.pdf`) | Fig. 2: distributions of size over the 15 models of each system, against AlphaFold 3 where it exists |
| [`data_export/`](data_export) | The numbers behind both, as CSV, with a README |

![Fig. 1: all 17 systems standing on the electrode at one scale, with the duplexes superposed](figures/fig_structures.png)

![Fig. 2: distributions of size over the 15 models of each system, against AlphaFold 3 where it exists](figures/fig_distributions.png)

## Why Boltz-2

The AlphaFold Server cannot express the partially modified probes: its LNA list is empty, its
2′-OMe components are allowed only inside an RNA chain, so a chain cannot be DNA at 1–20 and 2′-OMe at
21–25, and it has no way to bond a DNA chain to a modified one. Boltz-2 takes any CCD component per residue, so a chain that is DNA at 1–20 and
LNA or 2′-OMe at 21–25 is one entity in one YAML. Before anything new was believed it was
checked against AF3 on the systems AF3 can do
([`../boltz2_partial_mod_25mer/REPORT.md`](../boltz2_partial_mod_25mer/REPORT.md)): same duplex
geometry to 0.7–1.9 Å. It has one real weakness, the LNA bridge in the L5 duplex (see the report).

## Systems

2′-OMe strands are an `rna` entity with `A2M OMC OMG OMU` at every position (T → U), the same
trick as the AlphaFold Server jobs; the 5′-thiol-C6 linker is not modelled. In the 12-mer duplex
YAMLs chain A is ON1 and chain B is ON2, the thiolated strand.

| Key | Strand(s) | Chemistry |
|---|---|---|
| `ss_ON1`, `ss_ON2` | `GTTTCCACGGGA`, `TCCCGTGGAAAC` | DNA |
| `ss_mON1`, `ss_mON2` | `GUUUCCACGGGA`, `UCCCGUGGAAAC` | 2′-OMe |
| `duplex_ON1_ON2`, `duplex_mON1_ON2`, `duplex_ON1_mON2`, `duplex_mON1_mON2` | the 12-bp duplex, ON1's chemistry first | DNA / 2′-OMe |
| `ss_capture_ON`, `ss_capture_mON` | `ACGCCGTCGCACACGTAGGTGATGT` | DNA, 2′-OMe |
| `ss_capture_L5_ON` | same, nucleotides 21–25 `GATGT` as LNA (`LCG LCA TLN LCG TLN`) | DNA + LNA |
| `ss_capture_m5_ON` | same, nucleotides 21–25 as 2′-OMe (`OMG A2M OMU OMG OMU`) | DNA + 2′-OMe |
| `ss_sxtA4` | `ACATCACCTACGTGTGCGACGGCGT`, the target | DNA |
| `duplex_capture_{ON,mON,L5_ON,m5_ON}_sxtA4` | the probe : sxtA4, 25 bp | as above |

17 systems × 3 seeds × 5 diffusion samples = 255 models; every system has all 15.

## Use it

Four levels, each needing a little more than the last.

### 1. Look (nothing to install)

Open the two figures above, then:

- **Structures.** `structures/<system>/` holds the 15 models of each system with their confidence
  JSON. `structures/oriented/<system>_stand.pdb` holds the same 15 as a multi-model PDB, already
  standing on the surface (y up, lowest atom at y = 0; segid `PROB` is the tethered probe, `PART`
  its partner), model 1 the highest pLDDT. For the overlays of Fig. 1b,c, load the four
  `duplex_capture_*_overlay.pdb` (or the four 12-mer `duplex_*ON*_overlay.pdb`) together into
  PyMOL or ChimeraX.
- **Numbers.** `data_export/` has one row per model; columns are explained in
  [`data_export/README.md`](data_export/README.md).

  ```python
  import pandas as pd
  d = pd.read_csv("data_export/sizes.csv")          # 255 models
  print(d.groupby("label")[["plddt", "dmax", "height", "stack"]].median().round(1))
  ```

### 2. Redraw the figures

```bash
pip install numpy scipy matplotlib pillow           # plus open-source PyMOL: conda install -c conda-forge pymol-open-source
PYMOL=/path/to/pymol ./build_all.sh                 # ~100 s, from the committed structures/
```

That re-measures every model, re-orients, re-renders and redraws. To change a figure, edit
`analysis/fig_structures.py`, `analysis/fig_distributions.py` or `analysis/figstyle.py` (labels,
colours, order) and rerun them from inside `analysis/`; PyMOL is only needed when the renders
themselves change.

### 3. Rerun the predictions

```bash
conda create -n boltz2 python=3.12 && conda activate boltz2 && pip install boltz-community
./run_all.sh                    # ~40 min on an M3 Pro; ~6 GB of weights download on first use
./build_all.sh                  # collect, measure, orient, render, draw
```

Machine settings live in [`env.sh`](env.sh). If `boltz` is not already on `PATH` it activates the
conda environment `boltz2`, and it picks `--accelerator mps` on macOS and `gpu` elsewhere;
override with `BOLTZ_ENV=` and `ACCELERATOR=cpu|gpu|mps`. **Only Apple silicon has been run
here**: an NVIDIA GPU should be faster but is untested. `SEEDS="1" SAMPLES=2 ./run_all.sh` is a
quicker, smaller run. `boltz-community` rather than upstream `boltz` because it adds
`--accelerator mps`. Nucleic-acid-only inputs need no MSA and make no network calls at
prediction time.

### 4. Try your own sequence

Write a YAML (the 17 in `yaml_flat/` are templates; `make_yaml.py` shows how each chemistry is
encoded), e.g. the capture probe with 2′-OMe on only its last three residues, against sxtA4:

```yaml
version: 1
sequences:
  - dna:
      id: A                          # the tethered probe; chain A is what measure_cif.py assumes
      sequence: ACGCCGTCGCACACGTAGGTGATGT
      modifications:
        - position: 23
          ccd: OMU
        - position: 24
          ccd: OMG
        - position: 25
          ccd: OMU
  - dna:
      id: B
      sequence: ACATCACCTACGTGTGCGACGGCGT
```

```bash
./run_one.sh my_probe.yaml runs/my_probe 1 5        # seed 1, 5 samples; 1 sample is a quick look
python3 analysis/measure_cif.py runs/my_probe/boltz_results_my_probe/predictions/my_probe/*.cif
```

`measure_cif.py` applies the study's own definitions of size, standing height and base-pair
stack to any Boltz or AlphaFold 3 mmCIF (its docstring has the conventions, and the flags for
which chain is the probe and for strands with no tether); it reproduces the values in
`data_export/sizes.csv` (checked on all 255 models). Components used here: 2′-OMe `A2M OMC OMG OMU`, LNA `LCA LCG TLN LCC`;
any other residue is its PDB chemical-component code. Three things to know:

- **One system per YAML.** Two chains with the same bases but different modifications in one
  file are silently merged by Boltz (upstream PR #728).
- **A fully 2′-OMe strand is an `rna` entity** (T written as U) with a component at every
  position; a partly modified DNA strand is a `dna` entity with `modifications`, as above.
- **Boltz-2 distorts some modified residues.** See Caveats in the report before reading anything
  into the sugar or the methyl of a modified nucleotide.

The figures are laid out for these 17 systems. Adding a new system to them means editing
`SYSTEMS` in `analysis/geom.py` and the names, colours and order in `analysis/figstyle.py`, and
the layout in `analysis/fig_structures.py`, which is more than a one-line change.

## Things worth a look

None of these is settled. They are the places where the models are surprising, or where two
predictors disagree. Numbers are medians over each system's 15 Boltz-2 models.

1. **Free strands are the weak spot.** Their pLDDT is 52–89 (duplexes 87–98), and AlphaFold 3 and
   Boltz-2 differ by up to 14 Å in standing height on them while agreeing within 3 Å on every
   duplex (`data_export/sizes_af3.csv`; Fig. 2). They even disagree on which free 25-mer probe is
   taller: AlphaFold 3 has DNA 33 Å and 2′-OMe 35 Å, Boltz-2 has DNA 43 Å and 2′-OMe 30 Å.
2. **Free sxtA4 is bimodal.** Thirteen of its 15 models are extended (Dmax 54–59 Å) and two are
   compact (37–39 Å): the widest violin in Fig. 2.
3. **Five modified residues pull the other twenty into A-like sugars, but only in the free
   strand.** In free Capture ON, 0 % of residues 1–20 are C3′-endo (North); in free L5-ON and
   m5-ON it is 95 % and 85 %, though those residues are plain DNA. In the duplexes the body stays
   B-like (DNA 5 %, L5 10 %, m5 25 %). The 12-mer hybrids show the same kind of effect, in the
   duplex this time (one 2′-OMe strand takes 92 % of its DNA partner's sugars North). Real, or an artefact of Boltz-2's modified
   residues on a poorly determined fold (pLDDT 67–79)?
4. **The fully 2′-OMe probe makes a shorter, A-like helix** (83 → 76 Å), and its far end ends up
   rotated 94° relative to the DNA duplex (739° of twist over the 24 steps, against 833°).
   Modifying only the last five bases leaves the size unchanged and the twist 23–28° lower
   (`data_export/helix_25mer.csv`).
5. **"How much shorter" depends on what you measure.** The 12-mer 2′-OMe duplexes have a
   base-pair stack 5–6 Å shorter than DNA (32–33 Å against 38 Å), yet all four fill the same
   40–41 Å envelope, because the terminal phosphate oxygens overhang the shorter stack.
6. **The L5 duplex tail depends on which model you believe.** Boltz-2 tears the LNA bridge
   (O2′–C6′ up to 3.2 Å against 1.42 Å) and puts 24 % of the LNA sugars North; Boltz-1, which
   keeps the bridge intact, puts 100 % there, as LNA must. Overall size is the same either way.
   Boltz-1 models are in [`../boltz2_partial_mod_25mer/structures_boltz1/`](../boltz2_partial_mod_25mer/structures_boltz1).
7. **Do not read the methyl.** Boltz-2's O2′–CH₃ bond is 1.21–1.60 Å in the 2′-OMe models
   (1.41 Å expected), so where a methyl group points carries no information.

## Folder

```
make_yaml.py        writes yaml/ (and the flat copy yaml_flat/ that run_all.sh reads)
env.sh              machine settings for the run scripts: conda environment, accelerator
run_all.sh          Boltz-2 over every system, seeds 1-3 (~14 min per seed on an M3 Pro) -> ./boltz_raw (git-ignored)
run_one.sh          one prediction from any YAML: the way to try your own sequence (-> runs/, git-ignored)
collect.py          raw output -> structures/<system>/<system>_seed<N>_model<M>.cif (+ confidence JSON)
build_all.sh        everything downstream, in order (see "Redraw the figures")
structures/         the 255 models; oriented/ = every model standing on the surface (PDB, segid PROB =
                    probe, PART = partner) and the duplex overlays
analysis/           geom.py (shared frames), sizes.py, measure_cif.py (measure any model), af3_sizes.py,
                    helix25.py, helix12.py, orient.py, cameras.py, figstyle.py, fig_structures.py,
                    fig_distributions.py, summary_tables.py
pymol/render.py     orthographic renders at a fixed 18 px/Å, one camera per row
data_export/        sizes.csv, sizes_af3.csv, helix_25mer.csv, helix_12mer.csv
figures/            the two figures, plus the per-system renders (r_*.png) that Fig. 1 places
```
