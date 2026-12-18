#!/bin/bash
# Usage: ./run_boltz1.sh <yaml> <out_dir> [seed]
# Cross-check with Boltz-1: upstream issue #518 reports the modified-residue geometry problem
# as specific to Boltz-2's residue-level tokenization, so Boltz-1 is the control.
# Machine settings (conda env, accelerator) come from ../boltz2_all_systems/env.sh
. "$(cd "$(dirname "$0")" && pwd)/../boltz2_all_systems/env.sh" || exit 1
boltz predict "$1" --out_dir "$2" --seed "${3:-1}" --diffusion_samples 5 \
  --model boltz1 --accelerator "$ACCELERATOR" --use_potentials \
  --output_format mmcif --no_write_full_pae --no_write_full_pde
