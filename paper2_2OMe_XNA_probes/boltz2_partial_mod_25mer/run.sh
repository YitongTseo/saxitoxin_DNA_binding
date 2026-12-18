#!/bin/bash
# Usage: ./run.sh <yaml> <out_dir> <seed> [diffusion_samples]
# Machine settings (conda env, accelerator) come from ../boltz2_all_systems/env.sh
. "$(cd "$(dirname "$0")" && pwd)/../boltz2_all_systems/env.sh" || exit 1
boltz predict "$1" --out_dir "$2" --seed "${3:-1}" \
  --diffusion_samples "${4:-5}" --accelerator "$ACCELERATOR" --use_potentials \
  --output_format mmcif --no_write_full_pae --no_write_full_pde
