#!/bin/bash
# One Boltz-2 prediction: a single system, or a whole folder of YAMLs, with the settings of the study.
#
#   ./run_one.sh <yaml-or-folder> [out_dir] [seed] [diffusion_samples]
#   ./run_one.sh yaml_flat/duplex_capture_m5_ON_sxtA4.yaml runs/m5 1 5
#   ./run_one.sh my_strand.yaml runs/mine 1 1          # 1 sample: a quick look
#
# Output: <out_dir>/boltz_results_<name>/predictions/<name>/<name>_model_<k>.cif, with a
# confidence_<name>_model_<k>.json beside each. Measure a model with
# `python3 analysis/measure_cif.py <cif>`. Machine settings (conda env, accelerator): see env.sh.
[ -n "$1" ] || { awk 'NR > 1 && /^#/ { sub(/^# ?/, ""); print; next } NR > 1 { exit }' "$0"; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/env.sh" || exit 1
boltz predict "$1" --out_dir "${2:-runs}" --seed "${3:-1}" --diffusion_samples "${4:-5}" \
  --accelerator "$ACCELERATOR" --use_potentials --output_format mmcif \
  --no_write_full_pae --no_write_full_pde
