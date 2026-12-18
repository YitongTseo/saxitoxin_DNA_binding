#!/bin/bash
# Every system x seeds 1-3, Boltz-2, 5 diffusion samples each (17 systems -> 255 models).
#
#   ./run_all.sh [out_dir]                   default ./boltz_raw (git-ignored); collect.py and
#                                            build_all.sh read it from there
#   SEEDS="1" SAMPLES=2 ./run_all.sh /tmp/q  a quicker, smaller run
#   ACCELERATOR=gpu BOLTZ_ENV=myenv ./run_all.sh   another machine; see env.sh
#
# One `boltz predict` call per SEED over the whole directory of YAMLs, not one call per job:
# boltz reloads the 2.3 GB checkpoint on every invocation, so per-job calls spend most of
# their time loading the model. Directory mode amortises that over all 17 systems.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/env.sh" || exit 1
OUT=$(mkdir -p "${1:-$HERE/boltz_raw}" && cd "${1:-$HERE/boltz_raw}" && pwd)
cd "$HERE" || exit 1
[ -d yaml_flat ] || python3 make_yaml.py
for s in ${SEEDS:-1 2 3}; do
  echo "=== seed $s : all systems ==="
  boltz predict yaml_flat --out_dir "$OUT/seed$s" --seed "$s" --diffusion_samples "${SAMPLES:-5}" \
    --accelerator "$ACCELERATOR" --use_potentials --output_format mmcif \
    --no_write_full_pae --no_write_full_pde --skip_bad_inputs
done
echo ALL_DONE
