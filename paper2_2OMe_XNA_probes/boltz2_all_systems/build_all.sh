#!/bin/bash
# Rebuild everything downstream of the Boltz-2 predictions, in order.
#
#   ./build_all.sh [run_dir]
#
# run_dir is the --out_dir that run_all.sh wrote to (contains seed1/ seed2/ seed3/); it defaults to
# ./boltz_raw. With no raw output at all, the committed structures/ are used as they are and only
# the measurements, renders and figures are redone. Needs PyMOL (open-source is fine): set
# PYMOL=/path/to/pymol if it is not on PATH.
set -euo pipefail
cd "$(dirname "$0")"
PYMOL=${PYMOL:-pymol}

if [ -n "${1:-}" ] || [ -d boltz_raw ]; then
  rm -rf structures                                # collect.py recreates all of it
  python3 collect.py ${1:+"$1"}                    # raw Boltz output -> structures/<system>/
else
  echo "no raw Boltz output: using the committed structures/"
  rm -rf structures/oriented
fi
(cd analysis && python3 sizes.py && python3 af3_sizes.py && python3 helix25.py && python3 helix12.py && python3 orient.py)
"$PYMOL" -cq pymol/render.py                       # figures/r_*.png and the camera calibration
(cd analysis && python3 fig_structures.py && python3 fig_distributions.py)
echo "built: figures/fig_structures.{png,pdf}  figures/fig_distributions.{png,pdf}"
