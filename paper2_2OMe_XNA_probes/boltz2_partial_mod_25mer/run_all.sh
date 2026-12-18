#!/bin/bash
# All remaining systems, 3 seeds each, Boltz-2. Usage: ./run_all.sh [out_dir]   (default ./boltz_out)
cd "$(dirname "$0")" || exit 1
OUT=${1:-./boltz_out}
for y in calibration/calib_duplex_capture_mON_sxtA4.yaml \
         requested/ss_capture_m5_ON.yaml requested/ss_capture_L5_ON.yaml \
         requested/duplex_capture_m5_ON_sxtA4.yaml requested/duplex_capture_L5_ON_sxtA4.yaml; do
  for s in 1 2 3; do
    echo "=== $y seed $s ==="
    ./run.sh "$y" "$OUT/seed$s" "$s" 5 2>&1 | tail -3
  done
done
