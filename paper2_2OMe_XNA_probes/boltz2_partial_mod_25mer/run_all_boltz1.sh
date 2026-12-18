#!/bin/bash
# Boltz-1 on everything: it keeps the LNA bridge intact where Boltz-2 tears it open.
# Usage: ./run_all_boltz1.sh [out_dir]   (default ./boltz1_out)
cd "$(dirname "$0")" || exit 1
OUT=${1:-./boltz1_out}
for y in requested/ss_capture_m5_ON.yaml requested/ss_capture_L5_ON.yaml \
         requested/duplex_capture_m5_ON_sxtA4.yaml requested/duplex_capture_L5_ON_sxtA4.yaml; do
  for s in 1 2 3; do
    echo "=== $y seed $s ==="
    ./run_boltz1.sh "$y" "$OUT/seed$s" "$s" 2>&1 | tail -2
  done
done
for y in calibration/calib_duplex_capture_ON_sxtA4.yaml calibration/calib_duplex_capture_mON_sxtA4.yaml; do
  echo "=== $y seed 1 ==="
  ./run_boltz1.sh "$y" "$OUT/seed1" 1 2>&1 | tail -2
done
