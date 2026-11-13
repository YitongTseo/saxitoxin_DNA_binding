#!/bin/sh
# Recreate the unpacked AlphaFold Server output folders from the zips kept in git.
# Only two scripts read them (XNA_AF3_Structures/analysis/ptm_fix.py and
# af3_duplex_jobs/analysis/analyze.py, for the confidence JSONs); everything else works
# from structures/. Run from this folder:  sh unpack_raw.sh
set -e
cd "$(dirname "$0")"

cd XNA_AF3_Structures
for n in 0 1 2; do
  unzip -oq "fold_aptamer_2ome_fully_modified ($n).zip" -d "unz_fold_aptamer_2ome_fully_modified$n"
done
unzip -oq fold_aptamer_dna_unmodified.zip -d unz_fold_aptamer_dna_unmodified
cd ..

mkdir -p af3_duplex_jobs/unz af3_capture_probe_jobs/unz
for z in af3_duplex_jobs/AF3_results/*.zip; do
  unzip -oq "$z" -d "af3_duplex_jobs/unz/$(basename "$z" .zip)"
done

for z in af3_capture_probe_jobs/fold_*.zip; do
  b=$(basename "$z" .zip)
  unzip -oq "$z" -d "af3_capture_probe_jobs/unz/${b#fold_}"
done
echo "unpacked."
