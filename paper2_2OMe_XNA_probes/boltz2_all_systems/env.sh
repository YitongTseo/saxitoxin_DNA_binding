# Machine settings shared by the run scripts. Sourced by them, not run by hand.
#
#   BOLTZ_ENV     conda environment that has `boltz` installed            (default: boltz2)
#   ACCELERATOR   gpu | cpu | mps | xpu | tpu, as in `boltz predict --accelerator`
#                 (default: mps on macOS, gpu elsewhere. Only mps has been tested here.)
#
# If `boltz` is already on PATH (you activated your environment, or you are in a container)
# nothing is activated. Otherwise the conda environment above is activated, with conda looked
# for in the usual places.

if ! command -v boltz >/dev/null 2>&1; then
  for _base in "$(conda info --base 2>/dev/null)" /opt/miniconda3 "$HOME/miniconda3" \
               "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/anaconda3" /opt/conda; do
    if [ -n "$_base" ] && [ -f "$_base/etc/profile.d/conda.sh" ]; then
      . "$_base/etc/profile.d/conda.sh"
      conda activate "${BOLTZ_ENV:-boltz2}" 2>/dev/null && break
    fi
  done
  unset _base
fi
if ! command -v boltz >/dev/null 2>&1; then
  echo "boltz not found. Install it (README, 'Rerun the predictions') or set BOLTZ_ENV." >&2
  return 1 2>/dev/null || exit 1
fi
if [ -z "${ACCELERATOR:-}" ]; then
  if [ "$(uname)" = Darwin ]; then ACCELERATOR=mps; else ACCELERATOR=gpu; fi
fi
export PYTORCH_ENABLE_MPS_FALLBACK=1      # a few ops are missing on Apple's GPU backend; harmless elsewhere
