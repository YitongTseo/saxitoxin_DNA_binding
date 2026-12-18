#!/usr/bin/env python3
"""
Copy Boltz-2 output out of the run directory into structures/<system>/, renamed to the
convention the rest of this repository uses: <system>_seed<N>_model<M>.cif.

  python3 collect.py [run_dir]        default: ./boltz_raw, where run_all.sh writes

run_all.sh predicts a whole directory of YAMLs per seed, so the raw layout is
  <run>/seed<N>/boltz_results_yaml_flat/predictions/<system>/<system>_model_<M>.cif
"""
import os, sys, glob, re, shutil

RUN = sys.argv[1] if len(sys.argv) > 1 else "boltz_raw"


def main():
    pat = os.path.join(RUN, "seed*", "boltz_results_*", "predictions", "*", "*_model_*.cif")
    files = sorted(glob.glob(pat))
    if not files:
        sys.exit(f"no predictions under {RUN}")
    n = 0
    per = {}
    for f in files:
        seed = int(re.search(r"/seed(\d+)/", f).group(1))
        model = int(re.search(r"_model_(\d+)\.cif$", f).group(1))
        system = os.path.basename(os.path.dirname(f))
        dst_dir = os.path.join("structures", system)
        os.makedirs(dst_dir, exist_ok=True)
        shutil.copy(f, os.path.join(dst_dir, f"{system}_seed{seed}_model{model}.cif"))
        conf = os.path.join(os.path.dirname(f),
                            f"confidence_{system}_model_{model}.json")
        if os.path.exists(conf):
            shutil.copy(conf, os.path.join(
                dst_dir, f"{system}_seed{seed}_model{model}_confidence.json"))
        per[system] = per.get(system, 0) + 1
        n += 1
    print(f"copied {n} models into structures/")
    for s in sorted(per):
        print(f"   {s:34s} {per[s]:3d}")
    missing = [s for s, c in per.items() if c != 15]
    if missing:
        print("\nincomplete (expect 15 = 3 seeds x 5 models): " + ", ".join(missing))


if __name__ == "__main__":
    main()
