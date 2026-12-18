#!/usr/bin/env python3
"""Markdown tables for REPORT.md, straight from data_export/sizes.csv and sizes_af3.csv.
Run from inside analysis/:   python3 summary_tables.py"""
import csv, collections
import numpy as np
from geom import SYSTEMS

def load(name):
    d = collections.defaultdict(list)
    try:
        for r in csv.DictReader(open(f"../data_export/{name}")):
            d[r["system"]].append(r)
    except FileNotFoundError:
        pass
    return d

B, A = load("sizes.csv"), load("sizes_af3.csv")

def vals(d, k, m):
    v = np.array([float(r[m]) for r in d[k] if r[m] not in ("", "nan")], float)
    return v

def med(d, k, m):
    v = vals(d, k, m)
    return float(np.median(v)) if len(v) else float("nan")

def cell(d, k, m, fmt="{:.1f}", rng=False):
    v = vals(d, k, m)
    if not len(v):
        return "—"
    s = fmt.format(np.median(v))
    return f"{s} ({fmt.format(v.min())}–{fmt.format(v.max())})" if rng else s

GROUPS = [("25-mer duplexes", "25-mer duplex"), ("25-mer free strands", "25-mer single"),
          ("12-mer duplexes", "12-mer duplex"), ("12-mer free strands", "12-mer single")]
print("### Sizes, median (min–max) over the 15 Boltz-2 models of each system, in Å\n")
print("| system | Dmax | Rg | standing height | base-pair stack (C1′) | 5′→3′ distance | pLDDT |")
print("|---|---|---|---|---|---|---|")
for title, g in GROUPS:
    print(f"| **{title}** | | | | | | |")
    for k, label, gg in SYSTEMS:
        if gg != g:
            continue
        stack = cell(B, k, "stack", rng=True) if "duplex" in g else "—"
        print(f"| {label} | {cell(B,k,'dmax',rng=True)} | {cell(B,k,'rg',rng=True)} | "
              f"{cell(B,k,'height',rng=True)} | {stack} | {cell(B,k,'end_to_end',rng=True)} | "
              f"{cell(B,k,'plddt','{:.0f}')} |")
print("\n### Boltz-2 against AlphaFold 3, same metrics, median over models (AF3 first)\n")
print("| system | AF3 models | Dmax | Rg | standing height | stack | 5′→3′ distance |")
print("|---|---|---|---|---|---|---|")
for k, label, g in SYSTEMS:
    if k not in A:
        continue
    f = lambda m: f"{med(A,k,m):.1f} / {med(B,k,m):.1f}"
    stack = f("stack") if "duplex" in g else "—"
    print(f"| {label} | {len(A[k])} | {f('dmax')} | {f('rg')} | {f('height')} | {stack} | {f('end_to_end')} |")
