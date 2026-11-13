"""Export the numbers behind figures 5 and 6 as plain CSV, for re-plotting elsewhere.

    cd analysis && python3 export_data.py        ->  ../data_export/*.csv

Everything is recomputed from ../structures/*.cif with the functions the figure scripts use
(cifutil, helices). The figures show the top-ranked model (model 0) of each AF3 job; the
tables hold all five models per job, with a `top_ranked` column to pick out the plotted ones.
Column meanings are documented in ../data_export/README.md.
"""
import os, re, glob, io, itertools, contextlib
import numpy as np, pandas as pd
from cifutil import residues, pseudorotation, pucker_name, chi
from kabsch import kabsch
with contextlib.redirect_stdout(io.StringIO()):        # helices.py prints its tables on import
    from helices import STEMS, COMMON, CANON, load, helical

OUT = '../data_export'
os.makedirs(OUT, exist_ok=True)
SEQ_DNA = 'GGCGGGTTTTGAGGGTCGCATCCCGTGGAAACAGGTTCATTGTTCCCGCC'
STEM = dict(zip(STEMS, ('I', 'II', 'III')))
stem_of = {r: STEM[nm] for nm, st in STEMS.items() for p in st for r in p}


def ident(f):
    b = os.path.basename(f)
    chem, seed, mdl = re.match(r'(DNA|XNA_2OMe)_seed(\d+)_model(\d)\.cif', b).groups()
    dna = chem == 'DNA'
    return dict(aptamer='DNA' if dna else "2'-OMe", af3_job='DNA' if dna else f"2'-OMe seed {seed}",
                seed=int(seed), model=int(mdl), top_ranked=mdl == '0'), b


files = sorted(glob.glob('../structures/*_seed*_model*.cif'))
ref_file = next(f for f in files if os.path.basename(f).startswith('DNA') and f.endswith('_model0.cif'))
ref = residues(ref_file)
allc = lambda R: np.array([R[i]['atoms'][n] for i in sorted(R) for n in COMMON])
c1 = lambda R: np.array([R[i]['atoms']["C1'"] for i in sorted(R)])
ref_c1 = c1(ref); ctr = ref_c1.mean(0); V = np.linalg.svd(ref_c1 - ctr)[2]

per_model, per_res, per_stem, angles, trace = [], [], [], [], []
names = list(STEMS)
for f in files:
    idn, fname = ident(f)
    R = residues(f); S = load(f)
    P = np.array([pseudorotation(R[i]['atoms'])[0] for i in sorted(R)])
    C = c1(R)
    Rm, tr, rmsd = kabsch(allc(R), allc(ref))
    per_model.append(dict(
        idn, structure_file=fname, mean_pLDDT=np.mean([R[i]['plddt'] for i in R]),
        pucker_P_circular_mean_deg=np.degrees(np.angle(np.mean(np.exp(1j * np.radians(P))))) % 360,
        pucker_P_median_deg=np.median(P), percent_north=100 * np.mean((P < 90) | (P > 270)),
        radius_of_gyration_C1prime_A=np.sqrt(((C - C.mean(0)) ** 2).sum(1).mean()),
        end_to_end_distance_A=np.linalg.norm(C[0] - C[-1]),
        global_rmsd_to_DNA_model0_A=rmsd))

    for i in sorted(R):
        r = R[i]; Pi, amp = pseudorotation(r['atoms'])
        per_res.append(dict(idn, position_5to3=i, residue=r['comp'], base=CANON[r['comp']],
                            stem=stem_of.get(i, ''), pLDDT=r['plddt'], pucker_P_deg=Pi,
                            pucker_amplitude_deg=amp, pucker_conformer=pucker_name(Pi),
                            chi_deg=chi(r['atoms'], r['comp'])))

    for nm, st in STEMS.items():
        tw, ri, _, _, sri, bd = helical(S, st)
        res = sorted({x for p in st for x in p})
        Pq = np.array([S[i]['a'][n] for i in res for n in COMMON])
        Q = np.array([load(ref_file)[i]['a'][n] for i in res for n in COMMON])
        per_stem.append(dict(idn, stem=STEM[nm], base_pairs=' '.join(f"{a}:{b}" for a, b in st),
                             n_steps=len(tw), twist_deg=tw.mean(), helical_rise_A=ri.mean(),
                             step_rise_A=sri.mean(), bend_deg=bd.mean(),
                             stem_rmsd_to_DNA_model0_A=kabsch(Pq, Q)[2]))

    for a, b in itertools.combinations(range(3), 2):
        u = helical(S, STEMS[names[a]])[3]; v = helical(S, STEMS[names[b]])[3]
        angles.append(dict(idn, stem_pair=f"{STEM[names[a]]} vs {STEM[names[b]]}",
                           inter_stem_angle_deg=np.degrees(np.arccos(np.clip(abs(np.dot(u, v)), -1, 1)))))

    if idn['top_ranked']:                               # fig 6A: C1' trace in the DNA model's frame
        T = C @ Rm.T + tr
        xy = (T - ctr) @ V[:2].T
        for k, i in enumerate(sorted(R)):
            trace.append(dict(aptamer=idn['aptamer'], af3_job=idn['af3_job'], position_5to3=i,
                              stem=stem_of.get(i, ''), x_A=xy[k, 0], y_A=xy[k, 1]))

strands = pd.DataFrame([
    dict(aptamer='DNA', chemistry='DNA', sequence_5to3=SEQ_DNA, length_nt=50, af3_jobs=1, models_per_job=5),
    dict(aptamer="2'-OMe", chemistry="2'-OMe RNA (all 50 positions)", sequence_5to3=SEQ_DNA.replace('T', 'U'),
         length_nt=50, af3_jobs=3, models_per_job=5)])

tables = {
    'strands.csv': strands,
    'per_model.csv': pd.DataFrame(per_model),
    'fig5a_sugar_pucker_per_residue.csv': pd.DataFrame(per_res),
    'fig5b_helix_per_stem.csv': pd.DataFrame(per_stem),
    'fig6a_backbone_trace_C1prime.csv': pd.DataFrame(trace),
    'fig6b_inter_stem_angles.csv': pd.DataFrame(angles),
}
for name, df in tables.items():
    df.to_csv(f'{OUT}/{name}', index=False, float_format='%.6g')
    print(f"  {name:40s} {df.shape[0]:5d} rows x {df.shape[1]:2d} columns")

pm = tables['per_model.csv']
print()
print(pm[pm.top_ranked][['af3_job', 'mean_pLDDT', 'pucker_P_circular_mean_deg', 'percent_north',
                         'global_rmsd_to_DNA_model0_A']].round(2).to_string(index=False))
ps_ = tables['fig5b_helix_per_stem.csv']
print(ps_[ps_.top_ranked].pivot(index='stem', columns='af3_job', values='helical_rise_A').round(2).to_string())
