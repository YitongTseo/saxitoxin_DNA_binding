"""Export the numbers behind figures 1-3 as plain CSV, for re-plotting elsewhere.

    cd analysis && python3 export_data.py        ->  ../data_export/*.csv

Everything is recomputed from ../structures/*.cif with the same functions the figure
scripts use (duplexutil, thermo, hydro), so the tables cannot drift from the figures.
Column meanings are documented in ../data_export/README.md.
"""
import os, re, glob, itertools, collections
import numpy as np, pandas as pd
import duplexutil as du
import thermo as th
import pubstyle as ps
from cifutil import pseudorotation, pucker_name, chi
from kabsch import kabsch

OUT = '../data_export'
os.makedirs(OUT, exist_ok=True)
LB = 7.13                                   # Bjerrum length, water, 25 C (angstrom)
NA, CT, TA = 0.150, 2e-6, 25.0              # thermodynamics conditions, as in fig 3
CHEM = {'DNA-DNA': ('DNA', 'DNA'), 'XNA-DNA': ("2'-OMe", 'DNA'),
        'DNA-XNA': ('DNA', "2'-OMe"), 'XNA-XNA': ("2'-OMe", "2'-OMe")}
WC = {('G', 'C'): [("N1", "N3"), ("N2", "O2"), ("O6", "N4")],
      ('A', 'T'): [("N1", "N3"), ("N6", "O4")], ('A', 'U'): [("N1", "N3"), ("N6", "O4")]}
COMMON = ["P", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C1'", "C2'"]


def ident(sc):
    """Identifier columns shared by every table."""
    a, b = ps.STRANDS[sc]
    return dict(duplex=f"{a}:{b}", backbone=f"{CHEM[sc][0]}:{CHEM[sc][1]}")


def wc_formed(D, i, j):
    """Is ON1 position i Watson-Crick paired to ON2 position j? (>= 2 H-bonds < 3.4 A)"""
    A, B = D['ON1'][i], D['ON2'][j]
    bA, bB = du.CANON[A['comp']], du.CANON[B['comp']]
    key = (bA, bB) if (bA, bB) in WC else ((bB, bA) if (bB, bA) in WC else None)
    if key is None:
        return False
    got = 0
    for x, y in WC[key]:
        p, q = (x, y) if (bA, bB) == key else (y, x)
        if p in A['atoms'] and q in B['atoms'] and np.linalg.norm(A['atoms'][p] - B['atoms'][q]) < 3.4:
            got += 1
    return got >= 2


def hollow_core(D):
    c, z, _ = du.helix_axis(D)
    B = np.array([D[s][i]['atoms'][a] for s in ('ON1', 'ON2') for i in sorted(D[s])
                  for a in du.RING[du.CANON[D[s][i]['comp']]] if a in D[s][i]['atoms']])
    w = B - c
    return float(np.linalg.norm(w - np.outer(w @ z, z), axis=1).min())


files = sorted(glob.glob('../structures/*_seed*_model*.cif'))
per_model, per_res, per_step, coords = [], [], [], {}
for f in files:
    sc, seed, mdl = re.match(r'(.+?)_seed(\d+)_model(\d)\.cif', os.path.basename(f)).groups()
    D, chem = du.load(f)
    idn = dict(ident(sc), seed=int(seed), model=int(mdl))
    names = dict(zip(('ON1', 'ON2'), ps.STRANDS[sc]))

    tw, hr, sr, bd = du.helical(D)
    rise = float(hr.mean())
    lam = 2.0 / rise                                  # two phosphates per rise
    xi = LB * lam
    theta = 1 - 1 / xi
    pl = [D[s][i]['plddt'] for s in ('ON1', 'ON2') for i in D[s]]
    per_model.append(dict(
        idn, structure_file=os.path.basename(f),
        mean_pLDDT=np.mean(pl), wc_pairs_formed=sum(wc_formed(D, i, j) for i, j in du.PAIRS),
        twist_deg=tw.mean(), helical_rise_A=rise, step_rise_A=sr.mean(), bend_deg=bd.mean(),
        bp_per_turn=360 / tw.mean(), hollow_core_radius_A=hollow_core(D),
        helix_length_12bp_A=12 * rise, charge_density_e_per_A=lam, manning_xi=xi,
        condensed_fraction_theta=theta, residual_charge_e=-24 * (1 - theta)))

    for k in range(len(tw)):
        i = du.PAIRS[k][0]
        step = du.CANON[D['ON1'][i]['comp']] + du.CANON[D['ON1'][i + 1]['comp']]
        per_step.append(dict(idn, step=k + 1, ON1_step_5to3=step, twist_deg=tw[k],
                             helical_rise_A=hr[k], step_rise_A=sr[k], bend_deg=bd[k]))

    for s in ('ON1', 'ON2'):
        for i in sorted(D[s]):
            r = D[s][i]
            P, amp = pseudorotation(r['atoms'])
            partner = (i, 13 - i) if s == 'ON1' else (13 - i, i)
            per_res.append(dict(
                idn, strand=names[s], strand_chemistry=chem[s], position_5to3=i,
                residue=r['comp'], base=du.CANON[r['comp']], pLDDT=r['plddt'],
                pucker_P_deg=P, pucker_amplitude_deg=amp, pucker_conformer=pucker_name(P),
                pucker_family='North (A-like)' if (P < 90 or P > 270) else 'South (B-like)',
                chi_deg=chi(r['atoms'], r['comp']), wc_paired=wc_formed(D, *partner)))

    coords[f] = (sc, np.array([D[s][i]['atoms'][n] for s in ('ON1', 'ON2')
                               for i in sorted(D[s]) for n in COMMON]))

per_model = pd.DataFrame(per_model)
per_res = pd.DataFrame(per_res)
per_step = pd.DataFrame(per_step)

# ------------------------------------------------------------------ summary (mean, sd, n)
ORDER = [ident(sc)['duplex'] for sc in ps.GROUPS]
num = [c for c in per_model.columns if c not in ('duplex', 'backbone', 'seed', 'model', 'structure_file')]
g = per_model.groupby(['duplex', 'backbone'], sort=False)[num]
summary = pd.concat({'mean': g.mean(), 'sd': g.std(ddof=0)}, axis=1)
summary.columns = [f"{c}_{stat}" for stat, c in summary.columns]
summary = summary[[f"{c}_{s}" for c in num for s in ('mean', 'sd')]]
summary.insert(0, 'n_models', g.size())
summary = summary.reset_index()

puck = []                                              # per-strand pucker summary (fig 2a)
for (dup, bb, strand, ch), d in per_res.groupby(['duplex', 'backbone', 'strand', 'strand_chemistry'], sort=False):
    P = d['pucker_P_deg'].to_numpy()
    puck.append(dict(duplex=dup, backbone=bb, strand=strand, strand_chemistry=ch, n_residues=len(P),
                     pucker_P_circular_mean_deg=np.degrees(np.angle(np.mean(np.exp(1j * np.radians(P))))) % 360,
                     pucker_P_median_deg=np.median(P),
                     percent_north=100 * np.mean((P < 90) | (P > 270)),
                     mean_pLDDT=d['pLDDT'].mean()))
puck = pd.DataFrame(puck)

# ------------------------------------------------------------------ RMSD between ensembles
rows = []
F = list(coords)
for a, b in itertools.combinations_with_replacement(ps.GROUPS, 2):
    fa = [f for f in F if coords[f][0] == a]
    fb = [f for f in F if coords[f][0] == b]
    pairs = itertools.combinations(fa, 2) if a == b else itertools.product(fa, fb)
    v = [kabsch(coords[x][1], coords[y][1])[2] for x, y in pairs]
    for p, q in ((a, b), (b, a)) if a != b else ((a, b),):
        rows.append(dict(duplex_a=ident(p)['duplex'], duplex_b=ident(q)['duplex'],
                         rmsd_mean_A=np.mean(v), rmsd_sd_A=np.std(v), rmsd_min_A=np.min(v),
                         rmsd_max_A=np.max(v), n_pairs=len(v)))
rmsd = pd.DataFrame(rows)

# ------------------------------------------------------------------ thermodynamics (fig 3a, b)
SRC = {'DNA-DNA': 'SantaLucia 1998 unified NN + Owczarzy 2004 salt correction (trusted)',
       'XNA-DNA': "Sugimoto 1995 RNA:DNA hybrid NN + 2'-OMe / T->U increments (estimate)",
       'DNA-XNA': "Sugimoto 1995 RNA:DNA hybrid NN + 2'-OMe / T->U increments (estimate)",
       'XNA-XNA': "Xia 1998 RNA:RNA NN + 2'-OMe / T->U increments (estimate)"}
T_C = np.round(np.arange(5, 95.01, 0.5), 2)
thermo, melt = [], {'temperature_C': T_C}
for sc in ps.GROUPS:
    r = {b: th.analyse(sc, NA, CT, TA, b) for b in ('low', 'best', 'high')}
    thermo.append(dict(
        ident(sc), dH_kcal_per_mol=r['best']['dH'], dS_cal_per_mol_K=r['best']['dS'],
        dG37_kcal_per_mol=r['best']['dG37'], dG37_low=min(r['low']['dG37'], r['high']['dG37']),
        dG37_high=max(r['low']['dG37'], r['high']['dG37']),
        dG25_kcal_per_mol=r['best']['dG_assay'], Tm_C=r['best']['tm_C'],
        Tm_low_C=r['low']['tm_C'], Tm_high_C=r['high']['tm_C'], Kd_25C_M=r['best']['Kd_assay'],
        fraction_hybridised_25C=r['best']['f_duplex'], parameter_source=SRC[sc]))
    for b in ('best', 'low', 'high'):
        melt[f"{ident(sc)['duplex']}_{b}"] = th.melting_curve(r[b], CT, T_C)
thermo = pd.DataFrame(thermo)
melt = pd.DataFrame(melt)

# ------------------------------------------------------------------ hydrodynamics (fig 3c)
hydro = None
if os.path.exists('_cache_hydro.npy'):
    H = np.load('_cache_hydro.npy', allow_pickle=True).item()
    rows = []
    for sc in ps.GROUPS:
        s, c = H[sc]['shell'], H[sc]['cyl']
        rows.append(dict(
            ident(sc), n_models_shell=H[sc]['n_shell'], n_models_cylinder=H[sc]['n'],
            Dt_shell_1e6_cm2_per_s=s['Dt'][0] * 1e10, Dt_shell_sd=s['Dt'][1] * 1e10,
            Dt_relative_to_ON1_ON2=s['Dt'][0] / H['DNA-DNA']['shell']['Dt'][0] - 1,
            D20w_1e6_cm2_per_s=s['D20'][0] * 1e10, tau_c_ns=s['tau_c'][0] * 1e9,
            Dr_perp_1e6_per_s=s['Dr_perp'][0] / 1e6, Dr_par_1e6_per_s=s['Dr_par'][0] / 1e6,
            stokes_radius_A=s['Rh'][0] * 1e10, s20w_svedberg=s['s'][0],
            Dt_cylinder_1e6_cm2_per_s=c['Dt'][0] * 1e10, Dt_cylinder_sd=c['Dt'][1] * 1e10,
            hydrated_length_A=c['L'][0] * 1e10, hydrated_diameter_A=c['d'][0] * 1e10,
            radius_of_gyration_A=c['Rg'][0] * 1e10, molecular_weight_Da=c['mw'][0]))
    hydro = pd.DataFrame(rows)

# ------------------------------------------------------------------ sequences
seqs = pd.DataFrame([dict(strand=n, chemistry="2'-OMe RNA" if n.startswith('m') else 'DNA',
                          sequence_5to3=ps.SEQ[n], length_nt=len(ps.SEQ[n]),
                          assay_5prime_modification='thiol-C6 (not modelled)' if n.endswith('2') else 'none',
                          plot_colour_hex=ps.SCOL[n]) for n in ('ON1', 'ON2', 'mON1', 'mON2')])

def in_figure_order(df):
    """Rows in the order the figures use: ON1:ON2, mON1:ON2, ON1:mON2, mON1:mON2."""
    key = df['duplex'].map({d: k for k, d in enumerate(ORDER)})
    return df.iloc[np.argsort(key.to_numpy(), kind='stable')].reset_index(drop=True)


per_model, per_res, per_step, summary, puck = map(in_figure_order, (per_model, per_res, per_step, summary, puck))

tables = {
    'strands.csv': seqs,
    'fig1_fig2_per_model.csv': per_model,
    'fig2a_sugar_pucker_per_residue.csv': per_res,
    'fig2a_sugar_pucker_per_strand_summary.csv': puck,
    'helix_per_base_pair_step.csv': per_step,
    'summary_by_duplex.csv': summary,
    'rmsd_between_duplexes.csv': rmsd,
    'fig3a_melting_curves.csv': melt,
    'fig3b_thermodynamics.csv': thermo,
}
if hydro is not None:
    tables['fig3c_hydrodynamics.csv'] = hydro
for name, df in tables.items():
    df.to_csv(f'{OUT}/{name}', index=False, float_format='%.6g')
    print(f"  {name:45s} {df.shape[0]:5d} rows x {df.shape[1]:2d} columns")

print()
print(summary[['duplex', 'n_models', 'mean_pLDDT_mean', 'helical_rise_A_mean', 'helical_rise_A_sd',
               'hollow_core_radius_A_mean', 'charge_density_e_per_A_mean']].to_string(index=False))
