"""Export the numbers behind figures 2-5 as plain CSV, for re-plotting elsewhere.

    cd analysis && python3 export_data.py        ->  ../data_export/*.csv

Structural quantities are recomputed from ../structures/*.cif with the same functions the
figure scripts use. Thermodynamics, fold clusters and ensemble RMSDs are read from the caches
written by thermo25.py, fig3_ss_folds.py and analyze.py (_thermo.json, _clusters.json,
_results.json), so run those first if the structures change.
Column meanings are documented in ../data_export/README.md.
"""
import os, glob, json
import numpy as np, pandas as pd
from scipy.spatial.distance import pdist
import strandutil as su, helixutil as hu
from cifutil import pseudorotation, pucker_name, torsion, chi

OUT = '../data_export'
os.makedirs(OUT, exist_ok=True)

SYSNAME = {'ss_capture_on': 'ss Capture ON', 'ss_capture_mon': 'ss Capture mON', 'ss_sxta4': 'ss sxtA4',
           'duplex_capture_on_sxta4': 'Capture ON:sxtA4', 'duplex_capture_mon_sxta4': 'Capture mON:sxtA4'}
BACKBONE = {'ss_capture_on': 'DNA', 'ss_capture_mon': "2'-OMe", 'ss_sxta4': 'DNA',
            'duplex_capture_on_sxta4': 'DNA:DNA', 'duplex_capture_mon_sxta4': "2'-OMe:DNA"}
# sequences as modelled (the 'seq' stored in _results.json is not reliable for the DNA probe)
SEQ = {'ss_capture_on': 'ACGCCGTCGCACACGTAGGTGATGT', 'ss_capture_mon': 'ACGCCGUCGCACACGUAGGUGAUGU',
       'ss_sxta4': 'ACATCACCTACGTGTGCGACGGCGT'}
RES = json.load(open('_results.json'))
THERMO = json.load(open('_thermo.json'))
CLUST = json.load(open('_clusters.json'))
cluster_of = {m: k + 1 for s in CLUST for k, c in enumerate(CLUST[s]) for m in c['members']}


def strand_name(key, chem):
    if key == 'SXT':
        return 'sxtA4'
    return 'Capture mON' if chem == "2'-OMe" else 'Capture ON'


def duplex_geometry(D):
    """Per-model helix descriptors; same definitions as analyze.py section D and fig4/fig5."""
    tw, hr, bd, pts, dirs = hu.helical(D)
    d = dirs.mean(0); d /= np.linalg.norm(d); c = pts.mean(0)
    fr = hu.bp_frames(D)
    o = np.array([f[0] for f in fr])
    xd = [np.linalg.norm((p - c) - np.dot(p - c, d) * d) for p in o]
    Pc = {i: D['CAP'][i]['atoms']['P'] for i in D['CAP'] if 'P' in D['CAP'][i]['atoms']}
    Ps = {j: D['SXT'][j]['atoms']['P'] for j in D['SXT'] if 'P' in D['SXT'][j]['atoms']}
    minor = {i: np.linalg.norm(Pc[i] - Ps[26 - i + 3]) - 5.8 for i in Pc if 26 - i + 3 in Ps}
    major = {i: np.linalg.norm(Pc[i] - Ps[26 - i - 4]) - 5.8 for i in Pc if 26 - i - 4 in Ps}
    B = np.array([D[s][i]['atoms'][a] for s in D for i in D[s]
                  for a in su.RING[su.CANON[D[s][i]['comp']]] if a in D[s][i]['atoms']])
    w = B - c
    A = np.vstack([v for s in D for i in D[s] for v in D[s][i]['atoms'].values()])
    pr = (A - c) @ d
    return dict(tw=tw, hr=hr, bd=bd, minor=minor, major=major,
                per_model=dict(twist_deg=tw.mean(), rise_A=hr.mean(), bend_deg=bd.mean(),
                               bp_per_turn=360 / tw.mean(),
                               rise_axis_projection_A=np.diff((o - c) @ d).mean(),
                               x_displacement_A=np.mean(xd[3:-3]),
                               minor_groove_width_A=np.mean(list(minor.values())),
                               major_groove_width_A=np.mean(list(major.values())),
                               hollow_core_radius_A=np.linalg.norm(w - np.outer(w @ d, d), axis=1).min(),
                               helix_length_along_axis_A=pr.max() - pr.min()))


per_model, per_res, per_step, groove = [], [], [], []
for sysn in su.SYSTEMS:
    for f in sorted(glob.glob(f'../structures/{sysn}_seed*_model*.cif')):
        seed, mdl = su.seed_model(f)
        stem = os.path.basename(f)[:-4]
        D, chem = su.load(f)
        idn = dict(system=SYSNAME[sysn], backbone=BACKBONE[sysn], seed=seed, model=mdl)
        P_all = su.all_pairs(D)
        row = dict(idn, structure_file=stem + '.cif',
                   mean_pLDDT=np.mean([D[s][i]['plddt'] for s in D for i in D[s]]))
        if len(D) == 2:
            g = duplex_geometry(D)
            row['interstrand_wc_pairs'] = sum(1 for a, b, k in P_all if a[0] != b[0] and a[1] + b[1] == 26 and k == 'WC')
            row.update(g['per_model'])
            for k in range(len(g['tw'])):
                i = su.PAIRS[k][0]
                per_step.append(dict(idn, step=k + 1,
                                     probe_step_5to3=su.CANON[D['CAP'][i]['comp']] + su.CANON[D['CAP'][i + 1]['comp']],
                                     twist_deg=g['tw'][k], rise_A=g['hr'][k], bend_deg=g['bd'][k]))
            for i in range(1, 26):
                groove.append(dict(idn, probe_position_5to3=i,
                                   minor_groove_width_A=g['minor'].get(i, np.nan),
                                   major_groove_width_A=g['major'].get(i, np.nan)))
        else:
            R = D[next(iter(D))]; ks = sorted(R)
            A = np.vstack([v for i in R for v in R[i]['atoms'].values()])
            Pp = np.array([R[i]['atoms']['P'] for i in ks if 'P' in R[i]['atoms']])
            a0 = R[1]['atoms'].get('P', R[1]['atoms'].get("O5'"))
            u = A.mean(0) - a0; u /= np.linalg.norm(u); pr = (A - a0) @ u
            cs = [su.base_frame(R[i]['atoms'], su.CANON[R[i]['comp']])[0] for i in ks]
            ip = [k for a, b, k in P_all if a[0] == b[0]]
            row.update(fold_cluster=cluster_of.get(stem, np.nan),
                       intramolecular_wc_pairs=sum(k == 'WC' for k in ip),
                       intramolecular_gu_pairs=sum(k == 'GU' for k in ip),
                       radius_of_gyration_A=np.sqrt(((Pp - Pp.mean(0)) ** 2).sum(1).mean()),
                       end_to_end_distance_A=np.linalg.norm(R[ks[0]]['atoms']["C1'"] - R[ks[-1]]['atoms']["C1'"]),
                       stacked_step_fraction=np.mean([np.linalg.norm(cs[k + 1] - cs[k]) < 5.0 for k in range(len(cs) - 1)]),
                       standing_height_A=pr.max() - pr.min(), longest_dimension_A=pdist(A).max())
        per_model.append(row)

        for s in sorted(D):
            for i in sorted(D[s]):
                r = D[s][i]; a = r['atoms']
                P, amp = pseudorotation(a)
                try:
                    delta = torsion(a["C5'"], a["C4'"], a["C3'"], a["O3'"]) % 360
                except KeyError:
                    delta = np.nan
                per_res.append(dict(idn, strand=strand_name(s, chem[s]), strand_chemistry=chem[s],
                                    position_5to3=i, residue=r['comp'], base=su.CANON[r['comp']],
                                    pLDDT=r['plddt'], pucker_P_deg=P, pucker_amplitude_deg=amp,
                                    pucker_conformer=pucker_name(P), delta_deg=delta, chi_deg=chi(a, r['comp'])))

per_model, per_res = pd.DataFrame(per_model), pd.DataFrame(per_res)
per_step, groove = pd.DataFrame(per_step), pd.DataFrame(groove)

# ---------------------------------------------------------------- summaries
keys = ['system', 'backbone']
num = [c for c in per_model.columns if c not in keys + ['seed', 'model', 'structure_file', 'fold_cluster']]
g = per_model.groupby(keys, sort=False)[num]
summary = pd.concat({'mean': g.mean(), 'sd': g.std(ddof=0)}, axis=1)
summary.columns = [f"{c}_{stat}" for stat, c in summary.columns]
summary = summary[[f"{c}_{s}" for c in num for s in ('mean', 'sd')]]
summary.insert(0, 'n_models', g.size())
summary = summary.reset_index()
for k, sysn in enumerate(su.SYSTEMS):                       # ensemble spread, from analyze.py
    for col, key in (('ensemble_rmsd_mean_A', 'rmsd_all'), ('ensemble_rmsd_max_A', 'rmsd_max'),
                     ('ensemble_rmsd_across_seeds_A', 'rmsd_cross')):
        summary.loc[summary['system'] == SYSNAME[sysn], col] = RES[sysn][key]

sk = ['system', 'backbone', 'strand', 'strand_chemistry']
plddt_pos = (per_res.groupby(sk + ['position_5to3', 'base'], sort=False)['pLDDT']
             .agg(pLDDT_mean='mean', pLDDT_sd=lambda v: v.std(ddof=0), n_models='size').reset_index())
rows = []
for key, d in per_res.groupby(sk, sort=False):
    P = d['pucker_P_deg'].to_numpy()
    rows.append(dict(zip(sk, key), n_residues=len(P), pucker_P_median_deg=np.median(P),
                     pucker_P_q25_deg=np.percentile(P, 25), pucker_P_q75_deg=np.percentile(P, 75),
                     percent_north_C3endo_family=100 * np.mean(((P + 18) % 360) < 72),
                     percent_south_C2endo_family=100 * np.mean(((P - 126) % 360) < 72),
                     delta_median_deg=np.nanmedian(d['delta_deg']), chi_median_deg=np.nanmedian(d['chi_deg'].astype(float)),
                     mean_pLDDT=d['pLDDT'].mean()))
pucker = pd.DataFrame(rows)

# ---------------------------------------------------------------- intramolecular pairs (fig 2E), clusters (fig 3)
rows = []
for sysn in su.SYSTEMS[:3]:
    for key, n in RES[sysn]['paircount'].items():
        ij, kind = key.split(':'); i, j = map(int, ij.split('-'))
        seq = SEQ[sysn]
        rows.append(dict(system=SYSNAME[sysn], position_i=i, position_j=j, base_i=seq[i - 1], base_j=seq[j - 1],
                         pair_type={'WC': 'Watson-Crick', 'GU': 'G-U/G-T wobble', 'nc': 'non-canonical'}[kind],
                         n_models_with_pair=n, fraction_of_models=n / 15))
pairs = pd.DataFrame(rows).sort_values(['system', 'position_i', 'position_j'], kind='stable')
pairs['system'] = pd.Categorical(pairs['system'], [SYSNAME[s] for s in su.SYSTEMS[:3]])
pairs = pairs.sort_values(['system', 'position_i', 'position_j']).reset_index(drop=True)

clusters = pd.DataFrame([dict(system=SYSNAME[s], fold_cluster=k + 1, n_models=c['n'], fraction_of_models=c['n'] / 15,
                              medoid_structure=c['medoid'] + '.cif', dot_bracket=c['db'],
                              wc_pairs=c['wc'], gu_pairs=c['gu'], mean_pLDDT=c['plddt'],
                              sequence_5to3=SEQ[s], af3_consensus_dot_bracket=RES[s]['dotbracket'])
                         for s in su.SYSTEMS[:3] for k, c in enumerate(CLUST[s])])

# ---------------------------------------------------------------- thermodynamics (sequence-based)
fold = pd.DataFrame([dict(system=SYSNAME[s], temperature_C=int(T), mfe_structure=v['mfe_ss'],
                          mfe_kcal_per_mol=v['mfe'], ensemble_dG_kcal_per_mol=v['ens'],
                          centroid_structure=v['centroid'],
                          parameters='ViennaRNA 2.7, DNA parameters' if BACKBONE[s] == 'DNA'
                          else "ViennaRNA 2.7, RNA parameters (proxy for 2'-OMe)")
                     for s in su.SYSTEMS[:3] for T, v in THERMO[s].items()])
DUP = {'DNA': 'Capture ON:sxtA4', 'OME': 'Capture mON:sxtA4'}
SRC = {'DNA': 'SantaLucia 1998 unified NN + Owczarzy 2004 salt correction (trusted)',
       'OME': "Sugimoto 1995 RNA:DNA hybrid NN + 2'-OMe / T->U increments (estimate)"}
duplex_thermo = pd.DataFrame([dict(system=DUP[k], dH_kcal_per_mol=THERMO[f'duplex_{k}']['dH'],
                                   dS_cal_per_mol_K=THERMO[f'duplex_{k}']['dS'], Tm_C=THERMO[f'duplex_{k}']['tm'],
                                   dG25_kcal_per_mol=THERMO[f'duplex_{k}']['dG'],
                                   dG37_kcal_per_mol=THERMO[f'duplex_{k}']['dG37'], parameter_source=SRC[k])
                              for k in ('DNA', 'OME')])
comp = pd.DataFrame([dict(system=DUP[k.split('_')[0]], temperature_C=int(k.split('_')[1]),
                          dG_duplex_kcal_per_mol=v['dG_duplex'], dG_fold_target_kcal_per_mol=v['dG_target'],
                          dG_fold_probe_kcal_per_mol=v['dG_probe'], dG_effective_kcal_per_mol=v['dG_eff'],
                          fold_penalty_kcal_per_mol=-(v['dG_target'] + v['dG_probe']))
                     for k, v in THERMO['competition'].items()])

strands = pd.DataFrame([
    dict(strand='Capture ON', chemistry='DNA', sequence_5to3='ACGCCGTCGCACACGTAGGTGATGT', length_nt=25,
         assay_5prime_modification='thiol-C6 (not modelled)', role='capture probe'),
    dict(strand='Capture mON', chemistry="2'-OMe RNA", sequence_5to3='ACGCCGUCGCACACGUAGGUGAUGU', length_nt=25,
         assay_5prime_modification='thiol-C6 (not modelled)', role='capture probe'),
    dict(strand='sxtA4', chemistry='DNA', sequence_5to3='ACATCACCTACGTGTGCGACGGCGT', length_nt=25,
         assay_5prime_modification='none', role='target (reverse complement of the probe)')])

tables = {
    'strands.csv': strands,
    'per_model.csv': per_model,
    'per_residue.csv': per_res,
    'summary_by_system.csv': summary,
    'fig2a_pLDDT_by_position.csv': plddt_pos,
    'fig2b_fig4a_sugar_pucker_per_strand_summary.csv': pucker,
    'fig2e_intramolecular_pairs.csv': pairs,
    'fig3_single_strand_fold_clusters.csv': clusters,
    'fig4_duplex_per_base_pair_step.csv': per_step,
    'fig4d_groove_width_by_position.csv': groove,
    'thermo_single_strand_folding.csv': fold,
    'thermo_duplex.csv': duplex_thermo,
    'thermo_hybridisation_competition.csv': comp,
}
for name, df in tables.items():
    df.to_csv(f'{OUT}/{name}', index=False, float_format='%.6g')
    print(f"  {name:50s} {df.shape[0]:5d} rows x {df.shape[1]:2d} columns")

print()
cols = ['system', 'n_models', 'mean_pLDDT_mean', 'twist_deg_mean', 'rise_A_mean', 'minor_groove_width_A_mean',
        'helix_length_along_axis_A_mean', 'standing_height_A_mean', 'radius_of_gyration_A_mean', 'ensemble_rmsd_mean_A']
print(summary[cols].round(2).to_string(index=False))
