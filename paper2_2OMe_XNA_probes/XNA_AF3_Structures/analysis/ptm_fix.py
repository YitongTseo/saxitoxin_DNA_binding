import json,glob,numpy as np,os

def d0(n): return max(1.24*(n-15)**(1/3)-1.8, 0.5)
def ptm_from_pae(pae):
    n=pae.shape[0]; D=d0(n)
    f=1.0/(1.0+(pae/D)**2)
    return float(f.mean(1).max()), n, D

jobs=[('unz_fold_aptamer_dna_unmodified','DNA seed1302094788'),
      ('unz_fold_aptamer_2ome_fully_modified2','XNA 2OMe seed1'),
      ('unz_fold_aptamer_2ome_fully_modified0','XNA 2OMe seed2'),
      ('unz_fold_aptamer_2ome_fully_modified1','XNA 2OMe seed3')]

print("="*104)
print("WHY THE REPORTED pTM IS NOT COMPARABLE BETWEEN THE TWO JOBS")
print("="*104)
print("AF3 tokenises STANDARD nucleotides one token per residue, but NON-STANDARD (modified)")
print("residues one token per ATOM. So the DNA job has 50 tokens and the 2'-OMe job has 1116.")
print("pTM uses d0 = 1.24*(N-15)^(1/3) - 1.8, which grows steeply with N -- so the same physical")
print("error scores far higher for the 2'-OMe job. Recomputing both at residue level fixes it.\n")
print(f"{'job':22s}{'N tok':>8s}{'d0 (A)':>9s}{'pTM as reported':>18s}{'pTM recomputed':>17s}{'pTM @ residue level':>22s}")
for d,lab in jobs:
    fd=sorted(glob.glob('../'+d+'/*full_data_0.json'))[0]
    j=json.load(open(fd)); pae=np.array(j['pae'])
    tri=np.array(j['token_res_ids'])
    sc=json.load(open(glob.glob('../'+d+'/*summary_confidences_0.json')[0]))
    p_raw,n,D=ptm_from_pae(pae)
    # collapse to one representative token per residue
    reps=[np.where(tri==r)[0][0] for r in np.unique(tri)]
    sub=pae[np.ix_(reps,reps)]
    p_res,n2,D2=ptm_from_pae(sub)
    print(f"{lab:22s}{n:>8d}{D:>9.2f}{sc['ptm']:>18.2f}{p_raw:>17.2f}{p_res:>22.2f}   (N={n2}, d0={D2:.2f})")
print("\nThe residue-level column is the apples-to-apples comparison.")
