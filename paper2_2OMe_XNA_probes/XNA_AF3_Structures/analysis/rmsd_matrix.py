import numpy as np, glob, os, itertools, collections
from cifutil import residues
from kabsch import kabsch

COMMON=["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]

def coords(f):
    res=residues(f)
    out=[]
    for i in sorted(res):
        a=res[i]['atoms']
        out.append([a[n] for n in COMMON])
    return np.array(out)                    # (50, 9, 3)

def plddt(f):
    res=residues(f); return np.array([res[i]['plddt'] for i in sorted(res)])

files=sorted(glob.glob('../structures/*_model*.cif'))
names=[os.path.basename(f).replace('.cif','') for f in files]
C={n:coords(f) for n,f in zip(names,files)}
L={n:plddt(f) for n,f in zip(names,files)}

def rmsd(a,b):
    P=C[a].reshape(-1,3); Q=C[b].reshape(-1,3)
    R,t,r=kabsch(P,Q); return r

def core_rmsd(a,b,cut=4.0,iters=20):
    """iterative outlier-rejection superposition on C1' atoms -> size of common core"""
    P=C[a][:,7,:].copy(); Q=C[b][:,7,:].copy()   # index 7 = C1'
    sel=np.ones(len(P),bool)
    for _ in range(iters):
        R,t,_=kabsch(P[sel],Q[sel])
        d=np.linalg.norm(P@R.T+t-Q,axis=1)
        new=d<cut
        if new.sum()<4: break
        if (new==sel).all(): break
        sel=new
    R,t,_=kabsch(P[sel],Q[sel])
    d=np.linalg.norm(P@R.T+t-Q,axis=1)
    return float(np.sqrt((d[sel]**2).mean())), int(sel.sum())

grp=lambda n: 'DNA' if n.startswith('DNA') else 'XNA'
tops=[n for n in names if n.endswith('model0')]

print("="*88); print("A) GLOBAL RMSD, top-ranked model of each job (450 common backbone/sugar atoms)"); print("="*88)
print(f"{'':28s}"+"".join(f"{n.replace('_model0',''):>26s}" for n in tops))
for a in tops:
    print(f"{a.replace('_model0',''):28s}"+"".join(f"{rmsd(a,b):26.2f}" for b in tops))

print("\n"+"="*88); print("B) CONTROL: spread WITHIN each job (all 5 AF3 models, pairwise global RMSD)"); print("="*88)
for job in ['DNA_seed1302094788','XNA_2OMe_seed1','XNA_2OMe_seed2','XNA_2OMe_seed3']:
    ms=[n for n in names if n.startswith(job)]
    v=[rmsd(a,b) for a,b in itertools.combinations(ms,2)]
    print(f"  {job:24s} n={len(ms)}  pairwise RMSD mean {np.mean(v):5.2f}  range {min(v):5.2f}-{max(v):5.2f} A")

print("\n"+"="*88); print("C) WITHIN-CHEMISTRY vs BETWEEN-CHEMISTRY (all 20 models)"); print("="*88)
buckets=collections.defaultdict(list)
for a,b in itertools.combinations(names,2):
    buckets[tuple(sorted((grp(a),grp(b))))].append(rmsd(a,b))
for k,v in sorted(buckets.items()):
    print(f"  {k[0]:4s} vs {k[1]:4s}  n={len(v):4d}   RMSD mean {np.mean(v):5.2f} +/- {np.std(v):4.2f}   range {min(v):5.2f}-{max(v):5.2f} A")

print("\n"+"="*88); print("D) COMMON CORE (iterative outlier rejection on C1', 4 A cutoff)"); print("="*88)
print(f"{'':28s}"+"".join(f"{n.replace('_model0',''):>26s}" for n in tops))
for a in tops:
    row=""
    for b in tops:
        r,n=core_rmsd(a,b); row+=f"{('%.2f/%d'%(r,n)):>26s}"
    print(f"{a.replace('_model0',''):28s}"+row)
print("   (cell = core RMSD in A / number of residues in the matched core, out of 50)")

print("\n"+"="*88); print("E) per-residue pLDDT profile (top models)"); print("="*88)
for n in tops:
    p=L[n]
    print(f"  {n.replace('_model0',''):24s} mean {p.mean():5.1f}  " + "".join('#' if x>=70 else ('+' if x>=50 else '.') for x in p))
print("   legend: '#' pLDDT>=70   '+' 50-70   '.' <50        (positions 1..50 left to right)")
