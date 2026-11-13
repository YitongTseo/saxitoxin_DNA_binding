import numpy as np, glob, os, collections, sys
from cifutil import residues, pseudorotation, pucker_name, chi, torsion

S='../structures'
files=sorted(glob.glob(S+'/*_model0.cif'))
METHYL={'CM2','CM\'','CM1','C2M'}

def improper_chirality(a):
    """Signed volume at C2' using substituents C1', C3', O2'. Ribo (2'-OH/OMe 'up', same face as base)
    gives a consistent sign; arabino gives the opposite."""
    if "O2'" not in a: return None
    v1=a["C1'"]-a["C2'"]; v2=a["C3'"]-a["C2'"]; v3=a["O2'"]-a["C2'"]
    return float(np.dot(np.cross(v1,v2),v3))

print("="*100)
print("CHEMISTRY / STEREOCHEMISTRY AUDIT  (top-ranked model of each job)")
print("="*100)
for f in files:
    tag=os.path.basename(f).replace('.cif','')
    res=residues(f)
    comps=collections.Counter(r['comp'] for r in res.values())
    n=len(res)
    n_o2  = sum(1 for r in res.values() if "O2'" in r['atoms'])
    n_me  = sum(1 for r in res.values() if METHYL & set(r['atoms']))
    # bond lengths
    b_c2o2=[]; b_o2c=[]; chir=[]
    P_list=[]; chi_list=[]; plddt=[]
    for r in res.values():
        a=r['atoms']; plddt.append(r['plddt'])
        if "O2'" in a:
            b_c2o2.append(np.linalg.norm(a["C2'"]-a["O2'"]))
            m=[k for k in a if k in METHYL]
            if m: b_o2c.append(np.linalg.norm(a["O2'"]-a[m[0]]))
            c=improper_chirality(a)
            if c is not None: chir.append(c)
        P,amp=pseudorotation(a); 
        if P is not None: P_list.append(P)
        c=chi(a,r['comp'])
        if c is not None: chi_list.append(c)
    print(f"\n--- {tag}")
    print(f"    residues: {n}   composition: {dict(comps)}")
    print(f"    mean pLDDT: {np.mean(plddt):.1f}  (min {np.min(plddt):.1f}, max {np.max(plddt):.1f})")
    print(f"    residues carrying 2'-O : {n_o2}/{n}")
    print(f"    residues carrying 2'-O-CH3 methyl carbon : {n_me}/{n}")
    if b_c2o2:
        print(f"    C2'-O2'  bond: {np.mean(b_c2o2):.3f} +/- {np.std(b_c2o2):.3f} A  (ideal ~1.41)  range {min(b_c2o2):.3f}-{max(b_c2o2):.3f}")
        print(f"    O2'-CH3  bond: {np.mean(b_o2c):.3f} +/- {np.std(b_o2c):.3f} A  (ideal ~1.42)  range {min(b_o2c):.3f}-{max(b_o2c):.3f}")
        sgn=np.sign(chir)
        print(f"    C2' chirality (signed vol C1'/C3'/O2'): {np.mean(chir):+.3f}, all same sign = {bool(np.all(sgn==sgn[0]))} ({int((sgn>0).sum())} pos / {int((sgn<0).sum())} neg)")
    P_arr=np.array(P_list)
    pk=collections.Counter(pucker_name(p) for p in P_arr)
    north=int(((P_arr<90)|(P_arr>270)).sum())
    print(f"    sugar pucker: NORTH (C3'-endo-like) {north}/{len(P_arr)}   SOUTH (C2'-endo-like) {len(P_arr)-north}/{len(P_arr)}")
    print(f"      top puckers: {pk.most_common(4)}")
    ca=np.array(chi_list)
    anti=int((((ca%360)>180)&((ca%360)<300)).sum())
    print(f"    glycosidic chi: anti {anti}/{len(ca)}  syn {len(ca)-anti}/{len(ca)}   mean chi {np.mean(((ca+360)%360)):.1f} deg")
