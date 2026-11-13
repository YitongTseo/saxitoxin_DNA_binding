"""Pick the medoid model of each system and write a PDB rotated so its long axis is +z
(helix axis for duplexes, largest principal axis for single strands), centroid at origin."""
import numpy as np, glob, os, itertools
import strandutil as su, helixutil as hu
from cifutil import parse_cif
from kabsch import kabsch
os.makedirs('../structures/oriented',exist_ok=True); os.makedirs('../pymol',exist_ok=True)
def xyz(f): D=su.load(f)[0]; return np.vstack([su.coords(D,s) for s in sorted(D)])
ext={}
for sysn in su.SYSTEMS:
    fs=sorted(glob.glob(f'../structures/{sysn}_seed*_model*.cif')); X={f:xyz(f) for f in fs}
    med=min(fs,key=lambda f: np.median([kabsch(X[f],X[g])[2] for g in fs if g!=f]))
    D,chem=su.load(med)
    if len(D)==2:
        c,z=hu.helix_axis(D)
    else:
        P=np.vstack([D[s][i]['atoms'][a] for s in D for i in D[s] for a in D[s][i]['atoms']]); c=P.mean(0)
        z=np.linalg.svd(P-c)[2][0]
    a=np.array([1.,0,0]); a=a-np.dot(a,z)*z; x=a/np.linalg.norm(a); y=np.cross(z,x); M=np.column_stack([x,y,z])
    # segi = strand name, from the SEQUENCE (AF3 puts the DNA entity first, so chain A is
    # sxtA4 in the mON:sxtA4 job): CAP = Capture ON (DNA), mCAP = Capture mON (2'-OMe), SXT = sxtA4
    rows=parse_cif(med); cr={}
    for r in rows: cr.setdefault(r['label_asym_id'],{})[r['seq']]=r['comp']
    cc={}
    for k,res in cr.items():
        seq=''.join(su.CANON[res[i]] for i in sorted(res))
        nm=next(n for n,q in su.SEQ.items() if seq in q)
        cc[k]=('m' if set(res.values())&su.OME else '')+nm
    out=[]
    for n,r in enumerate(rows,1):
        p=(r['xyz']-c)@M; el=r['name'][0] if r['name'][0].isalpha() else r['name'][1]
        out.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00%6.2f      %-4s%2s\n"%(n,r['name'][:4],r['comp'][:3],r['label_asym_id'],r['seq'],p[0],p[1],p[2],r['bfac'],cc[r['label_asym_id']],el.rjust(2)))
    open(f'../structures/oriented/{sysn}.pdb','w').write(''.join(out)+'END\n')
    A=np.array([(r['xyz']-c)@M for r in rows]); ext[sysn]=np.abs(A).max(0)
    print(f"  {sysn:26s} medoid {os.path.basename(med):40s} half-extents x{ext[sysn][0]:5.1f} y{ext[sysn][1]:5.1f} z{ext[sysn][2]:5.1f}")
E=np.max([ext[s] for s in su.SYSTEMS],0); Ess=np.max([ext[s] for s in su.SYSTEMS[:3]],0)
open('../pymol/_box.txt','w').write(f"{max(E[0],E[1])+3:.2f} {E[2]+3:.2f} {max(Ess)+3:.2f}\n")
print("box (common R, common half-L, ss-only R):", open('../pymol/_box.txt').read())
