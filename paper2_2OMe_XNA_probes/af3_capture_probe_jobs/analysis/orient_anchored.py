"""Single-strand medoids 'standing' on their 5' anchor: translate the 5' phosphate to the origin
and rotate so the anchor->centroid direction is -z (which the PyMOL side view draws as UP)."""
import numpy as np, glob, os
import strandutil as su
from cifutil import parse_cif
from kabsch import kabsch
os.makedirs('../structures/oriented_anchored',exist_ok=True)
def xyz(f): D=su.load(f)[0]; return su.coords(D,next(iter(D)))
ext=[]
for s in su.SYSTEMS[:3]:
    fs=sorted(glob.glob(f'../structures/{s}_seed*_model*.cif')); X={f:xyz(f) for f in fs}
    med=min(fs,key=lambda f: np.median([kabsch(X[f],X[g])[2] for g in fs if g!=f]))
    rows=parse_cif(med); A=np.array([r['xyz'] for r in rows])
    a0=next(r['xyz'] for r in rows if r['seq']==1 and r['name'] in ('P',"O5'"))
    u=A.mean(0)-a0; u/=np.linalg.norm(u); z=-u
    x=np.array([1.,0,0]); x=x-np.dot(x,z)*z; x/=np.linalg.norm(x); y=np.cross(z,x); M=np.column_stack([x,y,z])
    cc={}
    for r in rows: cc.setdefault(r['label_asym_id'],set()).add(r['comp'])
    cc={a:('OME' if v&su.OME else 'DNA') for a,v in cc.items()}
    out=[]
    for n,r in enumerate(rows,1):
        p=(r['xyz']-a0)@M; el=r['name'][0] if r['name'][0].isalpha() else r['name'][1]
        out.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00%6.2f      %-4s%2s\n"%(n,r['name'][:4],r['comp'][:3],r['label_asym_id'],r['seq'],p[0],p[1],p[2],r['bfac'],cc[r['label_asym_id']],el.rjust(2)))
    open(f'../structures/oriented_anchored/{s}.pdb','w').write(''.join(out)+'END\n')
    Pl=(A-a0)@M; ext.append(np.abs(Pl).max(0)); print(f"  {s:16s} {os.path.basename(med):34s} z-range {Pl[:,2].min():6.1f} .. {Pl[:,2].max():5.1f}  (standing height {Pl[:,2].max()-Pl[:,2].min():.1f} A)")
E=np.max(ext,0); R=max(E[0],E[1])+2; L=E[2]+2
open('../pymol/_box_anchored.txt','w').write(f"{R:.2f} {L:.2f}\n"); print("box",R,L)
