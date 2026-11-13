"""Orient the medoid of each single-strand fold cluster (from _clusters.json) for PyMOL."""
import json, numpy as np, os
import strandutil as su
from cifutil import parse_cif
C=json.load(open('_clusters.json')); os.makedirs('../structures/oriented_clusters',exist_ok=True)
SEL={'ss_capture_on':[0,1,2,3],'ss_capture_mon':[0,1],'ss_sxta4':[0]}   # cluster indices (sorted by size)
ext=[]; manifest=[]
for sysn,idxs in SEL.items():
    for k in idxs:
        cl=C[sysn][k]; cif=f"../structures/{cl['medoid']}.cif"; rows=parse_cif(cif)
        P=np.array([r['xyz'] for r in rows]); c=P.mean(0); U=np.linalg.svd(P-c)[2]
        z=U[0]; x=U[1]; 
        # put the 5' end at the bottom (negative z) so all folds read the same way
        p5=next(r['xyz'] for r in rows if r['seq']==1 and r['name'] in ("P","O5'"))
        if np.dot(p5-c,z)<0: z=-z      # PyMOL side view puts +z at the bottom of the frame
        y=np.cross(z,x); M=np.column_stack([x,y,z])
        cc={}
        for r in rows: cc.setdefault(r['label_asym_id'],set()).add(r['comp'])
        cc={a:('OME' if v&su.OME else 'DNA') for a,v in cc.items()}
        out=[]
        for n,r in enumerate(rows,1):
            p=(r['xyz']-c)@M; el=r['name'][0] if r['name'][0].isalpha() else r['name'][1]
            out.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00%6.2f      %-4s%2s\n"%(n,r['name'][:4],r['comp'][:3],r['label_asym_id'],r['seq'],p[0],p[1],p[2],r['bfac'],cc[r['label_asym_id']],el.rjust(2)))
        name=f"{sysn}_c{k}"; open(f'../structures/oriented_clusters/{name}.pdb','w').write(''.join(out)+'END\n')
        A=np.abs((P-c)@M).max(0); ext.append(A); manifest.append(name)
        print(f"  {name:22s} n={cl['n']:2d} {cl['medoid']:34s} half-extents {A.round(1)}")
E=np.max(ext,0); open('../pymol/_box_clusters.txt','w').write(f"{max(E[0],E[1])+2:.2f} {E[2]+2:.2f}\n"+" ".join(manifest)+"\n")
print("box:",open('../pymol/_box_clusters.txt').read())
