import numpy as np, glob, os
from cifutil import residues
from kabsch import kabsch
FRAME=["C1'","C2'","C3'","C4'","O4'","C5'"]
print("Definitive test: superimpose each sugar (proper rotation, no reflection) onto a reference")
print("sugar using ring+C5'+base-N frame, then measure where O2' lands.")
print("Same configuration -> O2' lands ~0 A from reference O2'.  Inverted C2' -> lands ~2.3-2.9 A away.\n")
for f in sorted(glob.glob('../structures/XNA_*_model0.cif')):
    res=residues(f)
    def frame(i):
        a=res[i]['atoms']; bn='N9' if 'N9' in a else 'N1'
        return np.array([a[x] for x in FRAME]+[a[bn]]), a["O2'"]
    Pref,O2ref=frame(1)
    devs=[]
    for i in res:
        P,O2=frame(i)
        R,t,rms=kabsch(P,Pref)
        o2m=O2@R.T+t
        devs.append((i,res[i]['comp'],float(np.linalg.norm(o2m-O2ref)),rms))
    d=np.array([x[2] for x in devs])
    inv=[x for x in devs if x[2]>1.5]
    print(f"--- {os.path.basename(f)}")
    print(f"    O2' displacement vs ref: median {np.median(d):.2f} A, max {d.max():.2f} A")
    print(f"    residues with O2' on the WRONG face (>1.5 A): {len(inv)}")
    for i,c,dd,rms in inv:
        print(f"       res {i:2d} {c}  O2' off by {dd:.2f} A  (sugar-frame fit rmsd {rms:.2f} A, pLDDT {res[i]['plddt']:.1f})")
