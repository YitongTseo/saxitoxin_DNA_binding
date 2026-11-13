import numpy as np, glob, os
from cifutil import residues, torsion, pseudorotation

print("The gauche effect acts across the C1'-C2' bond: O4' and O2' are vicinal electronegative")
print("substituents. Gauche (~60-90 deg) is stabilised over anti (~180). Check what AF3 built:\n")
for f in sorted(glob.glob('../structures/XNA_*_model0.cif')):
    res=residues(f); T=[];P=[]
    for i,r in res.items():
        a=r['atoms']
        T.append(torsion(a["O4'"],a["C1'"],a["C2'"],a["O2'"]))
        P.append(pseudorotation(a)[0])
    T=np.array(T); P=np.array(P)
    n=(P<90)|(P>270)
    print(f"{os.path.basename(f).replace('_model0.cif',''):18s} O4'-C1'-C2'-O2' torsion: "
          f"mean {np.mean(np.abs(T)):6.1f} deg (|.|)   North residues only: {np.mean(np.abs(T[n])):6.1f} deg")
print("\nFor reference: C3'-endo (North) puts this torsion near gauche; C2'-endo (South) swings it toward anti.")
print("\nAlso: is the 2'-O pseudo-equatorial (North) or pseudo-axial (South)? Angle between the C2'-O2'")
print("bond and the sugar-ring mean-plane normal -- ~90 deg = equatorial, ~0/180 = axial:")
for f in sorted(glob.glob('../structures/XNA_*_model0.cif')):
    res=residues(f); ang=[]
    for i,r in res.items():
        a=r['atoms']
        pts=np.array([a["C1'"],a["C2'"],a["C3'"],a["C4'"],a["O4'"]]); c=pts.mean(0)
        nrm=np.linalg.svd(pts-c)[2][2]
        b=a["O2'"]-a["C2'"]; b/=np.linalg.norm(b)
        ang.append(np.degrees(np.arccos(abs(np.dot(b,nrm)))))
    print(f"  {os.path.basename(f).replace('_model0.cif',''):18s} mean {np.mean(ang):5.1f} deg from the ring normal")
