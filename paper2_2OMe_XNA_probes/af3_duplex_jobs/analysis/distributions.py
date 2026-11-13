import numpy as np, glob, collections
import duplexutil as du
from cifutil import residues

SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)

print("="*100)
print("Pucker DISTRIBUTION of the DNA strand -- is it really fully C3'-endo, or intermediate?")
print("Real RNA:DNA hybrids put the DNA strand near O4'-endo (P~80-100), not C3'-endo (P~18).")
print("="*100)
BINS=[(-18,18,"C3'-endo"),(18,54,"C4'-exo"),(54,90,"O4'-endo"),(90,126,"C1'-exo"),
      (126,162,"C2'-endo"),(162,198,"C3'-exo")]
def hist(P):
    # bin by (P - lo) mod 360 < width, which handles the -18 wrap correctly
    return [(nm, 100*np.mean(((P-lo) % 360) < (hi-lo))) for lo,hi,nm in BINS]
for sc in SC:
    D0,chem=du.load(bysc[sc][0])
    for s in ('ON1','ON2'):
        P=np.concatenate([du.puckers(du.load(f)[0],s) for f in bysc[sc]])
        h=hist(P)
        q=np.percentile(P,[10,25,50,75,90])
        print(f"  {du.label(sc):26s} {s} ({chem[s]:6s})  percentiles 10/25/50/75/90 = "
              f"{q[0]:5.1f} {q[1]:5.1f} {q[2]:5.1f} {q[3]:5.1f} {q[4]:5.1f}")
        print(f"      {'  '.join(f'{nm}:{v:.0f}%' for nm,v in h if v>=3)}")
    print()

print("="*100); print("Per-position pLDDT (mean over 25 models) -- terminal fraying?"); print("="*100)
for sc in SC:
    for s in ('ON1','ON2'):
        vals=[]
        for f in bysc[sc]:
            D,chem=du.load(f)
            vals.append([D[s][i]['plddt'] for i in sorted(D[s])])
        v=np.mean(vals,0)
        print(f"  {du.label(sc):26s} {s} ({chem[s]:6s}) " + " ".join(f"{x:4.0f}" for x in v))
print("                                                  position 1 .. 12 (5'->3')")

print("\n"+"="*100); print("Helical rise per STEP position (mean over 25 models) -- end effects?"); print("="*100)
for sc in SC:
    H=np.array([du.helical(du.load(f)[0])[1] for f in bysc[sc]])
    print(f"  {du.label(sc):26s} " + " ".join(f"{x:5.2f}" for x in H.mean(0)))
print("                                 step 1-2 .. 11-12")
