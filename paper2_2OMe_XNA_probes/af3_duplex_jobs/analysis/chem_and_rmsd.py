import numpy as np, glob, collections, itertools
import duplexutil as du
from kabsch import kabsch
from cifutil import pseudorotation

SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)
METHYL={'CM2',"CM'"}
COMMON=["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]

print("="*100); print("E) 2'-OMe CHEMISTRY AUDIT  (all 2'-OMe residues across 25 models per scenario)"); print("="*100)
for sc in SC:
    n_res=0;n_o2=0;n_me=0;b1=[];b2=[];inv=collections.Counter();tot=0
    for f in bysc[sc]:
        D,chem=du.load(f)
        for s in ('ON1','ON2'):
            if chem[s]!="2'-OMe": continue
            R=D[s]
            # reference sugar for the chirality test: residue 2 of this strand
            FR=["C1'","C2'","C3'","C4'","O4'","C5'"]
            def frame(i):
                a=R[i]['atoms']; bn='N9' if 'N9' in a else 'N1'
                return np.array([a[x] for x in FR]+[a[bn]]), a["O2'"]
            Pref,O2ref=frame(2)
            for i in R:
                a=R[i]['atoms']; n_res+=1; tot+=1
                if "O2'" in a: n_o2+=1
                m=[k for k in a if k in METHYL]
                if m:
                    n_me+=1
                    b1.append(np.linalg.norm(a["C2'"]-a["O2'"]))
                    b2.append(np.linalg.norm(a["O2'"]-a[m[0]]))
                P,O2=frame(i); Rm,t,_=kabsch(P,Pref)
                if np.linalg.norm(O2@Rm.T+t-O2ref)>1.5: inv[i]+=1
    if n_res==0: print(f"  {du.label(sc):26s}  (no 2'-OMe strands)"); continue
    print(f"  {du.label(sc):26s} residues {n_res}   2'-O {n_o2}/{n_res}   2'-O-CH3 {n_me}/{n_res}")
    print(f"      C2'-O2' {np.mean(b1):.3f} +/- {np.std(b1):.3f} A    O2'-CH3 {np.mean(b2):.3f} +/- {np.std(b2):.3f} A")
    print(f"      inverted C2' stereocentres: {sum(inv.values())}/{tot} residue-instances"
          + (f"   positions {dict(inv)}" if inv else "   (none)"))

print("\n"+"="*100); print("F) RMSD  (216 backbone/sugar atoms common to all chemistries, 24 nt)"); print("="*100)
def coords(f):
    D,_=du.load(f)
    return np.array([D[s][i]['atoms'][n] for s in ('ON1','ON2') for i in sorted(D[s]) for n in COMMON])
C={f:coords(f) for f in sum(bysc.values(),[])}
def rms(a,b): return kabsch(C[a],C[b])[2]

print("  within-scenario spread (all 25 models, 300 pairs each):")
for sc in SC:
    v=[rms(a,b) for a,b in itertools.combinations(bysc[sc],2)]
    print(f"    {du.label(sc):26s} mean {np.mean(v):5.2f} A   range {min(v):4.2f}-{max(v):4.2f}")
print("\n  between scenarios (all 25x25 cross pairs):")
print(f"    {'':26s}"+"".join(f"{s:>14s}" for s in SC))
for a in SC:
    row=""
    for b in SC:
        if a==b: v=[rms(x,y) for x,y in itertools.combinations(bysc[a],2)]
        else:    v=[rms(x,y) for x in bysc[a] for y in bysc[b]]
        row+=f"{np.mean(v):14.2f}"
    print(f"    {du.label(a):26s}"+row)
