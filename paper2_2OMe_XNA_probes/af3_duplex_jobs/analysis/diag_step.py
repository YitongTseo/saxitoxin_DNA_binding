import numpy as np, glob, collections
import duplexutil as du
SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)
ON1="GTTTCCACGGGA"
print("step labels (ON1 dinucleotide):", " ".join(f"{ON1[i]}{ON1[i+1]}" for i in range(11)))
for sc in SC:
    T=[];H=[];S=[];B=[]
    for f in bysc[sc]:
        tw,hr,sr,bd=du.helical(du.load(f)[0]); T.append(tw);H.append(hr);S.append(sr);B.append(bd)
    T,H,S,B=[np.array(x) for x in (T,H,S,B)]
    print(f"\n--- {du.label(sc)}")
    print("   twist  " + " ".join(f"{x:5.1f}" for x in T.mean(0)))
    print("   bend   " + " ".join(f"{x:5.1f}" for x in B.mean(0)))
    print("   h.rise " + " ".join(f"{x:5.2f}" for x in H.mean(0)))
    print("   s.rise " + " ".join(f"{x:5.2f}" for x in S.mean(0)))
print("\n"+"="*96)
print("Robustness of the mean helical rise: does dropping the odd steps change the conclusion?")
print("="*96)
print(f"{'scenario':26s}{'mean(all)':>11s}{'median(all)':>13s}{'mean(drop 2 termini)':>22s}{'mean(bend<8 deg)':>19s}")
for sc in SC:
    H=[];B=[]
    for f in bysc[sc]:
        tw,hr,sr,bd=du.helical(du.load(f)[0]); H.append(hr);B.append(bd)
    H=np.array(H);B=np.array(B)
    inner=H[:,1:-1]
    keep=H[B<8.0]
    print(f"{du.label(sc):26s}{H.mean():11.2f}{np.median(H):13.2f}{inner.mean():22.2f}{keep.mean():19.2f}")
