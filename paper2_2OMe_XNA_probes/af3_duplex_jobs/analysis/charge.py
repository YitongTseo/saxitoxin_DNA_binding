import numpy as np, glob, collections
import duplexutil as du
LB=7.13
SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)
print("="*96)
print("AXIAL CHARGE DENSITY OF THE DUPLEX  (relevant to the EIS double layer)")
print("="*96)
print("A duplex carries TWO phosphates per rise, so the axial charge spacing is b = rise/2.")
print("Manning xi = lB/b; condensed counterion fraction theta = 1 - 1/xi.")
print("Sanity check: canonical B-DNA (rise 3.4) gives xi = 4.19, theta = 0.76 -- the textbook value.\n")
print(f"{'duplex':24s}{'rise':>8s}{'b=rise/2':>11s}{'xi':>7s}{'theta':>8s}{'unscreened charge / 12 bp':>27s}")
res={}
for sc in SC:
    r=np.mean([du.helical(du.load(f)[0])[1].mean() for f in bysc[sc]])
    b=r/2; xi=LB/b; th=1-1/xi; q=24*(1-th)
    res[sc]=(r,xi,th,q)
    print(f"{du.label(sc):24s}{r:8.2f}{b:11.3f}{xi:7.2f}{th:8.3f}{-q:24.2f} e")
d=res['DNA-DNA']; x=res['XNA-XNA']; h=np.mean([res['XNA-DNA'][3],res['DNA-XNA'][3]])
print(f"\n  B-form DNA:DNA leaves {d[3]:.2f} e unscreened per 12 bp.")
print(f"  One 2'-OMe strand   -> {h:.2f} e  ({100*(h/d[3]-1):+.0f}%)")
print(f"  Both 2'-OMe strands -> {x[3]:.2f} e  ({100*(x[3]/d[3]-1):+.0f}%)")
print(f"\n  Linear charge density rises {100*(d[0]/x[0]-1):.0f}% from B-form to the fully 2'-OMe duplex,")
print("  and essentially all of that shift is already achieved with a SINGLE modified strand.")
