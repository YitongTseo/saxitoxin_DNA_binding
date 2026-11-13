import numpy as np, glob, os
from cifutil import residues
from helices import STEMS, load, helical

LB=7.13  # Bjerrum length in water, 25 C, angstrom

print("="*92)
print("AXIAL PHOSPHATE CHARGE DENSITY  (this is the one structural quantity that speaks")
print("directly to an impedance measurement)")
print("="*92)
print("Manning parameter xi = lB / b, where b = axial spacing between phosphates on one strand.")
print("Condensed counterion fraction theta = 1 - 1/xi  (for monovalent salt, xi > 1).\n")
files=sorted(glob.glob('../structures/*_model0.cif'))
tags=[os.path.basename(f).replace('_model0.cif','') for f in files]
Ss={t:load(f) for t,f in zip(tags,files)}
print(f"{'structure':22s}{'b = helical rise':>18s}{'xi':>8s}{'theta':>9s}{'net charge/50 nt':>19s}")
res={}
for t in tags:
    b=np.mean([helical(Ss[t],st)[1].mean() for st in STEMS.values()])
    xi=LB/b; th=1-1/xi
    res[t]=(b,xi,th)
    print(f"{t:22s}{b:16.2f} A{xi:8.2f}{th:9.2f}{-50*(1-th):19.1f} e")
d=res[[t for t in tags if t.startswith('DNA')][0]]
x=np.mean([res[t] for t in tags if t.startswith('XNA')],axis=0)
print(f"\n  DNA    b={d[0]:.2f} A -> xi={d[1]:.2f}, {100*d[2]:.0f}% of backbone charge screened by condensed ions")
print(f"  2'-OMe b={x[0]:.2f} A -> xi={x[1]:.2f}, {100*x[2]:.0f}% screened")
print(f"  => the 2'-OMe helix carries {100*(d[0]/x[0]-1):.0f}% MORE phosphate charge per unit length,")
print(f"     and leaves {abs(50*(1-d[2]) - 50*(1-x[2])):.1f} fewer net elementary charges unscreened over 50 nt.")

print("\n"+"="*92); print("COMPACTNESS / FOOTPRINT (relevant to how much a bound target perturbs a surface film)"); print("="*92)
for t in tags:
    P=np.array([Ss[t][i]['a']["C1'"] for i in sorted(Ss[t])])
    c=P.mean(0); rg=np.sqrt(((P-c)**2).sum(1).mean())
    ext=np.sort(np.linalg.svd(P-c)[1]/np.sqrt(len(P)))[::-1]
    # crude excluded volume from the convex-hull-ish ellipsoid
    vol=4/3*np.pi*np.prod(2*ext)
    dens=50/vol*1000
    print(f"  {t:22s} Rg {rg:5.2f} A   axes {ext[0]:5.1f}/{ext[1]:4.1f}/{ext[2]:4.1f} A   "
          f"ellipsoid vol {vol:7.0f} A^3   {dens:5.2f} phosphates / nm^3")
