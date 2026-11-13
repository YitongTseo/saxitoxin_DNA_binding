import numpy as np, glob, collections
import duplexutil as du

LB=7.13   # Bjerrum length, water, 25 C
SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)

print("="*104)
print("1)  MANNING CONDENSATION, WORKED THROUGH FOR THE FOUR DUPLEXES")
print("="*104)
print(f"{'duplex':22s}{'rise':>7s}{'b=rise/2':>10s}{'lambda':>9s}{'xi':>7s}{'theta':>8s}"
      f"{'lam_eff':>10s}{'length/12bp':>13s}{'Q_eff':>9s}")
print(f"{'':22s}{'(A)':>7s}{'(A)':>10s}{'(e/A)':>9s}{'':>7s}{'':>8s}{'(e/A)':>10s}{'(A)':>13s}{'(e)':>9s}")
R={}
for sc in SC:
    rise=np.mean([du.helical(du.load(f)[0])[1].mean() for f in bysc[sc]])
    b=rise/2; lam=1/b; xi=LB*lam; th=1-1/xi
    lam_eff=lam*(1-th); L=12*rise; Qeff=lam_eff*L
    R[sc]=dict(rise=rise,b=b,lam=lam,xi=xi,th=th,lam_eff=lam_eff,L=L,Q=Qeff)
    print(f"{du.label(sc):22s}{rise:7.2f}{b:10.3f}{lam:9.3f}{xi:7.2f}{th:8.3f}"
          f"{lam_eff:10.4f}{L:13.1f}{Qeff:9.2f}")

print("\n  Sanity check against the textbook: canonical B-DNA, rise 3.40 A")
b=1.70; xi=LB/b; print(f"    b=1.700 A -> xi={xi:.2f}, theta={1-1/xi:.3f}  (literature: ~0.76) OK")

print("\n"+"="*104)
print("2)  THE SUBTLETY: effective LINEAR charge density is the same for all four")
print("="*104)
print("  lambda_eff = lambda*(1-theta) = lambda/xi = lambda/(lB*lambda) = 1/lB  -- independent of lambda.")
print(f"  1/lB = {1/LB:.4f} e/A for every one of them:")
for sc in SC: print(f"    {du.label(sc):22s} lambda_eff = {R[sc]['lam_eff']:.4f} e/A")
print("\n  So Manning condensation RENORMALISES every strongly charged polyelectrolyte to the")
print("  same effective linear charge density. The far-field line-charge density does NOT differ.")
print("  What differs is the LENGTH over which the same 24 phosphates are distributed:")
d,x=R['DNA-DNA'],R['XNA-XNA']
print(f"    DNA:DNA      12 bp spans {d['L']:.1f} A  -> residual charge {d['Q']:.2f} e")
print(f"    2'-OMe:2'-OMe 12 bp spans {x['L']:.1f} A  -> residual charge {x['Q']:.2f} e")
print(f"    the duplex is {100*(1-x['L']/d['L']):.0f}% shorter, so it carries {100*(1-x['Q']/d['Q']):.0f}% less residual charge")

print("\n"+"="*104)
print("3)  HOW A SMALL INTERFACIAL CHANGE BECOMES A HUGE Rct CHANGE")
print("="*104)
RT_F=25.693  # mV at 25 C
print("  An anionic probe is Boltzmann-excluded from a negative film:")
print("     c_surface = c_bulk * exp(-|z| e |phi| / kT)   and   Rct ~ 1/c_surface")
print("     => Rct2/Rct1 = exp(|z| * d|phi| / (RT/F)),  RT/F = 25.7 mV at 25 C\n")
for ratio in (10,100,800,1000):
    for z in (3,4):
        dphi=RT_F*np.log(ratio)/z
        print(f"    Rct ratio {ratio:5d} with z={z}  needs d(phi) = {dphi:5.1f} mV")
    print()
print("  So the 800x you measured corresponds to only ~50-60 mV of extra electrostatic barrier.")

print("\n"+"="*104)
print("4)  DEBYE SCREENING -- the knob that separates electrostatic from steric mechanisms")
print("="*104)
print("  kappa^-1 = 0.304 nm / sqrt(I[M])  for a 1:1 electrolyte at 25 C\n")
print(f"    {'ionic strength':>16s}{'Debye length':>15s}{'vs duplex radius ~1.0 nm':>28s}")
for I in (0.001,0.01,0.05,0.15,0.5,1.0):
    k=0.304/np.sqrt(I)
    tag = "electrostatics dominate" if k>1.5 else ("comparable" if k>0.7 else "electrostatics screened out")
    print(f"    {I*1000:13.0f} mM{k:13.2f} nm{tag:>28s}")
print(f"\n  Duplex length: DNA:DNA {d['L']/10:.1f} nm, 2'-OMe {x['L']/10:.1f} nm")
