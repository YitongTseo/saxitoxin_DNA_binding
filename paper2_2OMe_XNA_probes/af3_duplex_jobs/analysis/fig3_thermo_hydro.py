"""Figure 3: predicted hybridisation thermodynamics and hydrodynamics of the four duplexes.

Panel A  melting curves (NN thermodynamics, sequence-based -- NOT from the structures)
Panel B  dG37 with the estimate uncertainty made explicit
Panel C  diffusion and tumbling time (shell model on the AF3 coordinates)
"""
import os, math
import numpy as np
import matplotlib.pyplot as plt
import pubstyle as ps
from pubstyle import LABEL, NAME, STRANDS, GROUPS, GCOL, DNA_C, OME_C, INK, INK2, MUTED, FAINT
import thermo as th
import hydro as hy

NA, CT, TA = 0.150, 2e-6, 25.0
CACHE = '_cache_hydro.npy'

ps.apply()

T_C = np.linspace(5, 95, 400)
therm = {sc: {b: th.analyse(sc, NA, CT, TA, b) for b in ('low', 'best', 'high')}
         for sc in GROUPS}

if os.path.exists(CACHE):
    hyd = np.load(CACHE, allow_pickle=True).item()
else:
    hyd = hy.run(TA)
    np.save(CACHE, hyd)

fig = plt.figure(figsize=(178 / 25.4, 58 / 25.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.0, 1.05], wspace=0.42)
axA, axB, axC = (fig.add_subplot(gs[0, i]) for i in range(3))

# ---------------------------------------------------------------- A: melting curves
LS = {'DNA-DNA': '-', 'XNA-DNA': '-', 'DNA-XNA': '--', 'XNA-XNA': '-'}
LW = {'DNA-DNA': 1.6, 'XNA-DNA': 1.2, 'DNA-XNA': 1.2, 'XNA-XNA': 1.6}
for sc in GROUPS:
    r = therm[sc]['best']
    y = th.melting_curve(r, CT, T_C)
    axA.plot(T_C, y, LS[sc], color=GCOL[sc], lw=LW[sc], label=NAME[sc],
             alpha=1.0 if sc in ('DNA-DNA', 'XNA-XNA') else 0.85)
    if sc != 'DNA-DNA':                                   # estimate band on Tm
        lo, hi = therm[sc]['low']['tm_C'], therm[sc]['high']['tm_C']
        axA.plot([lo, hi], [0.5, 0.5], color=GCOL[sc], lw=3.0, alpha=0.22,
                 solid_capstyle='butt', zorder=0)
    axA.plot([r['tm_C']], [0.5], 'o', color=GCOL[sc], ms=3.4, mec='white', mew=0.6, zorder=5)
axA.axhline(0.5, color=FAINT, lw=0.6, zorder=0)
axA.set_xlabel('temperature (°C)')
axA.set_ylabel('fraction hybridised')
axA.set_xlim(5, 95); axA.set_ylim(-0.02, 1.02)
axA.legend(frameon=False, loc='lower left', handlelength=1.6, borderpad=0.1,
           labelspacing=0.25, fontsize=6.8)
axA.text(0.98, 0.44, f'{NA*1e3:.0f} mM Na$^+$\n{CT*1e6:g} µM total strand',
         transform=axA.transAxes, ha='right', va='top', fontsize=6.5, color=MUTED)
ps.panel_letter(axA, 'a', dx=-0.20)

# ------------------------------------------------------------------------ B: dG37
x = np.arange(4)
g = np.array([therm[sc]['best']['dG37'] for sc in GROUPS])
lo = np.array([therm[sc]['low']['dG37'] for sc in GROUPS])
hi = np.array([therm[sc]['high']['dG37'] for sc in GROUPS])
err = np.vstack([np.abs(g - np.minimum(lo, hi)), np.abs(np.maximum(lo, hi) - g)])
bars = axB.bar(x, g, 0.62, color=[GCOL[s] for s in GROUPS],
               edgecolor='white', linewidth=0.5)
bars[0].set_hatch('')
for i, sc in enumerate(GROUPS):
    if sc != 'DNA-DNA':
        bars[i].set_alpha(0.62)
axB.errorbar(x, g, yerr=err, fmt='none', ecolor=INK2, elinewidth=0.8, capsize=2.2)
for i, v in enumerate(g):
    axB.text(i, -0.9, f'{v:.1f}', ha='center', va='bottom', fontsize=6.6, color='white')
axB.set_xticks(x)
axB.set_xticklabels(['\n'.join(STRANDS[sc]) for sc in GROUPS], fontsize=6.6)
axB.set_ylabel('Δ$G$°$_{37}$  (kcal mol$^{-1}$)')
axB.set_ylim(0, -27)
axB.axhline(0, color=INK2, lw=0.7)
axB.text(0.03, 0.97, 'solid  SantaLucia 98\nfaded  estimate — no NN\n          set exists for 2′-OMe',
         transform=axB.transAxes, ha='left', va='top', fontsize=6.2, color=MUTED,
         linespacing=1.35)
ps.panel_letter(axB, 'b', dx=-0.30)

# -------------------------------------------------------------- C: hydrodynamics
Dt  = np.array([hyd[sc]['shell']['Dt'][0] * 1e10 for sc in GROUPS])
tau = np.array([hyd[sc]['shell']['tau_c'][0] * 1e9 for sc in GROUPS])
axC.bar(x - 0.19, Dt, 0.34, color=[GCOL[s] for s in GROUPS], edgecolor='white', lw=0.5)
axC.set_ylabel('$D_t$  (10$^{-6}$ cm$^2$ s$^{-1}$)', color=INK2)
axC.set_ylim(0, 2.05)
axC.set_yticks([0, 0.5, 1.0, 1.5])
for i, v in enumerate(Dt):
    d = v / Dt[0] - 1
    axC.text(i - 0.19, v + 0.04, '—' if i == 0 else f'{d:+.1%}',
             ha='center', va='bottom', fontsize=6.0, color=MUTED)
axC2 = axC.twinx()
axC2.bar(x + 0.19, tau, 0.34, color='none', edgecolor=INK2, lw=0.9, hatch='////')
axC2.set_ylabel(r'$\tau_c$  (ns)', color=INK2)
axC2.set_ylim(0, 8.9)
axC2.set_yticks([0, 2, 4, 6])
axC2.tick_params(axis='y', colors=INK2)
axC2.spines['top'].set_visible(False)
axC.set_xticks(x)
axC.set_xticklabels(['\n'.join(STRANDS[sc]) for sc in GROUPS], fontsize=6.6)
axC.text(0.02, 0.99, 'filled  $D_t$ (left)\nhatched  $τ_c$ (right)', transform=axC.transAxes,
         ha='left', va='top', fontsize=6.2, color=MUTED, linespacing=1.35)
ps.panel_letter(axC, 'c', dx=-0.30)

for a in (axA, axB, axC):
    a.spines['top'].set_visible(False)
    a.spines['right'].set_visible(False)
axC.spines['right'].set_visible(True)

ps.save(fig, 'fig3_thermo_hydro')
print('wrote ../figures/fig3_thermo_hydro.{png,pdf}')
