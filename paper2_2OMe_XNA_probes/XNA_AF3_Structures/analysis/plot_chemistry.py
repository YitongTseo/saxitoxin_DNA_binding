import numpy as np, glob, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from cifutil import residues, pseudorotation
from helices import STEMS, load, helical   # reuse

DNA_C="#2a78d6"; XNA_C="#eb6834"
INK="#0b0b0b"; INK2="#52514e"; MUTED="#8a8a86"; SURF="#fcfcfb"

files=sorted(glob.glob('../structures/*_model0.cif'))
tags=[os.path.basename(f).replace('_model0.cif','') for f in files]
rows=[]
for t,f in zip(tags,files):
    res=residues(f)
    P=np.array([pseudorotation(res[i]['atoms'])[0] for i in sorted(res)])
    rows.append((t,P))

fig=plt.figure(figsize=(12.5,6.4), dpi=200, facecolor=SURF)
gs=fig.add_gridspec(1,2,width_ratios=[1.1,1],wspace=0.30,left=0.045,right=0.975,top=0.715,bottom=0.10)

# ---- Panel A: sugar pucker on the pseudorotation circle ----
ax=fig.add_subplot(gs[0,0],projection='polar',facecolor=SURF)
ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
# shade the two canonical domains
ax.bar(np.radians(18),1.0,width=np.radians(72),bottom=0.28,color=MUTED,alpha=0.11,edgecolor='none')
ax.bar(np.radians(162),1.0,width=np.radians(72),bottom=0.28,color=MUTED,alpha=0.11,edgecolor='none')
for t,P in rows:
    isdna=t.startswith('DNA')
    r=0.45 if isdna else (0.72 + 0.10*['XNA_2OMe_seed1','XNA_2OMe_seed2','XNA_2OMe_seed3'].index(t))
    ax.scatter(np.radians(P), np.full_like(P,r), s=26,
               color=DNA_C if isdna else XNA_C, alpha=0.8,
               edgecolor=SURF, linewidth=0.7, zorder=3)
ax.set_ylim(0,1.28); ax.set_yticks([])
ax.set_xticks(np.radians([18,90,162,270]))
ax.set_xticklabels(["C3'-endo, 18°\n(A-form)","90°","C2'-endo, 162°\n(B-form)","270°"],
                   fontsize=9,color=INK2)
ax.tick_params(axis='x',pad=8)
ax.grid(color=MUTED,alpha=0.28,linewidth=0.6)
ax.spines['polar'].set_color(MUTED); ax.spines['polar'].set_alpha(0.4)
ax.set_title("A  Sugar pucker, all 50 residues",
             fontsize=11.5,color=INK,pad=26,loc='left',fontweight='bold')

# ---- Panel B: helical rise per stem ----
ax2=fig.add_subplot(gs[0,1],facecolor=SURF)
Ss={t:load(f) for t,f in zip(tags,files)}
stemnames=list(STEMS)
x=np.arange(len(stemnames))
for k,t in enumerate(tags):
    isdna=t.startswith('DNA')
    vals=[helical(Ss[t],STEMS[s])[1].mean() for s in stemnames]
    off=(-0.26 if isdna else -0.02+0.15*(k-1))
    ax2.scatter(x+off, vals, s=95, color=DNA_C if isdna else XNA_C,
                edgecolor=SURF, linewidth=1.4, zorder=4)
ax2.axhline(3.4,color=DNA_C,lw=1.4,ls=(0,(4,3)),alpha=0.55,zorder=1)
ax2.axhline(2.6,color=XNA_C,lw=1.4,ls=(0,(4,3)),alpha=0.55,zorder=1)
ax2.text(2.52,3.44,"ideal B-form 3.4 Å",fontsize=8.5,color=DNA_C,ha='right',va='bottom')
ax2.text(2.52,2.56,"ideal A-form 2.6 Å",fontsize=8.5,color=XNA_C,ha='right',va='top')
ax2.set_xticks(x); ax2.set_xticklabels(["Stem I\n1-6 / 45-50","Stem II\n13-15 / 22-24","Stem III\n31-33 / 41-43"],fontsize=9,color=INK2)
ax2.set_ylabel("mean helical rise per base pair (Å)",fontsize=9.5,color=INK2)
ax2.set_ylim(2.1,3.85); ax2.set_xlim(-0.55,2.6)
ax2.grid(axis='y',color=MUTED,alpha=0.25,linewidth=0.6); ax2.set_axisbelow(True)
for s in ('top','right'): ax2.spines[s].set_visible(False)
for s in ('left','bottom'): ax2.spines[s].set_color(MUTED); ax2.spines[s].set_alpha(0.5)
ax2.tick_params(colors=INK2,labelsize=9)
ax2.set_title("B  Helical rise in the three conserved stems",fontsize=11.5,color=INK,pad=26,loc='left',fontweight='bold')

from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([],[],marker='o',ls='',ms=8,mfc=DNA_C,mec=SURF,label='unmodified DNA (1 job)'),
                    Line2D([],[],marker='o',ls='',ms=8,mfc=XNA_C,mec=SURF,label="fully 2'-O-methyl RNA (3 jobs)")],
           loc='upper left',bbox_to_anchor=(0.045,0.855),frameon=False,fontsize=10,labelcolor=INK2,ncol=2,
           handletextpad=0.5,columnspacing=2.2)
fig.suptitle("AlphaFold 3 built genuine B-form DNA and genuine A-form 2'-OMe RNA",
             fontsize=14,color=INK,x=0.045,ha='left',y=0.965,fontweight='bold')
fig.text(0.045,0.905,"Same 50-nt saxitoxin aptamer sequence; top-ranked AF3 model of each job.",
         fontsize=9.5,color=MUTED,ha='left')
fig.savefig('../figures/fig5_pucker_and_rise.png',facecolor=SURF)
print("wrote ../figures/fig5_pucker_and_rise.png")

# table view
print("\nTABLE VIEW")
print(f"{'structure':22s}{'% North (C3-endo)':>20s}{'median P (deg)':>17s}"+"".join(f"{'rise '+s[:6]:>14s}" for s in stemnames))
for t,P in rows:
    north=100*((P<90)|(P>270)).mean()
    med=np.degrees(np.angle(np.mean(np.exp(1j*np.radians(P)))))%360
    print(f"{t:22s}{north:>19.0f}%{med:>17.1f}"+"".join(f"{helical(Ss[t],STEMS[s])[1].mean():>14.2f}" for s in stemnames))
