import numpy as np, glob, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from cifutil import residues
from kabsch import kabsch
from helices import STEMS, load, helical

DNA_C="#2a78d6"; XNA_C="#eb6834"
INK="#0b0b0b"; INK2="#52514e"; MUTED="#8a8a86"; SURF="#fcfcfb"
COMMON=["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]

files=sorted(glob.glob('../structures/*_model0.cif'))
tags=[os.path.basename(f).replace('_model0.cif','') for f in files]
R={t:residues(f) for t,f in zip(tags,files)}
dna=[t for t in tags if t.startswith('DNA')][0]
xnas=[t for t in tags if t.startswith('XNA')]

def allc(t): return np.array([R[t][i]['atoms'][n] for i in sorted(R[t]) for n in COMMON])
def c1(t):  return np.array([R[t][i]['atoms']["C1'"] for i in sorted(R[t])])

# superimpose every XNA onto DNA on the common atom set (same as the PyMOL pair_fit)
T={dna:c1(dna)}
for t in xnas:
    Rm,tr,_=kabsch(allc(t),allc(dna)); T[t]=c1(t)@Rm.T+tr

# project onto the DNA model's two principal axes so both panels share one frame
ref=T[dna]; ctr=ref.mean(0); V=np.linalg.svd(ref-ctr)[2]
proj=lambda P:(P-ctr)@V[:2].T

def spline(P,k=12):
    n=len(P); tt=np.arange(n); ff=np.linspace(0,n-1,n*k)
    return np.column_stack([np.interp(ff,tt,P[:,d]) for d in range(P.shape[1])])

fig=plt.figure(figsize=(12.5,6.6),dpi=200,facecolor=SURF)
gs=fig.add_gridspec(1,2,width_ratios=[1.55,1],wspace=0.22,left=0.03,right=0.965,top=0.70,bottom=0.09)

# ---- Panel A: superimposed backbone traces ----
ax=fig.add_subplot(gs[0,0],facecolor=SURF); ax.set_aspect('equal'); ax.axis('off')
for t in [dna]+xnas:
    isdna=t.startswith('DNA'); col=DNA_C if isdna else XNA_C
    P=proj(T[t]); S=spline(P)
    ax.plot(S[:,0],S[:,1],color=col,lw=2.6 if isdna else 1.5,
            alpha=1.0 if isdna else 0.5,solid_capstyle='round',zorder=3 if isdna else 2)
# thicken + label the three conserved stems on the DNA and on XNA seed1
for t,lw,al,z in [(dna,6.5,0.30,1),(xnas[0],5.0,0.30,1)]:
    P=proj(T[t]); col=DNA_C if t.startswith('DNA') else XNA_C
    for nm,st in STEMS.items():
        for strand in [[p[0] for p in st],[p[1] for p in st]]:
            idx=[i-1 for i in sorted(strand)]
            ax.plot(P[idx,0],P[idx,1],color=col,lw=lw,alpha=al,solid_capstyle='round',zorder=z)
Pd=proj(T[dna])
ROMAN=["I","II","III"]
for (nm,st),rn in zip(STEMS.items(),ROMAN):
    idx=[i-1 for p in st for i in p]
    c=Pd[idx].mean(0)
    ax.text(c[0],c[1],rn,fontsize=11,fontweight='bold',color=INK,
            ha='center',va='center',zorder=6,
            bbox=dict(boxstyle='circle,pad=0.30',fc=SURF,ec=MUTED,lw=0.9,alpha=0.95))
ax.set_title("A  Backbone traces superimposed (C1′), same frame",
             fontsize=11.5,color=INK,pad=14,loc='left',fontweight='bold')

# ---- Panel B: inter-stem axis angles ----
ax2=fig.add_subplot(gs[0,1],facecolor=SURF)
Ss={t:load(f) for t,f in zip(tags,files)}
names=list(STEMS); labels=["I vs II","I vs III","II vs III"]
combos=[(0,1),(0,2),(1,2)]
y=np.arange(3)[::-1]
for k,t in enumerate([dna]+xnas):
    isdna=t.startswith('DNA')
    vals=[]
    for a,b in combos:
        ax1=helical(Ss[t],STEMS[names[a]])[3]; ax3=helical(Ss[t],STEMS[names[b]])[3]
        vals.append(np.degrees(np.arccos(np.clip(abs(np.dot(ax1,ax3)),-1,1))))
    off=0.20 if isdna else -0.02-0.13*(k-1)
    ax2.scatter(vals,y+off,s=100 if isdna else 78,color=DNA_C if isdna else XNA_C,
                edgecolor=SURF,linewidth=1.4,zorder=4)
ax2.set_yticks(y); ax2.set_yticklabels(labels,fontsize=10.5,color=INK2)
ax2.set_xlabel("angle between stem helical axes (°)",fontsize=9.5,color=INK2)
ax2.set_xlim(0,80); ax2.set_ylim(-0.6,2.6)
ax2.grid(axis='x',color=MUTED,alpha=0.25,linewidth=0.6); ax2.set_axisbelow(True)
for s in ('top','right','left'): ax2.spines[s].set_visible(False)
ax2.spines['bottom'].set_color(MUTED); ax2.spines['bottom'].set_alpha(0.5)
ax2.tick_params(colors=INK2,labelsize=9.5,length=0)
ax2.annotate("nearly coaxial in DNA,\nsplayed in every 2′-OMe model",
             xy=(9.5,0.18),xytext=(15,0.60),fontsize=9,color=INK2,ha='left',
             arrowprops=dict(arrowstyle='-',color=MUTED,lw=0.9,connectionstyle="arc3,rad=-0.3"))
ax2.set_title("B  How the three arms are packed",fontsize=11.5,color=INK,pad=14,loc='left',fontweight='bold')

fig.legend(handles=[Line2D([],[],color=DNA_C,lw=3,label='unmodified DNA'),
                    Line2D([],[],color=XNA_C,lw=3,label="fully 2′-O-methyl RNA (3 seeds)")],
           loc='upper left',bbox_to_anchor=(0.03,0.845),frameon=False,fontsize=10,
           labelcolor=INK2,ncol=2,handletextpad=0.6,columnspacing=2.2)
fig.suptitle("Same three stems, packed differently",fontsize=14,color=INK,x=0.03,ha='left',y=0.965,fontweight='bold')
fig.text(0.03,0.895,"Superimposed on 450 backbone/sugar atoms common to both chemistries; global RMSD 9.9–11.2 Å.",
         fontsize=9.5,color=MUTED,ha='left')
fig.savefig('../figures/fig6_fold_comparison.png',facecolor=SURF)
print("wrote ../figures/fig6_fold_comparison.png")
