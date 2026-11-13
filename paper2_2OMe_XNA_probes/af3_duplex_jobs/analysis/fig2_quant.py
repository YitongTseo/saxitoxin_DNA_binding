import numpy as np, glob, collections, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import duplexutil as du
from kabsch import kabsch

DNA_C="#2a78d6"; OME_C="#eb6834"; INK="#0b0b0b"; INK2="#52514e"; MUTED="#8a8a86"; SURF="#fcfcfb"
SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
SHORT={'DNA-DNA':'DNA : DNA','XNA-DNA':"2'-OMe : DNA",'DNA-XNA':"DNA : 2'-OMe",'XNA-XNA':"2'-OMe : 2'-OMe"}
COMMON=["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)

rng=np.random.default_rng(0)
fig=plt.figure(figsize=(13.5,6.2),dpi=200,facecolor=SURF)
gs=fig.add_gridspec(1,3,width_ratios=[1.62,1,0.92],wspace=0.30,left=0.175,right=0.982,top=0.70,bottom=0.155)

# ---------------- A: pucker by strand ----------------
ax=fig.add_subplot(gs[0,0],facecolor=SURF)
ax.axvspan(0,36,color=OME_C,alpha=.06,lw=0); ax.axvspan(144,180,color=DNA_C,alpha=.06,lw=0)
ax.text(18,8.40,"C3′-endo\n(A-form)",ha='center',va='top',fontsize=9,color=OME_C,fontweight='600')
ax.text(162,8.40,"C2′-endo\n(B-form)",ha='center',va='top',fontsize=9,color=DNA_C,fontweight='600')
rows=[]
for sc in SC:
    D0,chem=du.load(bysc[sc][0])
    for s in ('ON1','ON2'):
        P=np.concatenate([du.puckers(du.load(f)[0],s) for f in bysc[sc]])
        rows.append((sc,s,chem[s],P))
y=np.arange(len(rows))[::-1]
for k,(sc,s,ch,P) in enumerate(rows):
    c=OME_C if ch=="2'-OMe" else DNA_C
    ax.scatter(P, y[k]+rng.uniform(-.17,.17,P.size), s=5.5, color=c, alpha=.30,
               edgecolor='none', zorder=3)
    med=np.degrees(np.angle(np.mean(np.exp(1j*np.radians(P)))))%360
    ax.scatter([med],[y[k]],s=95,color=c,edgecolor=SURF,linewidth=1.5,zorder=5)
    ax.text(med+7,y[k],f"{med:.0f}°",ha='left',va='center',fontsize=9.5,color=INK,
            fontweight='600',zorder=6)
ax.set_yticks(y)
ax.set_yticklabels([f"{s} · {ch}" for _,s,ch,_ in rows],fontsize=9.5,color=INK2)
for k,(sc,s,ch,_) in enumerate(rows):
    if s=='ON1':
        ax.text(-0.42,(y[k]+y[k+1])/2,SHORT[sc],transform=ax.get_yaxis_transform(),
                ha='left',va='center',fontsize=9.5,color=INK,fontweight='600',clip_on=False)
ax.set_xlim(0,180); ax.set_ylim(-.7,8.5); ax.set_xticks([0,36,72,108,144,180])
ax.set_xlabel("sugar pucker, pseudorotation phase angle P (°)",fontsize=10,color=INK2)
ax.grid(axis='x',color=MUTED,alpha=.2,lw=.6); ax.set_axisbelow(True)
for sp in ('top','right','left'): ax.spines[sp].set_visible(False)
ax.spines['bottom'].set_color(MUTED); ax.spines['bottom'].set_alpha(.5)
ax.tick_params(colors=INK2,labelsize=9.5,length=0)
ax.set_title("A   Every sugar, both strands",fontsize=11.5,fontweight='bold',color=INK,pad=10,loc='left')

# ---------------- B: helical rise ----------------
ax2=fig.add_subplot(gs[0,1],facecolor=SURF)
ax2.axvline(3.4,color=DNA_C,lw=1.3,ls=(0,(4,3)),alpha=.6); ax2.axvline(2.6,color=OME_C,lw=1.3,ls=(0,(4,3)),alpha=.6)
ax2.text(3.38,-0.48,"ideal B\n3.4 Å",ha='center',va='bottom',fontsize=8.5,color=DNA_C)
ax2.text(2.62,-0.48,"ideal A\n2.6 Å",ha='center',va='bottom',fontsize=8.5,color=OME_C)
yy=np.arange(4)[::-1]
for k,sc in enumerate(SC):
    v=np.array([du.helical(du.load(f)[0])[1].mean() for f in bysc[sc]])
    c=DNA_C if sc=='DNA-DNA' else OME_C
    ax2.scatter(v, yy[k]+rng.uniform(-.13,.13,v.size), s=26, color=c, alpha=.5, edgecolor='none', zorder=3)
    ax2.scatter([v.mean()],[yy[k]],s=115,color=c,edgecolor=SURF,linewidth=1.6,zorder=5)
    ax2.text(v.mean(),yy[k]+.30,f"{v.mean():.2f} Å",ha='center',fontsize=9.5,color=INK,fontweight='600')
ax2.set_yticks(yy); ax2.set_yticklabels([SHORT[s] for s in SC],fontsize=9.5,color=INK2)
ax2.set_xlim(2.35,3.65); ax2.set_ylim(-1.05,3.62)
ax2.set_xlabel("helical rise per base pair (Å)",fontsize=10,color=INK2)
ax2.grid(axis='x',color=MUTED,alpha=.2,lw=.6); ax2.set_axisbelow(True)
for sp in ('top','right','left'): ax2.spines[sp].set_visible(False)
ax2.spines['bottom'].set_color(MUTED); ax2.spines['bottom'].set_alpha(.5)
ax2.tick_params(colors=INK2,labelsize=9.5,length=0)
ax2.set_title("B   Helix geometry",fontsize=11.5,fontweight='bold',color=INK,pad=10,loc='left')

# ---------------- C: RMSD to the B-form duplex ----------------
ax3=fig.add_subplot(gs[0,2],facecolor=SURF)
def coords(f):
    D,_=du.load(f)
    return np.array([D[s][i]['atoms'][n] for s in ('ON1','ON2') for i in sorted(D[s]) for n in COMMON])
C={f:coords(f) for f in sum(bysc.values(),[])}
ref=bysc['DNA-DNA']
for k,sc in enumerate(SC):
    v=np.array([kabsch(C[f],C[r])[2] for f in bysc[sc] for r in ref if f!=r])
    c=DNA_C if sc=='DNA-DNA' else OME_C
    ax3.scatter(v, yy[k]+rng.uniform(-.13,.13,v.size), s=7, color=c, alpha=.22, edgecolor='none', zorder=3)
    ax3.scatter([v.mean()],[yy[k]],s=115,color=c,edgecolor=SURF,linewidth=1.6,zorder=5)
    ax3.text(v.mean(),yy[k]+.30,f"{v.mean():.2f} Å",ha='center',fontsize=9.5,color=INK,fontweight='600')
ax3.set_yticks(yy); ax3.set_yticklabels([]); ax3.set_xlim(-0.3,6.6); ax3.set_ylim(-1.05,3.62)
ax3.set_xlabel("RMSD to the B-form DNA:DNA\nensemble (Å, 216 atoms)",fontsize=10,color=INK2)
ax3.grid(axis='x',color=MUTED,alpha=.2,lw=.6); ax3.set_axisbelow(True)
for sp in ('top','right','left'): ax3.spines[sp].set_visible(False)
ax3.spines['bottom'].set_color(MUTED); ax3.spines['bottom'].set_alpha(.5)
ax3.tick_params(colors=INK2,labelsize=9.5,length=0)
ax3.set_title("C   Distance from B-form",fontsize=11.5,fontweight='bold',color=INK,pad=10,loc='left')

fig.legend(handles=[Line2D([],[],marker='o',ls='',ms=9,mfc=DNA_C,mec=SURF,label='DNA strand / DNA:DNA duplex'),
                    Line2D([],[],marker='o',ls='',ms=9,mfc=OME_C,mec=SURF,label="2'-OMe-containing")],
           loc='upper left',bbox_to_anchor=(0.012,0.812),frameon=False,fontsize=10,
           labelcolor=INK2,ncol=2,handletextpad=.6,columnspacing=2.4)
fig.suptitle("One 2′-OMe strand is enough: the partnering DNA strand is pulled into A-form too",
             fontsize=14.5,fontweight='bold',color=INK,x=0.012,ha='left',y=0.965)
fig.text(0.012,0.885,"25 AF3 models per scenario (5 seeds × 5 models). Small marks are individual "
                     "residues (A) or models (B, C); large marks are means.",
         fontsize=9.5,color=MUTED,ha='left')
fig.savefig('../figures/fig2_pucker_rise_rmsd.png',facecolor=SURF)
print("wrote ../figures/fig2_pucker_rise_rmsd.png")
