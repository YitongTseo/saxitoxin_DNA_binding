"""Figure 2: sugar pucker (polar), helical rise, and linear charge density.
Four groups; every AF3 model (5 seeds x 5 folds = 25 per group) contributes."""
import numpy as np, glob, collections
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pubstyle as ps
import duplexutil as du
ps.apply()

LB = 7.13   # Bjerrum length in water at 25 C, angstrom
bysc=collections.defaultdict(list)
for f in sorted(glob.glob('../structures/*.cif')): bysc[du.scenario(f)].append(f)

P_ALL, P_CHEM, RISE = {}, {}, {}
for sc in ps.GROUPS:
    pk=[]; ch=[]; ri=[]
    for f in bysc[sc]:
        D,chem=du.load(f)
        for s in ('ON1','ON2'):
            p=du.puckers(D,s); pk.append(p)
            ch.append(np.full(p.size, 1 if chem[s]=="2'-OMe" else 0))
        ri.append(du.helical(D)[1].mean())
    P_ALL[sc]=np.concatenate(pk); P_CHEM[sc]=np.concatenate(ch); RISE[sc]=np.array(ri)

rng=np.random.default_rng(1)
fig=plt.figure(figsize=(7.09,3.25))
gs=fig.add_gridspec(1,3,width_ratios=[1.0,1.02,1.02],wspace=0.44,
                    left=0.035,right=0.985,top=0.735,bottom=0.205)

# ---------------- A: pucker on the pseudorotation circle ----------------
ax=fig.add_subplot(gs[0,0],projection='polar')
ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
ax.bar(np.radians(18), 1.0, width=np.radians(36), bottom=0.30, color=ps.OME_C, alpha=.09, lw=0)
ax.bar(np.radians(162),1.0, width=np.radians(36), bottom=0.30, color=ps.DNA_C, alpha=.09, lw=0)
RAD={sc:0.46+0.155*k for k,sc in enumerate(ps.GROUPS)}
_th=np.linspace(0,2*np.pi,400)
for sc in ps.GROUPS:                      # faint guide circle so the rings read as rings
    ax.plot(_th,np.full_like(_th,RAD[sc]),color=ps.FAINT,lw=.45,ls=(0,(1.5,2.5)),zorder=1)
for sc in ps.GROUPS:
    P=P_ALL[sc]; C=P_CHEM[sc]; r=RAD[sc]
    for flag,col in ((0,ps.DNA_C),(1,ps.OME_C)):
        m=C==flag
        if not m.any(): continue
        ax.scatter(np.radians(P[m]), np.full(m.sum(),r)+rng.uniform(-.028,.028,m.sum()),
                   s=1.5, color=col, alpha=.30, edgecolor='none', zorder=3, rasterized=True)
ax.set_ylim(0,1.10); ax.set_yticks([])
ax.set_xticks(np.radians([18,162]))
ax.set_xticklabels(["C3′-endo 18°\n(A-form)","C2′-endo 162°\n(B-form)"],fontsize=7)
ax.tick_params(axis='x',pad=1.5)
ax.grid(color=ps.FAINT,lw=.5); ax.spines['polar'].set_color(ps.FAINT)
ax.set_title("Sugar pucker",fontsize=9,color=ps.INK,pad=13)
ps.panel_letter(ax,'a',dx=-0.10,dy=1.16)
for sc in ps.GROUPS:                      # name each ring ALONG its own arc
    ps.curved_polar_text(ax, ps.NAME[sc].replace(' ',''), RAD[sc], 270,
                         ps.GCOL[sc], 5.9, flip=False)

# ---------------- B: helical rise ----------------
ax2=fig.add_subplot(gs[0,1])
yy=np.arange(4)[::-1]
ax2.axvline(3.4,color=ps.DNA_C,lw=.9,ls=(0,(3,2.5)),alpha=.75,zorder=1)
ax2.axvline(2.6,color=ps.OME_C,lw=.9,ls=(0,(3,2.5)),alpha=.75,zorder=1)
ax2.text(3.4,3.80,"B-form",ha='center',va='bottom',fontsize=7,color=ps.DNA_C)
ax2.text(2.6,3.80,"A-form",ha='center',va='bottom',fontsize=7,color=ps.OME_C)
for k,sc in enumerate(ps.GROUPS):
    v=RISE[sc]; c=ps.GCOL[sc]
    ax2.scatter(v,yy[k]+rng.uniform(-.15,.15,v.size),s=9,color=c,alpha=.45,edgecolor='none',zorder=3)
    ax2.plot([v.mean()-v.std(),v.mean()+v.std()],[yy[k]]*2,color=c,lw=1.6,solid_capstyle='round',zorder=4)
    ax2.scatter([v.mean()],[yy[k]],s=32,color=c,edgecolor='white',linewidth=.9,zorder=5)
    ax2.text(v.mean(),yy[k]+.29,f"{v.mean():.2f}",ha='center',fontsize=7.5,color=ps.INK,fontweight='bold')
ax2.set_yticks(yy); ax2.set_yticklabels([ps.NAME[s] for s in ps.GROUPS],fontsize=7.5)
for k,sc in enumerate(ps.GROUPS):          # chemistry of each strand, under its name
    ax2.annotate(ps.LABEL[sc],xy=(0,yy[k]),xycoords=('axes fraction','data'),xytext=(-5.5,-7.5),
                 textcoords='offset points',ha='right',va='top',fontsize=6.2,color=ps.MUTED)
ax2.set_xlim(2.45,3.60); ax2.set_ylim(-.62,3.72)
ax2.set_xlabel("helical rise per base pair (Å)")
ax2.grid(axis='x',color=ps.FAINT,lw=.5); ax2.set_axisbelow(True)
for sp in ('top','right','left'): ax2.spines[sp].set_visible(False)
ax2.tick_params(axis='y',length=0)
ax2.set_title("Helix geometry",fontsize=9,color=ps.INK,pad=13)
ps.panel_letter(ax2,'b',dx=-0.30,dy=1.16)

# ---------------- C: linear charge density ----------------
ax3=fig.add_subplot(gs[0,2])
for k,sc in enumerate(ps.GROUPS):
    lam=2.0/RISE[sc]                      # two phosphates per rise, e per angstrom
    c=ps.GCOL[sc]
    ax3.scatter(lam,yy[k]+rng.uniform(-.15,.15,lam.size),s=9,color=c,alpha=.45,edgecolor='none',zorder=3)
    ax3.plot([lam.mean()-lam.std(),lam.mean()+lam.std()],[yy[k]]*2,color=c,lw=1.6,solid_capstyle='round',zorder=4)
    ax3.scatter([lam.mean()],[yy[k]],s=32,color=c,edgecolor='white',linewidth=.9,zorder=5)
    xi=LB*lam.mean(); th=1-1/xi
    ax3.text(lam.mean(),yy[k]+.29,f"{lam.mean():.3f}   θ={th:.2f}",ha='center',fontsize=7.5,color=ps.INK,fontweight='bold')
ax3.set_yticks(yy); ax3.set_yticklabels([])
ax3.set_xlim(0.555,0.795); ax3.set_ylim(-.62,3.72)
ax3.set_xlabel("linear charge density  λ  (e Å$^{-1}$)")
ax3.grid(axis='x',color=ps.FAINT,lw=.5); ax3.set_axisbelow(True)
for sp in ('top','right','left'): ax3.spines[sp].set_visible(False)
ax3.tick_params(axis='y',length=0)
axt=ax3.twiny(); axt.set_xlim(*[LB*v for v in ax3.get_xlim()])
axt.set_xlabel("Manning parameter  ξ = $l_B$λ",labelpad=4)
for sp in ('right','left'): axt.spines[sp].set_visible(False)
axt.spines['bottom'].set_visible(False)
ax3.set_title("Backbone charge",fontsize=9,color=ps.INK,pad=26)
ps.panel_letter(ax3,'c',dx=-0.10,dy=1.30)

fig.legend(handles=[Line2D([],[],marker='o',ls='',ms=5,mfc=ps.DNA_C,mec='none',label='DNA strand (ON1, ON2) / all-DNA duplex'),
                    Line2D([],[],marker='o',ls='',ms=5,mfc=ps.OME_C,mec='none',label="2′-OMe strand (mON1, mON2) / 2′-OMe-containing duplex")],
           loc='upper left',bbox_to_anchor=(0.035,0.998),frameon=False,ncol=2,
           handletextpad=0.4,columnspacing=1.6,fontsize=7.8)
fig.text(0.985,0.008,"a: every sugar, all 25 models per group (600 residues).   "
                     "b, c: one point per model, bar = mean ± s.d.   θ = condensed counterion fraction.",
         fontsize=6.8,color=ps.MUTED,ha='right',va='bottom')
ps.save(fig,'fig2_pucker_rise_charge')
for sc in ps.GROUPS:
    lam=2.0/RISE[sc]; xi=LB*lam.mean()
    print(f"  {ps.NAME[sc]:14s} {ps.LABEL[sc]:18s} rise {RISE[sc].mean():.2f}±{RISE[sc].std():.2f}  "
          f"lambda {lam.mean():.3f}±{lam.std():.3f} e/A  xi {xi:.2f}  theta {1-1/xi:.3f}")
