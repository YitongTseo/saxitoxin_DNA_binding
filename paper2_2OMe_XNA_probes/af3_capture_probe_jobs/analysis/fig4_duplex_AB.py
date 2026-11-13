"""Figure 4: is each duplex A- or B-form? Sugar pucker on the pseudorotation wheel, per-step
rise/twist along the helix, the delta/chi backbone-torsion diagnostic, and groove widths."""
import numpy as np, glob, collections
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pubstyle as ps, strandutil as su, helixutil as hu
from cifutil import torsion, chi
ps.apply(); rng=np.random.default_rng(1)
DUP=['duplex_capture_on_sxta4','duplex_capture_mon_sxta4']
LAB={'duplex_capture_on_sxta4':'Capture ON : sxtA4  (DNA : DNA)','duplex_capture_mon_sxta4':"Capture mON : sxtA4  (2'-OMe : DNA)"}
by={d:sorted(glob.glob(f'../structures/{d}_seed*_model*.cif')) for d in DUP}
# ---- collect
PK={}; TOR={}; RISE={}; TW={}; MIN={}; MAJ={}
for d in DUP:
    for s in ('CAP','SXT'): PK[(d,s)]=[]; TOR[(d,s)]=[]
    RISE[d]=[];TW[d]=[];MIN[d]=[];MAJ[d]=[]
    for f in by[d]:
        D,chem=su.load(f)
        for s in ('CAP','SXT'):
            PK[(d,s)].append(su.puckers(D,s))
            for i in sorted(D[s]):
                a=D[s][i]['atoms']
                try: dl=torsion(a["C5'"],a["C4'"],a["C3'"],a["O3'"])
                except KeyError: dl=np.nan
                TOR[(d,s)].append((dl%360, chi(a,D[s][i]['comp'])))
        tw,hr,bd,_,_=hu.helical(D); TW[d].append(tw)
        c,z=hu.helix_axis(D); o=np.array([fr[0] for fr in hu.bp_frames(D)]); pr=(o-c)@z
        RISE[d].append(np.diff(pr))
        Pc={i:D['CAP'][i]['atoms']['P'] for i in D['CAP'] if 'P' in D['CAP'][i]['atoms']}
        Ps={j:D['SXT'][j]['atoms']['P'] for j in D['SXT'] if 'P' in D['SXT'][j]['atoms']}
        MIN[d].append([np.linalg.norm(Pc[i]-Ps[26-i+3])-5.8 if (i in Pc and 26-i+3 in Ps) else np.nan for i in range(1,26)])
        MAJ[d].append([np.linalg.norm(Pc[i]-Ps[26-i-4])-5.8 if (i in Pc and 26-i-4 in Ps) else np.nan for i in range(1,26)])
    RISE[d]=np.array(RISE[d]); TW[d]=np.array(TW[d]); MIN[d]=np.array(MIN[d]); MAJ[d]=np.array(MAJ[d])
CHEM={('duplex_capture_on_sxta4','CAP'):'DNA',('duplex_capture_on_sxta4','SXT'):'DNA',
      ('duplex_capture_mon_sxta4','CAP'):"2'-OMe",('duplex_capture_mon_sxta4','SXT'):'DNA'}
RING=[('duplex_capture_on_sxta4','CAP','ON:sxtA4  CAP (DNA)'),('duplex_capture_on_sxta4','SXT','ON:sxtA4  sxtA4 (DNA)'),
      ('duplex_capture_mon_sxta4','CAP',"mON:sxtA4  CAP (2'-OMe)"),('duplex_capture_mon_sxta4','SXT','mON:sxtA4  sxtA4 (DNA)')]
col=lambda d,s: ps.OME_C if d=='duplex_capture_mon_sxta4' else ps.DNA_C
sty=lambda d,s: '-' if s=='CAP' else '--'

fig=plt.figure(figsize=(7.09,6.4))
gs=fig.add_gridspec(2,2,width_ratios=[1,1.25],height_ratios=[1,1],wspace=0.32,hspace=0.5,left=0.06,right=0.985,top=0.89,bottom=0.08)

# ---- a: pseudorotation wheel
ax=fig.add_subplot(gs[0,0],projection='polar'); ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
ax.bar(np.radians(18),1.0,width=np.radians(36),bottom=0.30,color=ps.OME_C,alpha=.09,lw=0)
ax.bar(np.radians(162),1.0,width=np.radians(36),bottom=0.30,color=ps.DNA_C,alpha=.09,lw=0)
RAD=[0.46+0.155*k for k in range(4)]; th=np.linspace(0,2*np.pi,400)
for r in RAD: ax.plot(th,np.full_like(th,r),color=ps.FAINT,lw=.45,ls=(0,(1.5,2.5)),zorder=1)
for (d,s,lab),r in zip(RING,RAD):
    P=np.concatenate(PK[(d,s)]); c=ps.OME_C if CHEM[(d,s)]=="2'-OMe" else ps.DNA_C
    ax.scatter(np.radians(P),np.full(P.size,r)+rng.uniform(-.028,.028,P.size),s=1.5,color=c,alpha=.30,edgecolor='none',zorder=3,rasterized=True)
    ps.curved_polar_text(ax,lab.replace('  ',' '),r,270,col(d,s),5.6)
ax.set_ylim(0,1.10); ax.set_yticks([]); ax.set_xticks(np.radians([18,162]))
ax.set_xticklabels(["C3′-endo 18°\n(A-form)","C2′-endo 162°\n(B-form)"],fontsize=7); ax.tick_params(axis='x',pad=1.5)
ax.grid(color=ps.FAINT,lw=.5); ax.spines['polar'].set_color(ps.FAINT)
ax.set_title("Sugar pucker, every residue (375 per ring)",fontsize=8.5,pad=8); ps.panel_letter(ax,'a',dx=-0.12,dy=1.26)

# ---- b: delta / chi diagnostic
ax=fig.add_subplot(gs[0,1])
ax.add_patch(Rectangle((60,-200),50,70,color=ps.OME_C,alpha=.08,lw=0)); ax.text(85,-132,'A-form region',ha='center',fontsize=6.5,color=ps.OME_C)
ax.add_patch(Rectangle((120,-135),50,70,color=ps.DNA_C,alpha=.08,lw=0)); ax.text(145,-67,'B-form region',ha='center',fontsize=6.5,color=ps.DNA_C)
for d,s,lab in RING:
    T=np.array([(a,b) for a,b in TOR[(d,s)] if a==a and b is not None]); c=ps.OME_C if CHEM[(d,s)]=="2'-OMe" else ps.DNA_C
    mk='o' if s=='CAP' else '^'
    ax.scatter(T[:,0],T[:,1],s=5,marker=mk,color=c,alpha=.35,edgecolor='none',rasterized=True,label=lab)
ax.set_xlabel("δ  C5′–C4′–C3′–O3′ (°)"); ax.set_ylabel("χ  glycosidic torsion (°)")
ax.set_xlim(55,185); ax.set_ylim(-205,-55); ax.legend(frameon=False,fontsize=5.8,markerscale=2,loc='lower right')
ax.set_title("Backbone δ vs glycosidic χ",fontsize=8.5,pad=6); ps.panel_letter(ax,'b',dx=-0.17,dy=1.12)

# ---- c: per-model mean rise and twist (robust: no per-step axis needed)
sub=gs[1,0].subgridspec(1,2,wspace=0.55)
for j,(D_,lab,bref,aref,xl) in enumerate([(RISE,'rise per bp (Å)',3.38,2.81,(2.5,3.6)),(TW,'twist per step (°)',36.0,32.7,(29,38))]):
    a=fig.add_subplot(sub[0,j]); yy=[1,0]
    a.axvline(bref,color=ps.DNA_C,lw=.9,ls=(0,(3,2.5)),alpha=.75); a.axvline(aref,color=ps.OME_C,lw=.9,ls=(0,(3,2.5)),alpha=.75)
    a.text(bref,1.42,'B',ha='center',fontsize=7,color=ps.DNA_C); a.text(aref,1.42,'A',ha='center',fontsize=7,color=ps.OME_C)
    for k,d in enumerate(DUP):
        v=D_[d].mean(1); c=col(d,'CAP')
        a.scatter(v,yy[k]+rng.uniform(-.12,.12,v.size),s=9,color=c,alpha=.45,edgecolor='none',zorder=3)
        a.plot([v.mean()-v.std(),v.mean()+v.std()],[yy[k]]*2,color=c,lw=1.6,solid_capstyle='round',zorder=4)
        a.scatter([v.mean()],[yy[k]],s=32,color=c,edgecolor='white',linewidth=.9,zorder=5)
        a.text(v.mean(),yy[k]+.27,f"{v.mean():.2f}" if j==0 else f"{v.mean():.1f}",ha='center',fontsize=7.5,color=ps.INK,fontweight='bold')
    a.set_yticks(yy); a.set_yticklabels(['DNA:DNA',"2′-OMe:DNA"] if j==0 else [],fontsize=7); a.set_xlim(*xl); a.set_ylim(-.6,1.7)
    a.set_xlabel(lab); a.grid(axis='x',color=ps.FAINT,lw=.5); a.set_axisbelow(True)
    for sp in ('top','right','left'): a.spines[sp].set_visible(False)
    a.tick_params(axis='y',length=0)
    if j==0: ps.panel_letter(a,'c',dx=-0.42,dy=1.22); a.set_title("Helix geometry, one point per model",fontsize=8.5,pad=16,loc='left',x=-0.1)

# ---- d: grooves
ax=fig.add_subplot(gs[1,1]); x=np.arange(1,26)
for d in DUP:
    for G,ls,nm in ((MIN,'-','minor'),):
        m=np.nanmean(G[d],0); sd=np.nanstd(G[d],0); ok=~np.isnan(m)
        ax.fill_between(x[ok],(m-sd)[ok],(m+sd)[ok],color=col(d,'CAP'),alpha=.15,lw=0); ax.plot(x[ok],m[ok],ls,color=col(d,'CAP'),lw=1.3,label=f"{'DNA:DNA' if d==DUP[0] else '2′-OMe:DNA'}")
for v,c,t in ((5.7,ps.DNA_C,'B-form'),(11.0,ps.OME_C,'A-form')):
    ax.axhline(v,color=c,lw=.7,ls=(0,(1.5,2.5)),alpha=.9); ax.text(25.4,v,t,color=c,fontsize=5.8,va='center')
ax.set_xlim(1,25); ax.set_ylim(4,13); ax.set_xlabel("CAP position (5' to 3')"); ax.set_ylabel("minor-groove width (Å)")
ax.legend(frameon=False,fontsize=6.5,loc='center right'); ax.set_title("Minor-groove width along the helix",fontsize=8.5,pad=6); ps.panel_letter(ax,'d',dx=-0.17,dy=1.12)
fig.legend(handles=[Line2D([],[],color=ps.DNA_C,lw=2,label='DNA strand / all-DNA duplex'),Line2D([],[],color=ps.OME_C,lw=2,label="2′-OMe strand / 2′-OMe-containing duplex")],
           loc='upper left',bbox_to_anchor=(0.06,1.0),frameon=False,ncol=2,fontsize=7.5)
fig.text(0.985,0.008,"15 models per duplex.  Shaded / bar = ±1 s.d. across models.  Dashed = fibre-diffraction A- and B-form values.  Minor groove = P(i)–P(j+3) across the groove − 5.8 Å.",fontsize=6.5,color=ps.MUTED,ha='right')
ps.save(fig,'fig4_duplex_AB')
for d in DUP:
    for s in ('CAP','SXT'):
        T=np.array([(a,b) for a,b in TOR[(d,s)] if a==a and b is not None]); print(f"{LAB[d]:36s} {s}  delta {T[:,0].mean():6.1f}+/-{T[:,0].std():4.1f}   chi {T[:,1].mean():7.1f}+/-{T[:,1].std():4.1f}   P {np.concatenate(PK[(d,s)]).mean():6.1f}")
