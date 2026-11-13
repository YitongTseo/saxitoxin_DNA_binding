"""Figure 2: confidence, pucker, helical geometry, and single-strand pairing from _results.json."""
import json, numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Arc
import pubstyle as ps, strandutil as su
ps.apply(); R=json.load(open('_results.json'))
COL={'ss_capture_on':ps.DNA_C,'ss_capture_mon':ps.OME_C,'ss_sxta4':'#3aa65c',
     'duplex_capture_on_sxta4':ps.DNA_C,'duplex_capture_mon_sxta4':ps.OME_C}
SHORT={'ss_capture_on':'ss Capture ON','ss_capture_mon':'ss Capture mON','ss_sxta4':'ss sxtA4',
       'duplex_capture_on_sxta4':'ON : sxtA4','duplex_capture_mon_sxta4':'mON : sxtA4'}
fig=plt.figure(figsize=(7.09,7.2))
gs=fig.add_gridspec(3,2,height_ratios=[1,1,1.15],hspace=0.75,wspace=0.32,left=0.09,right=0.98,top=0.96,bottom=0.06)

# ---- A per-position pLDDT
ax=fig.add_subplot(gs[0,0]); x=np.arange(1,26)
for s in su.SYSTEMS:
    for strand,v in R[s]['pos_plddt'].items():
        ls='-' if (strand=='CAP' or s.startswith('ss')) else '--'
        lab=SHORT[s] if s.startswith('ss') else f"{SHORT[s]} {'CAP' if strand=='CAP' else 'sxtA4'} strand"
        ax.plot(x,v,ls,color=COL[s],lw=1.3 if s.startswith('duplex') else 1.0,label=lab)
ax.set_xlabel("position (5' to 3')"); ax.set_ylabel('pLDDT'); ax.set_ylim(30,100); ax.set_xlim(1,25)
ax.axhspan(70,100,color='#f0f0f0',zorder=0); ax.legend(frameon=False,fontsize=5.8,ncol=2,loc='upper center',bbox_to_anchor=(0.5,-0.28))
ps.panel_letter(ax,'A')

# ---- B pucker
ax=fig.add_subplot(gs[0,1]); rows=[]
for s in su.SYSTEMS:
    for strand,d in R[s]['pucker'].items():
        chem="2'-OMe" if (strand=='CAP' and 'mon' in s) else 'DNA'
        rows.append((f"{SHORT[s]}\n{'CAP' if strand=='CAP' else 'sxtA4'} ({chem})" if s.startswith('duplex') else f"{SHORT[s]}",np.array(d['P']),ps.OME_C if chem=="2'-OMe" else ps.DNA_C))
for k,(lab,P,c) in enumerate(rows):
    P=np.where(P>270,P-360,P)
    parts=ax.violinplot([P],positions=[k],widths=0.8,showextrema=False,vert=True)
    for b in parts['bodies']: b.set_facecolor(c); b.set_alpha(0.75); b.set_edgecolor('none')
ax.axhline(18,color=ps.MUTED,lw=0.6,ls=':'); ax.axhline(162,color=ps.MUTED,lw=0.6,ls=':')
ax.text(len(rows)-0.5,18,"C3'-endo (A)",va='bottom',ha='right',fontsize=6.5,color=ps.MUTED)
ax.text(len(rows)-0.5,162,"C2'-endo (B)",va='bottom',ha='right',fontsize=6.5,color=ps.MUTED)
ax.set_xticks(range(len(rows))); ax.set_xticklabels([r[0] for r in rows],fontsize=5.6,rotation=35,ha='right')
ax.set_ylabel('pseudorotation P (°)'); ax.set_ylim(-30,215); ps.panel_letter(ax,'B')

# ---- C helical parameters
ax=fig.add_subplot(gs[1,0])
keys=[('twist','twist (°)',36.0,32.7),('rise','rise (Å)',3.38,2.81),('xdisp','x-disp (Å)',0.0,4.5),('minor','minor groove (Å)',5.7,11.0)]
d=R['duplex_capture_on_sxta4']['helix']; h=R['duplex_capture_mon_sxta4']['helix']
for k,(key,lab,bref,aref) in enumerate(keys):
    ax2=ax if k==0 else ax.inset_axes([0.25*k,0,0.22,1]) if False else None
# simpler: four small subpanels
ax.remove(); sub=gs[1,0].subgridspec(1,4,wspace=0.9)
for k,(key,lab,bref,aref) in enumerate(keys):
    a=fig.add_subplot(sub[0,k])
    a.bar([0,1],[d[key],h[key]],color=[ps.DNA_C,ps.OME_C],width=0.7)
    a.axhline(bref,color=ps.DNA_C,lw=0.8,ls='--'); a.axhline(aref,color=ps.OME_C,lw=0.8,ls='--')
    a.set_xticks([0,1]); a.set_xticklabels(['DNA\nDNA',"OMe\nDNA"],fontsize=5.8); a.set_title(lab,fontsize=7,pad=3)
    lo=min(d[key],h[key],bref,aref); hi=max(d[key],h[key],bref,aref); a.set_ylim(lo-0.35*(hi-lo),hi+0.3*(hi-lo))
    if k==0: ps.panel_letter(a,'C',dx=-0.6)
fig.text(0.09,0.355,'dashed lines: fibre B-DNA (blue) and A-form (orange) reference values',fontsize=6,color=ps.MUTED)

# ---- D ensemble RMSD
ax=fig.add_subplot(gs[1,1])
vals=[R[s]['rmsd_all'] for s in su.SYSTEMS]; mx=[R[s]['rmsd_max'] for s in su.SYSTEMS]
ax.bar(range(5),vals,color=[COL[s] for s in su.SYSTEMS],width=0.7)
ax.scatter(range(5),mx,marker='_',color=ps.INK,s=120,lw=1.2,label='max pair')
ax.set_xticks(range(5)); ax.set_xticklabels([SHORT[s] for s in su.SYSTEMS],fontsize=6,rotation=25,ha='right')
ax.set_ylabel("ensemble RMSD, P + C1' (Å)"); ax.legend(frameon=False,fontsize=6); ps.panel_letter(ax,'D')

# ---- E arc diagrams of ss pairing
sub=gs[2,:].subgridspec(1,3,wspace=0.15)
KC={'WC':ps.INK,'GU':'#b58900','nc':ps.FAINT}
for k,s in enumerate(su.SYSTEMS[:3]):
    a=fig.add_subplot(sub[0,k]); seq=R[s]['seq']
    for key,n in R[s]['paircount'].items():
        if n<3: continue
        ij,kind=key.split(':'); i,j=map(int,ij.split('-'))
        a.add_patch(Arc(((i+j)/2,0),j-i,(j-i)*0.9,theta1=0,theta2=180,color=KC[kind],lw=0.5+2.2*n/15,alpha=0.35+0.65*n/15))
    for i,c in enumerate(seq,1): a.text(i,-1.3,c,ha='center',va='top',fontsize=6.2,color=COL[s],family='monospace',fontweight='bold')
    a.text(0.4,-1.3,"5'",ha='right',va='top',fontsize=6,color=ps.MUTED); a.text(25.6,-1.3,"3'",ha='left',va='top',fontsize=6,color=ps.MUTED)
    a.set_xlim(0,26); a.set_ylim(-3.5,12.5); a.axis('off')
    a.set_title(f"{SHORT[s]}\nmean pLDDT {np.mean(R[s]['plddt']):.0f}  ·  ensemble RMSD {R[s]['rmsd_all']:.1f} Å",fontsize=6.8)
    if k==0: ps.panel_letter(a,'E',dx=-0.05,dy=1.3)
fig.text(0.5,0.01,'arc width/opacity = fraction of the 15 models with that pair;  black Watson–Crick, gold G·U/G·T wobble, grey non-canonical',ha='center',fontsize=6,color=ps.MUTED)
ps.save(fig,'fig2_quant')
