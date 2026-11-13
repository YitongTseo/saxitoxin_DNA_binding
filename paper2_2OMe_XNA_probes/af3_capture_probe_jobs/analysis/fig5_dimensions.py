"""Figure 5: how big are the folded single strands, against how long they would be stretched out?
Per model: longest dimension (Dmax), height when standing on the 5' anchor, radius of gyration.
References: fully stretched contour (6.3 A/nt), stacked single helix (B 3.4 / A 2.8 A/nt),
and the two AF3 duplexes measured along their helix axes."""
import numpy as np, glob, json
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from PIL import Image
import pubstyle as ps, strandutil as su, helixutil as hu
ps.apply(); rng=np.random.default_rng(2)
SS=su.SYSTEMS[:3]; SHORT={'ss_capture_on':'Capture ON\n(DNA)','ss_capture_mon':"Capture mON\n(2'-OMe)",'ss_sxta4':'sxtA4\n(DNA)'}
COL={'ss_capture_on':ps.DNA_C,'ss_capture_mon':ps.OME_C,'ss_sxta4':'#3aa65c'}
N=25; STEPS=N-1
REF={'stretched':STEPS*6.3,'B helix':STEPS*3.4,'A helix':STEPS*2.8}
M={}
for s in SS:
    dm=[];ht=[];rg=[]
    for f in sorted(glob.glob(f'../structures/{s}_seed*_model*.cif')):
        D=su.load(f)[0]; st=next(iter(D)); R=D[st]
        A=np.vstack([v for i in R for v in R[i]['atoms'].values()])
        # Dmax: longest atom-atom distance
        from scipy.spatial.distance import pdist; dm.append(pdist(A).max())
        # height standing on the 5' anchor: anchor = 5' P (or O5'), axis = anchor -> centroid
        a0=R[1]['atoms'].get('P',R[1]['atoms'].get("O5'")); u=A.mean(0)-a0; u/=np.linalg.norm(u)
        pr=(A-a0)@u; ht.append(pr.max()-pr.min())
        P=np.array([R[i]['atoms']['P'] for i in R if 'P' in R[i]['atoms']]); rg.append(np.sqrt(((P-P.mean(0))**2).sum(1).mean()))
    M[s]=dict(dmax=np.array(dm),height=np.array(ht),rg=np.array(rg))
# duplex lengths along the helix axis, from the models
DL={}
for d in su.SYSTEMS[3:]:
    L=[]
    for f in sorted(glob.glob(f'../structures/{d}_seed*_model*.cif')):
        D=su.load(f)[0]; c,z=hu.helix_axis(D); A=np.vstack([v for s_ in D for i in D[s_] for v in D[s_][i]['atoms'].values()])
        pr=(A-c)@z; L.append(pr.max()-pr.min())
    DL[d]=np.array(L)

fig,ax=plt.subplots(figsize=(3.6,4.4)); fig.subplots_adjust(left=0.17,right=0.66,top=0.95,bottom=0.13)
# references: dashed lines, labelled at the right
REFS=[(REF['stretched'],ps.MUTED,'fully stretched\n(6.3 Å / nt)','center',0),
      (DL[su.SYSTEMS[3]].mean(),ps.DNA_C,'DNA:DNA duplex','center',5.5),
      (REF['B helix'],ps.DNA_C,'stacked single B helix','center',-1.5),
      (DL[su.SYSTEMS[4]].mean(),ps.OME_C,"2′-OMe:DNA duplex",'center',0),
      (REF['A helix'],ps.OME_C,'stacked single A helix','center',-1.0)]
for v,c,t,va,dy in REFS:
    ax.axhline(v,color=c,lw=.9,ls=(0,(4,2.5)),alpha=.9,zorder=1)
    ax.text(2.62,v+dy,f"{t}  {v:.0f} Å",fontsize=6.1,color=c,va=va,ha='left',linespacing=1.0)
# distributions: violin + every model + mean
for k,s in enumerate(SS):
    v=M[s]['height']
    parts=ax.violinplot([v],positions=[k],widths=0.65,showextrema=False)
    for bdy in parts['bodies']: bdy.set_facecolor(COL[s]); bdy.set_alpha(0.28); bdy.set_edgecolor('none')
    ax.scatter(np.full(v.size,k)+rng.uniform(-.09,.09,v.size),v,s=11,color=COL[s],alpha=.7,edgecolor='none',zorder=3)
    ax.plot([k-.2,k+.2],[v.mean()]*2,color=COL[s],lw=1.8,zorder=4)
    ax.text(k,v.max()+4,f"{v.mean():.0f} ± {v.std():.0f} Å",ha='center',fontsize=7,color=ps.INK,fontweight='bold')
ax.set_xticks(range(3)); ax.set_xticklabels([SHORT[s] for s in SS],fontsize=7); ax.set_xlim(-.55,2.55)
ax.set_ylim(0,165); ax.set_ylabel('height of the folded 25-mer (Å)')
for sp in ('top','right'): ax.spines[sp].set_visible(False)
fig.text(0.02,0.012,"15 AF3 models per strand; bar = mean.  Height = extent along the 5′-anchor-to-centroid axis\n(the strand standing on its thiol anchor).  Duplex lengths measured along the helix axis of the AF3 models.",
         fontsize=5.8,color=ps.MUTED,va='bottom')
ps.save(fig,'fig5_dimensions')
for s in SS: print(f"{s:16s} height {M[s]['height'].mean():5.1f}+/-{M[s]['height'].std():3.1f}  Dmax {M[s]['dmax'].mean():5.1f}+/-{M[s]['dmax'].std():3.1f}  Rg {M[s]['rg'].mean():4.1f}")
for d in DL: print(f"{d:26s} length along axis {DL[d].mean():5.1f}+/-{DL[d].std():3.1f}")
json.dump({s:{k:v.tolist() for k,v in M[s].items()} for s in SS}|{d:DL[d].tolist() for d in DL},open('_dimensions.json','w'))
