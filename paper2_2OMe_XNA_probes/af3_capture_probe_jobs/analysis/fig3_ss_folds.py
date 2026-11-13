"""Figure 3: the distinct folds AF3 produced for each single strand (RMSD clusters at 3 A,
average linkage). One render per cluster medoid, with its Watson-Crick / wobble pairing."""
import json, numpy as np, matplotlib.pyplot as plt
from PIL import Image
import pubstyle as ps, strandutil as su
ps.apply(); C=json.load(open('_clusters.json'))
SEL={'ss_capture_on':[0,1,2,3],'ss_capture_mon':[0,1],'ss_sxta4':[0]}
ROW={'ss_capture_on':'Capture ON\n(DNA)','ss_capture_mon':"Capture mON\n(2'-OMe)",'ss_sxta4':'sxtA4\n(DNA)'}
COL={'ss_capture_on':ps.DNA_C,'ss_capture_mon':ps.OME_C,'ss_sxta4':'#3aa65c'}
def db_wc(medoid):
    D=su.load(f'../structures/{medoid}.cif')[0]; P=[p for p in su.all_pairs(D) if p[2] in ('WC','GU')]
    return su.dotbracket(P), sum(k=='WC' for *_,k in P), sum(k=='GU' for *_,k in P)
ims={}
for s,ks in SEL.items():
    for k in ks:
        a=np.array(Image.open(f'../figures/panels/cluster_{s}_c{k}.png').convert('RGB')); ims[(s,k)]=a
# common crop box so relative size is preserved
b=np.array([[np.argwhere((a<246).any(2))[:,0].min(),np.argwhere((a<246).any(2))[:,0].max(),np.argwhere((a<246).any(2))[:,1].min(),np.argwhere((a<246).any(2))[:,1].max()] for a in ims.values()])
y0,y1,x0,x1=b[:,0].min()-20,b[:,1].max()+20,b[:,2].min()-20,b[:,3].max()+20
fig=plt.figure(figsize=(7.09,8.2))
gs=fig.add_gridspec(3,4,hspace=0.42,wspace=0.05,left=0.09,right=0.99,top=0.96,bottom=0.075)
for r,(s,ks) in enumerate(SEL.items()):
    for c in range(4):
        ax=fig.add_subplot(gs[r,c]); ax.axis('off')
        if c>=len(ks):
            if r==1 and c==2: ax.text(0.5,0.5,'all 15 models in\nthe two folds at left',ha='center',va='center',fontsize=7,color=ps.MUTED,transform=ax.transAxes)
            if r==2 and c==1: ax.text(0.5,0.5,'all 15 models in one fold',ha='center',va='center',fontsize=7,color=ps.MUTED,transform=ax.transAxes)
            continue
        k=ks[c]; cl=C[s][k]; ax.imshow(ims[(s,k)][y0:y1,x0:x1])
        db,wc,gu=db_wc(cl['medoid'])
        n=cl['n']; tag=f"fold {c+1}:  {n}/15 model{'s' if n>1 else ''}   pLDDT {cl['plddt']:.0f}"
        if s=='ss_capture_on' and c==3: tag=f"fold 4 (one of 3 singletons)   pLDDT {cl['plddt']:.0f}"
        ax.set_title(tag,fontsize=6.8,pad=3,color=ps.INK)
        seq=su.load(f"../structures/{cl['medoid']}.cif")[0]; st=next(iter(seq)); sq=''.join(su.CANON[seq[st][i]['comp']] for i in sorted(seq[st]))
        ax.text(0.5,-0.02,sq,ha='center',va='top',fontsize=5.6,family='monospace',color=COL[s],fontweight='bold',transform=ax.transAxes)
        ax.text(0.5,-0.085,db,ha='center',va='top',fontsize=5.6,family='monospace',color=ps.INK2,transform=ax.transAxes)
        ax.text(0.5,-0.155,f"{wc} WC" + (f" + {gu} wobble" if gu else ""),ha='center',va='top',fontsize=6,color=ps.MUTED,transform=ax.transAxes)
        if c==0: ax.text(-0.08,0.5,ROW[s],ha='right',va='center',fontsize=8,color=COL[s],fontweight='bold',transform=ax.transAxes,rotation=0)
fig.text(0.5,0.005,"Medoid of each RMSD cluster (3 Å, average linkage, P + C1′ atoms). Black sphere = 5′ end (lower half of each frame). Same scale throughout.  "
         "Dot-bracket: ( ) nested pairs, [ ] pairs that cross them (pseudoknot).",ha='center',fontsize=6.2,color=ps.MUTED)
ps.save(fig,'fig3_ss_folds')
