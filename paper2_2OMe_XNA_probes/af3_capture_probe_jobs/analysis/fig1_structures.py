"""Figure 1: medoid AF3 model of each system. Top row: side views at one common scale.
Bottom row: the three single strands enlarged, and the two duplexes end-on (vdW spheres)."""
import numpy as np, matplotlib.pyplot as plt
from PIL import Image
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
import pubstyle as ps, strandutil as su
ps.apply()
R,L,Rss=[float(v) for v in open('../pymol/_box.txt').read().split()]
# PyMOL zoom(box, buffer=1) fits the box+1 A into the view; the limiting dimension is vertical for the
# 1:2 side panels (box aspect 0.35) and either for the square panels.
PXA={'side':2000/(2*(L+1)),'zoom':1500/(2*(Rss+1)),'axial':1500/(2*(R+6+1))}
SHORT={'ss_capture_on':'ss Capture ON\n(DNA)','ss_capture_mon':"ss Capture mON\n(2'-OMe)",'ss_sxta4':'ss sxtA4\n(DNA)',
       'duplex_capture_on_sxta4':'Capture ON : sxtA4\n(DNA : DNA)','duplex_capture_mon_sxta4':"Capture mON : sxtA4\n(2'-OMe : DNA)"}
def img(kind,s): return np.array(Image.open(f'../figures/panels/{kind}_{s}.png').convert('RGB'))
ORG={}                                   # crop origin (y0,x0) of the side panels, for the end labels
def common_crop(ims,m=25):
    b=[]
    for a in ims.values():
        nz=np.argwhere((a<246).any(2)); b.append([nz[:,0].min(),nz[:,0].max(),nz[:,1].min(),nz[:,1].max()])
    b=np.array(b); y0,y1=max(0,b[:,0].min()-m),b[:,1].max()+m; x0,x1=max(0,b[:,2].min()-m),b[:,3].max()+m
    ORG['side']=(y0,x0,next(iter(ims.values())).shape[:2])
    return {k:a[y0:y1+1,x0:x1+1] for k,a in ims.items()}
def terminus(s,strand,end):
    """Pixel (x,y) in the cropped side panel of a strand's 5' or 3' terminus, read from the
    one-sphere marker render that pymol/render_panels.pml makes with the same camera."""
    a=np.array(Image.open(f'../figures/panels/markers/side_{s}_{strand}_{end}.png').convert('L'))
    yy,xx=np.nonzero(a<128); y0,x0,(H,W)=ORG['side']
    return (xx.mean()+0.5)/a.shape[1]*W-x0, (yy.mean()+0.5)/a.shape[0]*H-y0
def own_crop(a,m=40):
    nz=np.argwhere((a<246).any(2)); return a[max(0,nz[:,0].min()-m):nz[:,0].max()+m, max(0,nz[:,2-2].min()-m) if False else max(0,nz[:,1].min()-m):nz[:,1].max()+m]
def pad(a,frac=0.13):
    return np.pad(a,((0,int(a.shape[0]*frac)),(0,0),(0,0)),constant_values=255)
side={k:pad(v,0.08) for k,v in common_crop({s:img('side',s) for s in su.SYSTEMS}).items()}
fig=plt.figure(figsize=(7.09,6.0))
gs=fig.add_gridspec(2,5,height_ratios=[1.75,1.0],hspace=0.10,wspace=0.06,left=0.01,right=0.99,top=0.93,bottom=0.09)
def bar(ax,shape,pxa,length=20):
    h,w=shape[:2]; x0=w*0.06; y=h*0.96
    ax.plot([x0,x0+length*pxa],[y,y],color=ps.INK,lw=1.6,solid_capstyle='butt')
    ax.text(x0+length*pxa/2,y-h*0.015,f'{length} Å',ha='center',va='bottom',fontsize=6,color=ps.INK)
HALO=[pe.withStroke(linewidth=2.0,foreground='white')]
DUPLEX_STRANDS={'duplex_capture_on_sxta4':('CAP','SXT'),'duplex_capture_mon_sxta4':('mCAP','SXT')}
for k,s in enumerate(su.SYSTEMS):
    ax=fig.add_subplot(gs[0,k]); ax.imshow(side[s]); ax.axis('off')
    ax.set_title(SHORT[s],fontsize=7.5,pad=13 if s in DUPLEX_STRANDS else 4,color=ps.INK)
    if k==0: bar(ax,side[s].shape,PXA['side']); ps.panel_letter(ax,'A',dx=0.0,dy=1.16)
    if s in DUPLEX_STRANDS:                 # name both ends of both strands, on the atoms
        h,w=side[s].shape[:2]
        T=[(st,e)+terminus(s,st,e) for st in DUPLEX_STRANDS[s] for e in ('5','3')]
        ymid=np.mean([t[3] for t in T]); ytop=min(t[3] for t in T); ybot=max(t[3] for t in T)
        for top in (True,False):
            grp=sorted([t for t in T if (t[3]<ymid)==top],key=lambda t:t[2])
            tx=[t[2] for t in grp]; gap=0.50*w
            if len(tx)==2 and tx[1]-tx[0]<gap: mid=(tx[0]+tx[1])/2; tx=[mid-gap/2,mid+gap/2]
            for (st,e,x,y),lx in zip(grp,tx):
                ax.annotate(f"{su.SHORTNAME[st]} {e}′",xy=(x,y),xytext=(lx,ytop-0.035*h if top else ybot+0.035*h),
                            annotation_clip=False,ha='center',va='bottom' if top else 'top',
                            fontsize=6.3,fontweight='bold',color=su.SCOL_INK[st],path_effects=HALO,zorder=6,
                            arrowprops=dict(arrowstyle='-',color=ps.INK2,lw=0.5,shrinkA=1.5,shrinkB=0))
                ax.plot([x],[y],'o',ms=2.2,mfc='white',mec=ps.INK2,mew=0.5,zorder=7,clip_on=False)
        ax.set_xlim(0,w); ax.set_ylim(h,0)
for k,s in enumerate(su.SYSTEMS):
    kind='zoom' if s.startswith('ss') else 'axial'
    a=pad(own_crop(img(kind,s))); ax=fig.add_subplot(gs[1,k]); ax.imshow(a); ax.axis('off')
    if k in (0,3): bar(ax,a.shape,PXA[kind])
    if k==0: ps.panel_letter(ax,'B',dx=0.0,dy=1.06)
    if k==3: ps.panel_letter(ax,'C',dx=0.0,dy=1.06)
fig.text(0.01,0.052,"A  medoid model of each 15-model ensemble, side view, one scale; strand ends labelled on the duplexes (ON / mON = capture probe, 5′ end = thiol-C6 surface end in the assay).",
         fontsize=6.4,color=ps.INK2,va='bottom')
fig.text(0.01,0.031,"B  single strands enlarged; black sphere = 5′ phosphate.   C  duplexes end-on, van der Waals spheres.   Scale bars 20 Å (separate for each row).",
         fontsize=6.4,color=ps.INK2,va='bottom')
fig.legend(handles=[Line2D([],[],color=su.SCOL['CAP'],lw=3,solid_capstyle='round',label='Capture ON (DNA)'),
                    Line2D([],[],color=su.SCOL['mCAP'],lw=3,solid_capstyle='round',label="Capture mON (2′-OMe)"),
                    Line2D([],[],color=su.SCOL['SXT'],lw=3,solid_capstyle='round',label='sxtA4 target (DNA)'),
                    Line2D([],[],marker='o',ls='',mfc=ps.METHYL,mec='none',ms=5,label="2′-O-CH$_3$ carbon")],
           loc='lower left',bbox_to_anchor=(0.005,-0.012),frameon=False,ncol=4,handletextpad=0.5,
           columnspacing=1.6,fontsize=6.6)
ps.save(fig,'fig1_structures')
