"""Figure 1: all-atom PyMOL renders, side and axial, four backbone combinations.

Every strand is named (ON1 / ON2 / mON1 / mON2), has its own colour, and has its 5' and 3'
ends labelled on the side views. Label positions come from the marker renders written by
pymol/render_panels.pml, so re-run that first if the structures or the camera change."""
import numpy as np, glob
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
import pubstyle as ps
import duplexutil as du
ps.apply()

CORE = {}   # hollow-core radius, recomputed here so the figure never drifts from the data
for sc in ps.GROUPS:
    r=[]
    for f in sorted(glob.glob(f'../structures/{sc}_seed*_model*.cif')):
        D,_=du.load(f); c,z,_=du.helix_axis(D)
        B=np.array([D[s][i]['atoms'][a] for s in ('ON1','ON2') for i in sorted(D[s])
                    for a in du.RING[du.CANON[D[s][i]['comp']]] if a in D[s][i]['atoms']])
        w=B-c; r.append(np.linalg.norm(w-np.outer(w@z,z),axis=1).min())
    CORE[sc]=(np.mean(r),np.std(r))

def load_crop(kind):
    """Crop every panel of one kind to a COMMON bounding box, so relative scale is preserved.
    Also returns the full panel size and the crop origin, for mapping marker positions."""
    ims={sc:np.array(Image.open(f'../figures/panels/{kind}_{sc}.png').convert('RGB')) for sc in ps.GROUPS}
    boxes=[]
    for a in ims.values():
        nz=np.argwhere((a<246).any(2))
        boxes.append([nz[:,0].min(),nz[:,0].max(),nz[:,1].min(),nz[:,1].max()])
    b=np.array(boxes); m=18
    y0,y1=max(0,b[:,0].min()-m),b[:,1].max()+m
    x0,x1=max(0,b[:,2].min()-m),b[:,3].max()+m
    full=next(iter(ims.values())).shape[:2]
    return {sc:a[y0:y1+1,x0:x1+1] for sc,a in ims.items()}, (full, (y0,x0))

(side, (SIDE_FULL, SIDE_ORG)), (axial, _) = load_crop('side'), load_crop('axial')

def terminus(sc, strand, end):
    """Pixel position (x, y), in the CROPPED side panel, of a strand's 5' or 3' terminus.

    pymol/render_panels.pml renders one black sphere on that atom with the same camera;
    its centroid, scaled from the small marker image to the full panel, is the position."""
    a=np.array(Image.open(f'../figures/panels/markers/side_{sc}_{strand}_{end}.png').convert('L'))
    yy,xx=np.nonzero(a<128)
    if yy.size==0: raise RuntimeError(f"no marker found for {sc} {strand} {end}'")
    fy,fx=(yy.mean()+0.5)/a.shape[0],(xx.mean()+0.5)/a.shape[1]
    return fx*SIDE_FULL[1]-SIDE_ORG[1], fy*SIDE_FULL[0]-SIDE_ORG[0]

fig=plt.figure(figsize=(7.09,5.85))          # 180 mm, full journal width
gs=fig.add_gridspec(2,4,height_ratios=[2.28,1.0],hspace=0.10,wspace=0.035,
                    left=0.006,right=0.994,top=0.760,bottom=0.078)

HALO=[pe.withStroke(linewidth=2.2,foreground='white')]
for k,sc in enumerate(ps.GROUPS):
    ax=fig.add_subplot(gs[0,k]); ax.imshow(side[sc]); ax.axis('off')
    h,w=side[sc].shape[:2]
    # two-line panel title: strand names, then the backbone chemistry of each
    ax.text(0.5,1.165,ps.NAME[sc],transform=ax.transAxes,ha='center',va='bottom',
            fontsize=9.5,fontweight='bold',color=ps.INK)
    ax.text(0.5,1.118,ps.LABEL[sc],transform=ax.transAxes,ha='center',va='bottom',
            fontsize=7.6,color=ps.MUTED)

    # label both ends of both strands, on the atoms themselves
    T=[(strand,end)+terminus(sc,strand,end) for strand in ps.STRANDS[sc] for end in ('5','3')]
    for top in (True,False):
        grp=sorted([t for t in T if (t[3]<h/2)==top],key=lambda t:t[2])
        tx=[min(max(t[2],0.14*w),0.86*w) for t in grp]
        gap=0.36*w                                        # keep the two labels at one end apart
        if len(tx)==2 and tx[1]-tx[0]<gap:
            mid=min(max((tx[0]+tx[1])/2,0.14*w+gap/2),0.86*w-gap/2); tx=[mid-gap/2,mid+gap/2]
        for (strand,end,x,y),lx in zip(grp,tx):
            ax.annotate(f"{strand} {end}′",xy=(x,y),xytext=(lx,-0.035*h if top else 1.035*h),
                        annotation_clip=False,ha='center',va='bottom' if top else 'top',
                        fontsize=7.4,fontweight='bold',color=ps.SCOL_INK[strand],
                        path_effects=HALO,zorder=6,
                        arrowprops=dict(arrowstyle='-',color=ps.INK2,lw=0.6,shrinkA=1.5,shrinkB=0))
            ax.plot([x],[y],'o',ms=2.6,mfc='white',mec=ps.INK2,mew=0.6,zorder=7,clip_on=False)
    ax.set_xlim(0,w); ax.set_ylim(h,0)

    ax2=fig.add_subplot(gs[1,k]); ax2.imshow(axial[sc]); ax2.axis('off')
    h,w=axial[sc].shape[:2]
    m,s=CORE[sc]
    ax2.text(w/2,h+0.085*h,f"{m:.1f} ± {s:.1f} Å",ha='center',va='top',
             fontsize=8.5,color=ps.INK,fontweight='bold' if m>2 else 'normal')

fig.text(0.006,0.985,"A single 2′-O-methyl strand converts the duplex from B-form to A-form",
         fontsize=10.5,fontweight='bold',color=ps.INK,ha='left',va='top')
fig.text(0.006,0.947,"Upper: side view, helix axis vertical, 5′ and 3′ ends of each strand labelled.   "
                     "Lower: view along the helix axis, van der Waals spheres.",
         fontsize=7.6,color=ps.MUTED,ha='left',va='top')
fig.text(0.5,0.006,"minimum distance from any base atom to the helix axis  (mean ± s.d., n = 25 models)",
         fontsize=7.6,color=ps.MUTED,ha='center',va='bottom')
DESC={'ON1':"ON1  (DNA)",'ON2':"ON2  (DNA)",'mON1':"mON1  (2′-OMe)",'mON2':"mON2  (2′-OMe)"}
fig.legend(handles=[Line2D([],[],color=ps.SCOL[n],lw=3.2,solid_capstyle='round',label=DESC[n])
                    for n in ('ON1','ON2','mON1','mON2')]+
                   [Line2D([],[],marker='o',ls='',mfc=ps.METHYL,mec='none',ms=6,label="2′-O-methyl group")],
           loc='upper left',bbox_to_anchor=(0.006,0.915),frameon=False,ncol=5,
           handletextpad=0.5,columnspacing=1.6,fontsize=8)
ps.save(fig,'fig1_duplex_allatom')
for sc in ps.GROUPS: print(f"  {ps.NAME[sc]:14s} {ps.LABEL[sc]:18s} hollow core {CORE[sc][0]:.2f} ± {CORE[sc][1]:.2f} A")
