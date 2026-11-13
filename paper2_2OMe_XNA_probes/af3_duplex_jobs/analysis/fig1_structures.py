import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import duplexutil as du

DNA_C="#2a78d6"; OME_C="#eb6834"; INK="#0b0b0b"; INK2="#52514e"; MUTED="#8a8a86"; SURF="#fcfcfb"
SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
TITLE={'DNA-DNA':'DNA : DNA','XNA-DNA':"2'-OMe : DNA",'DNA-XNA':"DNA : 2'-OMe",'XNA-XNA':"2'-OMe : 2'-OMe"}

def frame_on_axis(D):
    """Orthonormal frame with z along the true local helical axis (see duplexutil.helix_axis).
    A straight-line fit through base-pair origins is NOT usable here -- in A-form the origins
    spiral ~7 A off the axis, which skews both the direction and the centroid."""
    c,z,_=du.helix_axis(D)
    a=np.array([1.,0,0]);  a=a-np.dot(a,z)*z
    if np.linalg.norm(a)<1e-6: a=np.array([0,1.,0])-np.dot(np.array([0,1.,0]),z)*z
    x=a/np.linalg.norm(a); y=np.cross(z,x)
    return c, np.column_stack([x,y,z])

def spline(P,k=24):
    n=len(P); t=np.arange(n); f=np.linspace(0,n-1,n*k)
    return np.column_stack([np.interp(f,t,P[:,d]) for d in range(3)])

# shared axis limits so panel-to-panel size differences are real, not cropping artefacts
_xz=[];_xy=[]
for _sc in SC:
    _D,_=du.load(f'../structures/{_sc}_seed1_model0.cif')
    _c,_F=frame_on_axis(_D)
    _A=np.array([(_D[s][i]['atoms'][a]-_c)@_F for s in ('ON1','ON2') for i in sorted(_D[s])
                 for a in _D[s][i]['atoms']])
    _xz.append([np.abs(_A[:,0]).max(), np.abs(_A[:,2]).max()])
    _xy.append([np.abs(_A[:,0]).max(), np.abs(_A[:,1]).max()])
_XZ=np.max(_xz,0)+2.5; _XY=np.max(_xy,0)+2.0

fig=plt.figure(figsize=(13,8.6),dpi=200,facecolor=SURF)
gs=fig.add_gridspec(2,4,height_ratios=[2.25,1],hspace=0.08,wspace=0.05,
                    left=0.025,right=0.978,top=0.80,bottom=0.05)

for k,sc in enumerate(SC):
    D,chem=du.load(f'../structures/{sc}_seed1_model0.cif')
    c,F=frame_on_axis(D)
    put=lambda p:(p-c)@F
    col={s:(OME_C if chem[s]=="2'-OMe" else DNA_C) for s in ('ON1','ON2')}

    # ---------- side view (x,z) ----------
    ax=fig.add_subplot(gs[0,k],facecolor=SURF); ax.set_aspect('equal'); ax.axis('off')
    for s in ('ON1','ON2'):
        P=put(np.array([D[s][i]['atoms']['P'] for i in sorted(D[s]) if 'P' in D[s][i]['atoms']]))
        S=spline(P)
        ax.plot(S[:,0],S[:,2],color=col[s],lw=4.2,solid_capstyle='round',zorder=3,alpha=.95)
    for i,j in du.PAIRS:                                  # base-pair rungs
        a=put(D['ON1'][i]['atoms']["C1'"]); b=put(D['ON2'][j]['atoms']["C1'"])
        ax.plot([a[0],b[0]],[a[2],b[2]],color=MUTED,lw=1.9,alpha=.65,zorder=2,solid_capstyle='round')
    for s in ('ON1','ON2'):                               # 2'-OMe methyls
        if chem[s]!="2'-OMe": continue
        M=put(np.array([D[s][i]['atoms'][m] for i in sorted(D[s])
                        for m in ("CM2","CM'") if m in D[s][i]['atoms']]))
        ax.scatter(M[:,0],M[:,2],s=17,color='#c0392b',zorder=5,edgecolor=SURF,linewidth=.5)
    ax.set_title(TITLE[sc],fontsize=12.5,fontweight='bold',color=INK,pad=8)
    if k==0:
        ax.annotate("",xy=(-_XZ[0]+1.2,-_XZ[1]+2),xytext=(-_XZ[0]+1.2,_XZ[1]-2),
                    arrowprops=dict(arrowstyle='<->',color=MUTED,lw=1.1))
        ax.text(-_XZ[0]+0.2,0,"helix axis",rotation=90,va='center',ha='center',fontsize=9,color=MUTED)
    ax.set_xlim(-_XZ[0],_XZ[0]); ax.set_ylim(-_XZ[1],_XZ[1])

    # ---------- axial view (x,y) ----------
    ax2=fig.add_subplot(gs[1,k],facecolor=SURF); ax2.set_aspect('equal'); ax2.axis('off')
    for s in ('ON1','ON2'):
        P=put(np.array([D[s][i]['atoms']['P'] for i in sorted(D[s]) if 'P' in D[s][i]['atoms']]))
        S=spline(P); ax2.plot(S[:,0],S[:,1],color=col[s],lw=2.6,alpha=.9,zorder=3)
    B=put(np.array([D[s][i]['atoms'][a] for s in ('ON1','ON2') for i in sorted(D[s])
                    for a in du.RING[du.CANON[D[s][i]['comp']]] if a in D[s][i]['atoms']]))
    ax2.scatter(B[:,0],B[:,1],s=6,color=MUTED,alpha=.55,zorder=2)
    r=np.linalg.norm(B[:,:2],axis=1).min()
    ax2.add_patch(plt.Circle((0,0),r,fc='#ffffff',ec=INK2,lw=1.2,ls=(0,(3,2)),zorder=6,alpha=.85))
    ax2.text(0,-_XY[1]-2.2,f"hollow core  {r:.1f} Å",ha='center',fontsize=10,color=INK,
             fontweight='bold' if r>2 else 'normal')
    ax2.set_xlim(-_XY[0],_XY[0]); ax2.set_ylim(-_XY[1]-3.4,_XY[1])

fig.legend(handles=[Line2D([],[],color=DNA_C,lw=4,label='DNA strand'),
                    Line2D([],[],color=OME_C,lw=4,label="2'-OMe strand"),
                    Line2D([],[],marker='o',ls='',mfc='#c0392b',mec=SURF,ms=7,label="2'-O-methyl group")],
           loc='upper left',bbox_to_anchor=(0.025,0.885),frameon=False,fontsize=10.5,
           labelcolor=INK2,ncol=3,handletextpad=.6,columnspacing=2.4)
fig.suptitle("A single 2′-O-methyl strand converts the whole duplex from B-form to A-form",
             fontsize=15,fontweight='bold',color=INK,x=0.025,ha='left',y=0.972)
fig.text(0.025,0.918,"Top: side view down the helix axis frame.  Bottom: view along the helix axis — "
                     "A-form duplexes are hollow along the axis, B-form is not.",
         fontsize=10,color=MUTED,ha='left')
fig.text(0.025,0.012,"Top-ranked model, seed 1, of each job. ON1 5′-GTTTCCACGGGA-3′ : ON2 5′-TCCCGTGGAAAC-3′.",
         fontsize=8.5,color=MUTED,ha='left')
fig.savefig('../figures/fig1_duplex_structures.png',facecolor=SURF)
print("wrote ../figures/fig1_duplex_structures.png")
for sc in SC:
    D,_=du.load(f'../structures/{sc}_seed1_model0.cif')
    c,F=frame_on_axis(D)
    B=np.array([(D[s][i]['atoms'][a]-c)@F for s in ('ON1','ON2') for i in sorted(D[s])
                for a in du.RING[du.CANON[D[s][i]['comp']]] if a in D[s][i]['atoms']])
    print(f"  {TITLE[sc]:20s} hollow-core radius {np.linalg.norm(B[:,:2],axis=1).min():.2f} A")
