import numpy as np, glob, os, itertools
from cifutil import residues
from kabsch import kabsch

CANON={'DA':'A','DC':'C','DG':'G','DT':'T','A2M':'A','OMC':'C','OMG':'G','OMU':'U'}
RING={'A':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],'G':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],
      'C':["N1","C2","N3","C4","C5","C6"],'T':["N1","C2","N3","C4","C5","C6"],'U':["N1","C2","N3","C4","C5","C6"]}

# stems present in DNA AND all three 2'-OMe models
STEMS={'I  (1-6 / 45-50)':   [(1,50),(2,49),(3,48),(4,47),(5,46),(6,45)],
       'II (13-15 / 22-24)': [(13,24),(14,23),(15,22)],
       'III(31-33 / 41-43)': [(31,43),(32,42),(33,41)]}
COMMON=["P","O5'","C5'","C4'","O4'","C3'","O3'","C1'","C2'"]

def load(f):
    res=residues(f); out={}
    for i,r in res.items():
        b=CANON[r['comp']]; a=r['atoms']
        pts=np.array([a[x] for x in RING[b] if x in a]); c=pts.mean(0)
        n=np.linalg.svd(pts-c)[2][2]
        out[i]=dict(b=b,a=a,c=c,n=n)
    return out

def bp_frame(S,i,j,nxt):
    C1i,C1j=S[i]['a']["C1'"],S[j]['a']["C1'"]
    o=(C1i+C1j)/2
    x=C1j-C1i; x/=np.linalg.norm(x)
    n1,n2=S[i]['n'],S[j]['n']
    if np.dot(n1,n2)<0: n2=-n2
    z=(n1+n2); z/=np.linalg.norm(z)
    if nxt is not None and np.dot(z,nxt-C1i)<0: z=-z
    z=z-np.dot(z,x)*x; z/=np.linalg.norm(z)
    y=np.cross(z,x)
    return o,np.column_stack([x,y,z])

def helical(S,stem):
    """Returns (twist, helical_rise, origins, global_axis, step_rise, bend).

    twist        = rotation about the local helix (screw) axis  -- the true twist
    helical_rise = translation along that screw axis            -- compare to A 2.6 / B 3.4 A
    step_rise    = translation along the mean base-pair normal  -- the 3DNA 'Rise' step parameter
    bend         = roll+tilt component of the step rotation

    NOTE: helical_rise and step_rise are different quantities. They coincide in B-form
    (base pairs sit on the axis) but diverge in A-form, where large roll displaces the
    base pairs off the axis. That divergence is itself an A-form signature.
    """
    tw=[];ri=[];origins=[];axes=[];sri=[];bd=[]
    frames=[]
    for k,(i,j) in enumerate(stem):
        nxt=S[stem[k+1][0]]['a']["C1'"] if k+1<len(stem) else None
        if nxt is None and k>0: nxt=2*S[i]['a']["C1'"]-S[stem[k-1][0]]['a']["C1'"]
        o,F=bp_frame(S,i,j,nxt); frames.append((o,F)); origins.append(o)
    for k in range(len(frames)-1):
        o1,F1=frames[k]; o2,F2=frames[k+1]
        R=F2@F1.T
        ang=np.degrees(np.arccos(np.clip((np.trace(R)-1)/2,-1,1)))
        w,v=np.linalg.eig(R); ax=np.real(v[:,np.argmin(np.abs(w-1))]); ax/=np.linalg.norm(ax)
        zavg=(F1[:,2]+F2[:,2]); zavg/=np.linalg.norm(zavg)
        if np.dot(ax,zavg)<0: ax=-ax
        # decompose the step rotation against the MEAN BASE-PAIR NORMAL (not the screw axis --
        # decomposing about the screw axis is trivially all-twist and gives bend == 0).
        rv=np.radians(ang)*ax
        tw.append(np.degrees(np.dot(rv,zavg)))
        bd.append(np.degrees(np.linalg.norm(rv-np.dot(rv,zavg)*zavg)))
        ri.append(float(np.dot(o2-o1,ax)))
        sri.append(float(np.dot(o2-o1,zavg)))
        axes.append(ax)
    origins=np.array(origins)
    gax=origins[-1]-origins[0]; gax/=np.linalg.norm(gax)
    return np.array(tw),np.array(ri),origins,gax,np.array(sri),np.array(bd)

files=sorted(glob.glob('../structures/*_model0.cif'))
tags=[os.path.basename(f).replace('_model0.cif','') for f in files]
Ss={t:load(f) for t,f in zip(tags,files)}

print("="*100); print("F) HELICAL PARAMETERS of the three conserved stems"); print("="*100)
print("    A-form reference: twist ~32 deg, helical rise ~2.6 A | B-form: twist ~36 deg, helical rise ~3.4 A\n")
print(f"  {'stem':22s}"+"".join(f"{t:>26s}" for t in tags))
for nm,st in STEMS.items():
    row=""
    for t in tags:
        tw,ri,_,_,sri,bd=helical(Ss[t],st)
        row+=f"{('%.1f deg / %.2f A'%(tw.mean(),ri.mean())):>26s}"
    print(f"  {nm:22s}"+row)
print("    (cell = mean TWIST about the helix axis / mean HELICAL RISE along it)\n")
print(f"  {'':22s}"+"".join(f"{t:>26s}" for t in tags))
for lab,idx in [("twist (deg)",0),("helical rise (A)",1),("step rise (A)",4),("bend roll+tilt (deg)",5)]:
    row=""
    for t in tags:
        v=np.concatenate([helical(Ss[t],st)[idx] for st in STEMS.values()])
        row+=f"{v.mean():26.2f}"
    print(f"  {lab:22s}"+row)
print("    Twist barely differs. The discriminating quantities are HELICAL RISE and the")
print("    helical-vs-step rise gap (A-form displaces base pairs off the axis; B-form does not).")

print("\n"+"="*100); print("G) PER-STEM RMSD: superimpose each stem ALONE onto the DNA model"); print("="*100)
dna=[t for t in tags if t.startswith('DNA')][0]
print(f"  {'stem':22s}"+"".join(f"{t:>20s}" for t in tags if t!=dna))
for nm,st in STEMS.items():
    resids=sorted({r for p in st for r in p})
    row=""
    for t in tags:
        if t==dna: continue
        P=np.array([Ss[t][i]['a'][n] for i in resids for n in COMMON])
        Q=np.array([Ss[dna][i]['a'][n] for i in resids for n in COMMON])
        row+=f"{('%.2f A'%kabsch(P,Q)[2]):>20s}"
    print(f"  {nm:22s}"+row)

print("\n"+"="*100); print("H) INTER-STEM ORIENTATION (angle between stem helical axes, deg)"); print("="*100)
print(f"  {'pair':22s}"+"".join(f"{t:>26s}" for t in tags))
names=list(STEMS)
for a,b in itertools.combinations(range(3),2):
    row=""
    for t in tags:
        ax1=helical(Ss[t],STEMS[names[a]])[3]
        ax2=helical(Ss[t],STEMS[names[b]])[3]
        row+=f"{('%.1f'%np.degrees(np.arccos(np.clip(abs(np.dot(ax1,ax2)),-1,1)))):>26s}"
    print(f"  {names[a][:3]+' vs '+names[b][:3]:22s}"+row)

print("\n"+"="*100); print("I) GLOBAL SHAPE"); print("="*100)
for t in tags:
    P=np.array([Ss[t][i]['a']["C1'"] for i in sorted(Ss[t])])
    rg=np.sqrt(((P-P.mean(0))**2).sum(1).mean())
    ee=np.linalg.norm(P[0]-P[-1])
    ext=np.linalg.svd(P-P.mean(0))[1]/np.sqrt(len(P))
    print(f"  {t:22s} Rg(C1') = {rg:5.2f} A   5'-3' end distance = {ee:5.2f} A   principal extents = {ext[0]:.1f}/{ext[1]:.1f}/{ext[2]:.1f}")
