"""Strand-aware loading for the ON1:ON2 duplex models.

AF3 reorders entities (it emits the DNA entity first), so chain A is NOT always ON1 --
in the ON1-XNA/ON2-DNA jobs the chains are swapped. Everything here identifies strands
by SEQUENCE, never by chain id.
"""
import numpy as np, collections, os, re
from cifutil import parse_cif, pseudorotation, torsion

CANON={'DA':'A','DC':'C','DG':'G','DT':'T','A2M':'A','OMC':'C','OMG':'G','OMU':'U'}
OME={'A2M','OMC','OMG','OMU'}
ON1={'GTTTCCACGGGA','GUUUCCACGGGA'}
ON2={'TCCCGTGGAAAC','UCCCGUGGAAAC'}
RING={'A':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],'G':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],
      'C':["N1","C2","N3","C4","C5","C6"],'T':["N1","C2","N3","C4","C5","C6"],'U':["N1","C2","N3","C4","C5","C6"]}

def load(cif):
    """-> {'ON1': {i: {...}}, 'ON2': {...}}, {'ON1': 'DNA'|"2'-OMe", ...}"""
    rows=parse_cif(cif)
    ch=collections.OrderedDict()
    for r in rows:
        d=ch.setdefault(r['label_asym_id'],collections.OrderedDict()).setdefault(
            r['seq'], {'comp':r['comp'],'atoms':{},'b':[]})
        d['atoms'][r['name']]=r['xyz']; d['b'].append(r['bfac'])
    out={}; chem={}
    for c,res in ch.items():
        for k in res: res[k]['plddt']=float(np.mean(res[k]['b']))
        seq=''.join(CANON[res[k]['comp']] for k in sorted(res))
        nm='ON1' if seq in ON1 else ('ON2' if seq in ON2 else None)
        if nm is None: raise ValueError(f"unrecognised strand {seq} in {cif}")
        out[nm]=res
        chem[nm]="2'-OMe" if any(res[k]['comp'] in OME for k in res) else 'DNA'
    if set(out)!={'ON1','ON2'}: raise ValueError(f"expected ON1+ON2 in {cif}, got {set(out)}")
    return out, chem

def scenario(path):
    """DNA-DNA / XNA-DNA / DNA-XNA / XNA-XNA  from the filename (ON1-ON2 order)."""
    return os.path.basename(path).split('_')[0]

def label(sc):
    a,b=sc.split('-')
    f=lambda x: "2'-OMe" if x=='XNA' else 'DNA'
    return f"ON1 {f(a)} : ON2 {f(b)}"

# ON1 position i pairs with ON2 position 13-i
PAIRS=[(i,13-i) for i in range(1,13)]

def base_frame(a,b):
    pts=np.array([a[x] for x in RING[b] if x in a])
    c=pts.mean(0); n=np.linalg.svd(pts-c)[2][2]
    return c,n

def bp_frames(D):
    """Base-pair origins and frames along the duplex, ON1 5'->3'."""
    fr=[]
    for k,(i,j) in enumerate(PAIRS):
        A=D['ON1'][i]; B=D['ON2'][j]
        bA=CANON[A['comp']]; bB=CANON[B['comp']]
        C1i=A['atoms']["C1'"]; C1j=B['atoms']["C1'"]
        o=(C1i+C1j)/2
        x=C1j-C1i; x/=np.linalg.norm(x)
        _,n1=base_frame(A['atoms'],bA); _,n2=base_frame(B['atoms'],bB)
        if np.dot(n1,n2)<0: n2=-n2
        z=n1+n2; z/=np.linalg.norm(z)
        nxt=D['ON1'][PAIRS[k+1][0]]['atoms']["C1'"] if k+1<len(PAIRS) else None
        if nxt is None:
            nxt=2*C1i-D['ON1'][PAIRS[k-1][0]]['atoms']["C1'"]
        if np.dot(z,nxt-C1i)<0: z=-z
        z=z-np.dot(z,x)*x; z/=np.linalg.norm(z)
        fr.append((o,np.column_stack([x,np.cross(z,x),z])))
    return fr

def helical(D):
    """Per-step twist (about mean bp normal), helical rise (along screw axis), step rise, bend."""
    fr=bp_frames(D); tw=[];hr=[];sr=[];bd=[]
    for k in range(len(fr)-1):
        o1,F1=fr[k]; o2,F2=fr[k+1]
        R=F2@F1.T
        ang=np.arccos(np.clip((np.trace(R)-1)/2,-1,1))
        if ang<1e-8: continue
        ax=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/(2*np.sin(ang))
        z=F1[:,2]+F2[:,2]; z/=np.linalg.norm(z)
        if np.dot(ax,z)<0: ax=-ax
        rv=ang*ax
        tw.append(np.degrees(np.dot(rv,z)))
        bd.append(np.degrees(np.linalg.norm(rv-np.dot(rv,z)*z)))
        hr.append(float(np.dot(o2-o1,ax)))
        sr.append(float(np.dot(o2-o1,z)))
    return tuple(np.array(x) for x in (tw,hr,sr,bd))

def puckers(D,strand):
    return np.array([pseudorotation(D[strand][i]['atoms'])[0] for i in sorted(D[strand])])


def helix_axis(D):
    """Proper local-helical-axis fit.

    For each base-pair step the transform frame_k -> frame_k+1 is a screw motion
    (rotation R about an axis, plus a translation along it). The axis DIRECTION is
    the rotation axis; a POINT on the axis is the fixed point of the in-plane
    rotation, from (I - R) p = t_perp solved with a pseudo-inverse. Averaging those
    per-step axis points and directions gives the duplex axis.

    Fitting a straight line through base-pair origins does NOT work: in A-form the
    origins are displaced ~5 A from the axis and spiral around it, so over ~1 turn
    the centroid is offset and the fitted direction is skewed.
    """
    fr=bp_frames(D); pts=[]; dirs=[]
    for k in range(len(fr)-1):
        o1,F1=fr[k]; o2,F2=fr[k+1]
        R=F2@F1.T
        ang=np.arccos(np.clip((np.trace(R)-1)/2,-1,1))
        if ang<1e-6: continue
        a=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/(2*np.sin(ang))
        a/=np.linalg.norm(a)
        z=F1[:,2]+F2[:,2]
        if np.dot(a,z)<0: a=-a
        t=o2-R@o1                      # o2 = R o1 + t
        tp=t-np.dot(t,a)*a             # component perpendicular to the axis
        p=np.linalg.pinv(np.eye(3)-R)@tp
        pts.append(p-np.dot(p,a)*a + np.dot(o1,a)*a)   # slide to this step's height
        dirs.append(a)
    pts=np.array(pts); dirs=np.array(dirs)
    d=dirs.mean(0); d/=np.linalg.norm(d)
    c=pts.mean(0)
    return c, d, pts
