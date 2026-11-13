"""Base-pair frames and local helical axis for the CAP:SXT duplex (CAP i pairs SXT 26-i)."""
import numpy as np, strandutil as su
def bp_frames(D):
    fr=[]
    for k,(i,j) in enumerate(su.PAIRS):
        A=D['CAP'][i]; B=D['SXT'][j]
        C1i=A['atoms']["C1'"]; C1j=B['atoms']["C1'"]; o=(C1i+C1j)/2
        x=C1j-C1i; x/=np.linalg.norm(x)
        _,n1=su.base_frame(A['atoms'],su.CANON[A['comp']]); _,n2=su.base_frame(B['atoms'],su.CANON[B['comp']])
        if np.dot(n1,n2)<0: n2=-n2
        z=n1+n2; z/=np.linalg.norm(z)
        nxt=D['CAP'][su.PAIRS[k+1][0]]['atoms']["C1'"] if k+1<len(su.PAIRS) else 2*C1i-D['CAP'][su.PAIRS[k-1][0]]['atoms']["C1'"]
        if np.dot(z,nxt-C1i)<0: z=-z
        z=z-np.dot(z,x)*x; z/=np.linalg.norm(z)
        fr.append((o,np.column_stack([x,np.cross(z,x),z])))
    return fr
def helical(D):
    fr=bp_frames(D); tw=[];hr=[];bd=[];axpts=[];axdir=[]
    for k in range(len(fr)-1):
        o1,F1=fr[k]; o2,F2=fr[k+1]; R=F2@F1.T
        ang=np.arccos(np.clip((np.trace(R)-1)/2,-1,1))
        ax=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/(2*np.sin(ang))
        z=F1[:,2]+F2[:,2]; z/=np.linalg.norm(z)
        if np.dot(ax,z)<0: ax=-ax
        rv=ang*ax
        tw.append(np.degrees(np.dot(rv,z))); bd.append(np.degrees(np.linalg.norm(rv-np.dot(rv,z)*z)))
        hr.append(float(np.dot(o2-o1,ax)))
        t=o2-R@o1; tp=t-np.dot(t,ax)*ax; p=np.linalg.pinv(np.eye(3)-R)@tp
        axpts.append(p-np.dot(p,ax)*ax+np.dot(o1,ax)*ax); axdir.append(ax)
    return np.array(tw),np.array(hr),np.array(bd),np.array(axpts),np.array(axdir)
def helix_axis(D):
    _,_,_,pts,dirs=helical(D); d=dirs.mean(0); d/=np.linalg.norm(d); return pts.mean(0),d
