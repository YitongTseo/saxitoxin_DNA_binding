import numpy as np
def kabsch(P,Q):
    """Proper-rotation superposition of P onto Q (no reflection). Returns R,t,rmsd."""
    Pc=P.mean(0); Qc=Q.mean(0); P0=P-Pc; Q0=Q-Qc
    H=P0.T@Q0; U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    rmsd=float(np.sqrt(((P0@R.T-Q0)**2).sum()/len(P)))
    return R, Qc-Pc@R.T, rmsd
