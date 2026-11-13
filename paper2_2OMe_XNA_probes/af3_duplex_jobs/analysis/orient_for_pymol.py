"""Write PDBs rotated so the duplex helix axis lies along +z and the centroid is at the origin.

The segi column of each atom holds the strand name (ON1 / ON2 / mON1 / mON2).

With the axis on z, PyMOL's default camera (looking down -z) gives the AXIAL view directly,
and `turn x, 90` gives the side view -- no hand-tuned orientations, so the four panels are
strictly comparable. The rotation about the axis is fixed by the terminal base pairs (see below).
"""
import numpy as np, os
import duplexutil as du
from cifutil import parse_cif
from pubstyle import STRANDS

SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
OME={'A2M','OMC','OMG','OMU'}
os.makedirs('../structures/oriented',exist_ok=True)

ext=[]
for sc in SC:
    cif=f'../structures/{sc}_seed1_model0.cif'
    D,chem=du.load(cif)
    c,z,_=du.helix_axis(D)
    # Azimuth about the helix axis: put the ON1 -> ON2 direction of the two TERMINAL base
    # pairs (C1' to C1', averaged over both ends) along +x. Every panel is then seen from
    # the same side, with ON1 entering on the left and ON2 on the right at both ends, so
    # the four duplexes are comparable strand for strand and the end labels never collide.
    def across(i,j):
        v=D['ON2'][j]['atoms']["C1'"]-D['ON1'][i]['atoms']["C1'"]
        v=v-np.dot(v,z)*z; return v/np.linalg.norm(v)
    a=across(*du.PAIRS[0])+across(*du.PAIRS[-1])
    x=a/np.linalg.norm(a); y=np.cross(z,x)
    M=np.column_stack([x,y,z])                     # world -> local

    rows=parse_cif(cif)
    # Name each chain ON1 / ON2 / mON1 / mON2 from its SEQUENCE and chemistry. AF3 emits the
    # DNA entity first, so chain A is ON2 in the mON1:ON2 job -- chain ids cannot be trusted.
    chain_res={}
    for r in rows: chain_res.setdefault(r['label_asym_id'],{})[r['seq']]=r['comp']
    chain_chem={}; term={}
    for k,res in chain_res.items():
        seq=''.join(du.CANON[res[i]] for i in sorted(res))
        nm='ON1' if seq in du.ON1 else ('ON2' if seq in du.ON2 else None)
        if nm is None: raise ValueError(f"unrecognised strand {seq} in {cif}")
        chain_chem[k]=('m' if set(res.values())&OME else '')+nm
        term[k]=(min(res),max(res))
    assert sorted(chain_chem.values())==sorted(STRANDS[sc]), (sc,chain_chem)

    out=[]
    for n,r in enumerate(rows,1):
        p=(r['xyz']-c)@M
        el=r['name'][0] if r['name'][0].isalpha() else r['name'][1]
        # segi carries the strand name so PyMOL can colour and label without knowing chain order
        out.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00%6.2f      %-4s%2s\n" % (
            n, (r['name'] if len(r['name'])<4 else r['name'])[:4], r['comp'][:3],
            r['label_asym_id'], r['seq'], p[0],p[1],p[2], r['bfac'],
            chain_chem[r['label_asym_id']], el.rjust(2)))
    open(f'../structures/oriented/{sc}.pdb','w').write("".join(out)+"END\n")
    A=np.array([(r['xyz']-c)@M for r in rows])
    ext.append([np.abs(A[:,0]).max(),np.abs(A[:,1]).max(),np.abs(A[:,2]).max()])
    print(f"  {sc:9s} wrote oriented PDB   extents x{ext[-1][0]:5.1f} y{ext[-1][1]:5.1f} z{ext[-1][2]:5.1f}")

E=np.max(ext,0)
print(f"\ncommon half-extents (A): x {E[0]:.1f}  y {E[1]:.1f}  z {E[2]:.1f}")
R=max(E[0],E[1])+3.0; L=E[2]+3.0
open('../pymol/_box.txt','w').write(f"{R:.2f} {L:.2f}\n")
print(f"box for identical framing: radius {R:.2f}, half-length {L:.2f}")
