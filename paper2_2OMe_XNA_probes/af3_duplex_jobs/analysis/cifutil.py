import numpy as np, collections

def parse_cif(path):
    hdr=[]; rows=[]; state=0
    for line in open(path):
        s=line.strip()
        if s.startswith('_atom_site.'):
            hdr.append(s.split('.',1)[1]); state=1; continue
        if state==1:
            if not s or s.startswith('#'): 
                if rows: break
                continue
            p=s.split()
            if p[0] in ('ATOM','HETATM'):
                rows.append(dict(zip(hdr,p)))
            else: break
    for r in rows:
        r['name']=r['label_atom_id'].strip('"')
        r['comp']=r['label_comp_id']
        r['seq']=int(r['label_seq_id'])
        r['xyz']=np.array([float(r['Cartn_x']),float(r['Cartn_y']),float(r['Cartn_z'])])
        r['bfac']=float(r['B_iso_or_equiv'])
    return rows

def residues(path):
    """OrderedDict seq -> (comp, {atomname: xyz}), plus per-residue mean pLDDT"""
    rows=parse_cif(path)
    res=collections.OrderedDict()
    for r in rows:
        d=res.setdefault(r['seq'], {'comp':r['comp'],'atoms':{},'b':[]})
        d['atoms'][r['name']]=r['xyz']; d['b'].append(r['bfac'])
    for k in res: res[k]['plddt']=float(np.mean(res[k]['b']))
    return res

def torsion(p0,p1,p2,p3):
    b0=p0-p1; b1=p2-p1; b2=p3-p2
    b1n=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1n)*b1n
    w=b2-np.dot(b2,b1n)*b1n
    x=np.dot(v,w); y=np.dot(np.cross(b1n,v),w)
    return np.degrees(np.arctan2(y,x))

def pseudorotation(a):
    """Altona-Sundaralingam P and amplitude from ring torsions. Returns (P deg 0-360, nu_max)."""
    try:
        n0=torsion(a["C4'"],a["O4'"],a["C1'"],a["C2'"])
        n1=torsion(a["O4'"],a["C1'"],a["C2'"],a["C3'"])
        n2=torsion(a["C1'"],a["C2'"],a["C3'"],a["C4'"])
        n3=torsion(a["C2'"],a["C3'"],a["C4'"],a["O4'"])
        n4=torsion(a["C3'"],a["C4'"],a["O4'"],a["C1'"])
    except KeyError:
        return None,None
    num=(n4+n1)-(n3+n0); den=2*n2*(np.sin(np.radians(36))+np.sin(np.radians(72)))
    # nu_j = numax*cos(P + 144*(j-2))  =>  atan2(num,den) IS P directly (validated); no +180 fix.
    P=np.degrees(np.arctan2(num,den))%360.0
    numax=n2/np.cos(np.radians(P))
    return P,abs(numax)

def pucker_name(P):
    if P is None: return '?'
    # standard 10 conformer bins, 36 deg each starting at -18
    names=["C3'-endo","C4'-exo","O4'-endo","C1'-exo","C2'-endo","C3'-exo",
           "C4'-endo","O4'-exo","C1'-endo","C2'-exo"]
    idx=int(((P+18)%360)//36)
    return names[idx]

def chi(a,comp):
    """glycosidic torsion; purine O4'-C1'-N9-C4, pyrimidine O4'-C1'-N1-C2"""
    pur = 'N9' in a
    try:
        if pur: return torsion(a["O4'"],a["C1'"],a['N9'],a['C4'])
        return torsion(a["O4'"],a["C1'"],a['N1'],a['C2'])
    except KeyError: return None
