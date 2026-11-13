"""Strand-aware loading for the capture-probe systems. Strands are identified by SEQUENCE,
never by chain id (AF3 reorders entities: the DNA entity comes first in the hybrid job)."""
import numpy as np, collections, os
from cifutil import parse_cif, pseudorotation

CANON={'DA':'A','DC':'C','DG':'G','DT':'T','A2M':'A','OMC':'C','OMG':'G','OMU':'U'}
OME={'A2M','OMC','OMG','OMU'}
SEQ={'CAP':{'ACGCCGTCGCACACGTAGGTGATGT','ACGCCGUCGCACACGUAGGUGAUGU'},
     'SXT':{'ACATCACCTACGTGTGCGACGGCGT'}}
N=25
PAIRS=[(i,N+1-i) for i in range(1,N+1)]          # CAP i pairs with SXT 26-i
RING={'A':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],'G':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],
      'C':["N1","C2","N3","C4","C5","C6"],'T':["N1","C2","N3","C4","C5","C6"],'U':["N1","C2","N3","C4","C5","C6"]}
SYSTEMS=['ss_capture_on','ss_capture_mon','ss_sxta4','duplex_capture_on_sxta4','duplex_capture_mon_sxta4']
LABEL={'ss_capture_on':'ss Capture ON (DNA)','ss_capture_mon':"ss Capture mON (2'-OMe)",
       'ss_sxta4':'ss sxtA4 (DNA)','duplex_capture_on_sxta4':'Capture ON : sxtA4  (DNA:DNA)',
       'duplex_capture_mon_sxta4':"Capture mON : sxtA4  (2'-OMe:DNA)"}

# Names used in the figures, keyed by the segi written to structures/oriented/*.pdb.
# The probes keep the chemistry colours used everywhere else (blue DNA, orange 2'-OMe); the
# sxtA4 target gets a lighter blue so it can be told from the DNA probe in the DNA:DNA duplex.
NAME={'CAP':'Capture ON','mCAP':'Capture mON','SXT':'sxtA4'}
SHORTNAME={'CAP':'ON','mCAP':'mON','SXT':'sxtA4'}
SCOL={'CAP':'#2a78d6','mCAP':'#eb6834','SXT':'#9cc9f5'}
SCOL_INK={'CAP':'#1f62b5','mCAP':'#c9480f','SXT':'#4d8fd6'}

def load(cif):
    rows=parse_cif(cif); ch=collections.OrderedDict()
    for r in rows:
        d=ch.setdefault(r['label_asym_id'],collections.OrderedDict()).setdefault(
            r['seq'],{'comp':r['comp'],'atoms':{},'b':[]})
        d['atoms'][r['name']]=r['xyz']; d['b'].append(r['bfac'])
    out={}; chem={}
    for c,res in ch.items():
        for k in res: res[k]['plddt']=float(np.mean(res[k]['b']))
        seq=''.join(CANON[res[k]['comp']] for k in sorted(res))
        nm=next((n for n,s in SEQ.items() if seq in s),None)
        if nm is None: raise ValueError(f'unrecognised strand {seq} in {cif}')
        out[nm]=res; chem[nm]="2'-OMe" if any(res[k]['comp'] in OME for k in res) else 'DNA'
    return out,chem

def system(path):
    b=os.path.basename(path); return b.split('_seed')[0]

def seed_model(path):
    b=os.path.basename(path)[:-4]; s,m=b.split('_seed')[1].split('_model'); return int(s),int(m)

def base_frame(a,b):
    pts=np.array([a[x] for x in RING[b] if x in a]); c=pts.mean(0); n=np.linalg.svd(pts-c)[2][2]; return c,n

WC={('A','T'),('T','A'),('A','U'),('U','A'),('G','C'),('C','G')}
def wc_pairs(D, dmax=3.4):
    """Detect Watson-Crick pairs by the central H-bond (purine N1 .. pyrimidine N3) plus
    a sugar-sugar C1'-C1' distance window (9.5-11.5 A). Works within and between strands.
    Returns list of ((strand,i),(strand,j)) with i<j in a canonical order."""
    res=[(s,i,D[s][i]) for s in D for i in D[s]]
    found=[]
    for a in range(len(res)):
        for b in range(a+1,len(res)):
            sa,ia,A=res[a]; sb,ib,B=res[b]
            if sa==sb and abs(ia-ib)<3: continue
            bA=CANON[A['comp']]; bB=CANON[B['comp']]
            if (bA,bB) not in WC: continue
            pur,pyr=(A,B) if bA in 'AG' else (B,A)
            try:
                d=np.linalg.norm(pur['atoms']['N1']-pyr['atoms']['N3'])
                c=np.linalg.norm(A['atoms']["C1'"]-B['atoms']["C1'"])
            except KeyError: continue
            if d<dmax and 9.0<c<12.0: found.append(((sa,ia),(sb,ib)))
    return found

def puckers(D,strand):
    return np.array([pseudorotation(D[strand][i]['atoms'])[0] for i in sorted(D[strand])])

def coords(D,strand,names=("P","C1'")):
    return np.array([D[strand][i]['atoms'][n] for i in sorted(D[strand]) for n in names if n in D[strand][i]['atoms']])

# ---- generic pairing (>=2 base N/O contacts <3.4 A) and dot-bracket ----
def base_atoms(a):
    return {k:v for k,v in a.items() if (k[0] in 'NO') and "'" not in k and k not in ('OP1','OP2','O3P','O5P')}
def all_pairs(D):
    res=[(s,i,D[s][i]) for s in D for i in D[s]]; out=[]
    for x in range(len(res)):
        for y in range(x+1,len(res)):
            sa,ia,A=res[x]; sb,ib,B=res[y]
            if sa==sb and abs(ia-ib)<3: continue
            try: c=np.linalg.norm(A['atoms']["C1'"]-B['atoms']["C1'"])
            except KeyError: continue
            if not 8.0<c<12.5: continue
            ba=base_atoms(A['atoms']); bb=base_atoms(B['atoms'])
            n=sum(1 for p in ba.values() for q in bb.values() if np.linalg.norm(p-q)<3.4)
            if n>=2:
                t=CANON[A['comp']]+CANON[B['comp']]
                kind='WC' if t in ('AT','TA','AU','UA','GC','CG') else ('GU' if t in ('GU','UG','GT','TG') else 'nc')
                out.append(((sa,ia),(sb,ib),kind))
    return out

def dotbracket(pairs,n=25):
    """simple dot-bracket; crossing pairs get [] to flag pseudoknots"""
    s=['.']*n; used=[]
    for (sa,ia),(sb,ib),k in sorted(pairs,key=lambda p:p[0][1]):
        cross=any((a<ia<b<ib) or (ia<a<ib<b) for a,b in used)
        o,c=('[',']') if cross else ('(',')')
        if s[ia-1]=='.' and s[ib-1]=='.': s[ia-1]=o; s[ib-1]=c; used.append((ia,ib))
    return ''.join(s)

