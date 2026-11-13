import numpy as np, glob, os, itertools, collections
from cifutil import residues

# map modified/DNA comps to a canonical base letter
CANON={'DA':'A','DC':'C','DG':'G','DT':'T','A':'A','C':'C','G':'G','U':'U',
       'A2M':'A','OMC':'C','OMG':'G','OMU':'U'}
PUR={'A','G'}
RING={'A':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],
      'G':["N9","C8","N7","C5","C6","N1","C2","N3","C4"],
      'C':["N1","C2","N3","C4","C5","C6"],
      'T':["N1","C2","N3","C4","C5","C6"],
      'U':["N1","C2","N3","C4","C5","C6"]}
# polar atoms on the base that can H-bond
POLAR={'A':["N1","N3","N6","N7"],'G':["N1","N2","N3","N7","O6"],
       'C':["N3","N4","O2"],'T':["N3","O2","O4"],'U':["N3","O2","O4"]}
# canonical Watson-Crick atom pairs
WC={('G','C'):[("N1","N3"),("N2","O2"),("O6","N4")],
    ('A','T'):[("N1","N3"),("N6","O4")],
    ('A','U'):[("N1","N3"),("N6","O4")]}
# G-tetrad Hoogsteen: donor G(i) N1->O6 G(j), N2->N7 G(j)
TETRAD=[("N1","O6"),("N2","N7")]

def base_frame(a,b):
    pts=np.array([a[x] for x in RING[b] if x in a])
    c=pts.mean(0); n=np.linalg.svd(pts-c)[2][2]
    return c,n

def analyze(f, hb=3.4):
    res=residues(f)
    info={}
    for i,r in res.items():
        b=CANON[r['comp']]; a=r['atoms']
        c,n=base_frame(a,b)
        info[i]=dict(b=b,a=a,c=c,n=n,plddt=r['plddt'])
    pairs=[]
    for i,j in itertools.combinations(sorted(res),2):
        A,B=info[i],info[j]
        if np.linalg.norm(A['c']-B['c'])>7.0: continue
        d_c1=np.linalg.norm(A['a']["C1'"]-B['a']["C1'"])
        ang=np.degrees(np.arccos(min(1,abs(np.dot(A['n'],B['n'])))))
        hbonds=[]
        for x in POLAR[A['b']]:
            for y in POLAR[B['b']]:
                if x in A['a'] and y in B['a']:
                    d=np.linalg.norm(A['a'][x]-B['a'][y])
                    if d<hb: hbonds.append((x,y,d))
        if len(hbonds)<2 or ang>50: continue
        # classify
        kind='non-canonical'
        key=(A['b'],B['b']); rkey=(B['b'],A['b'])
        got={(x,y) for x,y,_ in hbonds}
        if key in WC and sum(1 for p in WC[key] if p in got)>=2: kind='WC'
        elif rkey in WC and sum(1 for p in WC[rkey] if (p[1],p[0]) in got)>=2: kind='WC'
        elif A['b']=='G' and B['b']=='G' and (sum(1 for p in TETRAD if p in got)>=2 or sum(1 for p in TETRAD if (p[1],p[0]) in got)>=2): kind='G:G Hoogsteen'
        pairs.append((i,j,A['b'],B['b'],kind,d_c1,ang,len(hbonds)))
    return res,info,pairs

def dotbracket(n,pairs):
    s=['.']*n
    used=set()
    # keep only nested, one partner each, WC-ish
    pl=sorted([p for p in pairs], key=lambda p:-p[7])
    chosen=[]
    for i,j,bi,bj,k,dc,an,nh in pl:
        if i in used or j in used: continue
        used.add(i); used.add(j); chosen.append((i,j))
    for i,j in chosen:
        s[i-1]='('; s[j-1]=')'
    return ''.join(s), chosen

SEQ_DNA="GGCGGGTTTTGAGGGTCGCATCCCGTGGAAACAGGTTCATTGTTCCCGCC"
files=sorted(glob.glob('../structures/*_model0.cif'))
print("="*100)
print("BASE-PAIR / SECONDARY-STRUCTURE COMPARISON  (geometric detection: >=2 H-bonds <3.4 A,")
print("base-plane angle <50 deg).  Sequence (DNA numbering, U in place of T for the 2'-OMe):")
print("   "+SEQ_DNA)
print("="*100)
allpairs={}
for f in files:
    tag=os.path.basename(f).replace('_model0.cif','')
    res,info,pairs=analyze(f)
    allpairs[tag]={(p[0],p[1]):p for p in pairs}
    kinds=collections.Counter(p[4] for p in pairs)
    db,chosen=dotbracket(50,pairs)
    print(f"\n--- {tag}")
    print(f"    total pairs detected: {len(pairs)}   {dict(kinds)}")
    print(f"    dot-bracket (greedy, best-Hbond-count first):")
    print(f"      {SEQ_DNA}")
    print(f"      {db}")
    wc=[p for p in pairs if p[4]=='WC']
    print(f"    Watson-Crick pairs ({len(wc)}): " + ", ".join(f"{p[2]}{p[0]}:{p[3]}{p[1]}" for p in sorted(wc)))
    nc=[p for p in pairs if p[4]!='WC']
    if nc: print(f"    non-WC pairs ({len(nc)}): " + ", ".join(f"{p[2]}{p[0]}:{p[3]}{p[1]}[{p[4]}]" for p in sorted(nc)))

print("\n"+"="*100); print("SHARED vs UNIQUE PAIRS"); print("="*100)
tags=list(allpairs)
dna=[t for t in tags if t.startswith('DNA')][0]
xnas=[t for t in tags if t.startswith('XNA')]
xcommon=set.intersection(*[set(allpairs[t]) for t in xnas])
print(f"  pairs found in ALL THREE 2'-OMe models ({len(xcommon)}): "+", ".join(f"{i}:{j}" for i,j in sorted(xcommon)))
print(f"  pairs in DNA model ({len(allpairs[dna])}): "+", ".join(f"{i}:{j}" for i,j in sorted(allpairs[dna])))
print(f"  shared DNA & all-XNA: "+str(sorted(xcommon & set(allpairs[dna]))))
for t in xnas:
    s=set(allpairs[t]); d=set(allpairs[dna])
    print(f"  {t:18s} vs DNA:  shared {len(s&d):2d}   XNA-only {len(s-d):2d}   DNA-only {len(d-s):2d}   Jaccard {len(s&d)/max(1,len(s|d)):.2f}")
