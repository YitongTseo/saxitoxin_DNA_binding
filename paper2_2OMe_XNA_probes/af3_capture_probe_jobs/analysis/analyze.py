"""Quantitative analysis of the 75 AF3 models (5 systems x 3 seeds x 5 models).
Prints tables and writes _results.json for the figures/report."""
import numpy as np, glob, collections, json, itertools
import strandutil as su
from cifutil import pseudorotation
from kabsch import kabsch

files=sorted(glob.glob('../structures/*.cif'))
by=collections.defaultdict(list)
for f in files: by[su.system(f)].append(f)
OUT={}

# ---------------- generic pairing incl. wobble: >=2 base-base N/O contacts < 3.4 A ----------------
from strandutil import base_atoms, all_pairs, dotbracket

print("="*100); print("A) CONFIDENCE + PAIRING  (15 models per system)"); print("="*100)
print(f"{'system':36s}{'pLDDT mean':>11s}{'min':>6s}{'canon bp':>10s}{'intra pairs (WC/GU)':>22s}")
for sysn in su.SYSTEMS:
    pl=[];canon=[];intra=[];paircount=collections.Counter();pos_pl=collections.defaultdict(list)
    for f in by[sysn]:
        D,chem=su.load(f)
        pl.append(np.mean([D[s][i]['plddt'] for s in D for i in D[s]]))
        for s in D: pos_pl[s].append([D[s][i]['plddt'] for i in sorted(D[s])])
        P=all_pairs(D)
        canon.append(sum(1 for a,b,k in P if a[0]!=b[0] and a[1]+b[1]==26 and k=='WC'))
        ip=[(a,b,k) for a,b,k in P if a[0]==b[0]]
        intra.append((sum(k=='WC' for *_,k in ip),sum(k=='GU' for *_,k in ip)))
        for a,b,k in ip: paircount[(a[1],b[1],k)]+=1
    OUT[sysn]=dict(plddt=pl,canon=canon,intra=intra,
                   pos_plddt={s:np.mean(v,0).tolist() for s,v in pos_pl.items()},
                   paircount={f"{a}-{b}:{k}":n for (a,b,k),n in paircount.items()})
    wc=np.mean([w for w,g in intra]); gu=np.mean([g for w,g in intra])
    print(f"{su.LABEL[sysn]:36s}{np.mean(pl):11.1f}{np.min(pl):6.1f}{(f'{np.mean(canon):.1f}/25' if canon and len(D)==2 else '-'):>10s}{f'{wc:.1f} / {gu:.1f}':>22s}")

print("\nConsensus intramolecular pairs (present in >= 8/15 models), single strands:")
for sysn in su.SYSTEMS[:3]:
    cons=[(a,b,k) for (a,b,k),n in ((tuple(map(lambda x:x if not x.isdigit() else int(x), key.replace(':','-').split('-'))),n) for key,n in OUT[sysn]['paircount'].items()) if n>=8]
    cons=sorted(cons)
    seq=next(iter(su.SEQ['CAP'] if 'capture' in sysn else su.SEQ['SXT']))
    if 'mon' in sysn: seq=seq.replace('T','U')
    pairs=[((('x',a)),(('x',b)),k) for a,b,k in cons]
    print(f"  {su.LABEL[sysn]}")
    print(f"     5'-{seq}-3'")
    print(f"        {dotbracket(pairs)}   {[(a,b,k) for a,b,k in cons]}")
    OUT[sysn]['consensus']=cons; OUT[sysn]['dotbracket']=dotbracket(pairs); OUT[sysn]['seq']=seq

# ---------------- ensemble convergence ----------------
print("\n"+"="*100); print("B) CONVERGENCE  pairwise RMSD on P + C1' atoms (A), within system / across seeds"); print("="*100)
def xyz(D):
    return np.vstack([su.coords(D,s) for s in sorted(D)])
for sysn in su.SYSTEMS:
    X={f:xyz(su.load(f)[0]) for f in by[sysn]}
    fs=by[sysn]; all_r=[];cross=[]
    for a,b in itertools.combinations(fs,2):
        r=kabsch(X[a],X[b])[2]; all_r.append(r)
        if su.seed_model(a)[0]!=su.seed_model(b)[0]: cross.append(r)
    OUT[sysn]['rmsd_all']=float(np.mean(all_r)); OUT[sysn]['rmsd_max']=float(np.max(all_r)); OUT[sysn]['rmsd_cross']=float(np.mean(cross))
    print(f"{su.LABEL[sysn]:36s} mean {np.mean(all_r):5.2f}   max {np.max(all_r):5.2f}   across-seed mean {np.mean(cross):5.2f}")

# between the two duplexes (on the common sxtA4 strand + CAP strand, both 25 nt)
A=[xyz(su.load(f)[0]) for f in by['duplex_capture_on_sxta4']]
B=[xyz(su.load(f)[0]) for f in by['duplex_capture_mon_sxta4']]
# note: strand order in xyz is sorted keys CAP,SXT for both -> comparable
xr=[kabsch(a,b)[2] for a in A for b in B]
OUT['duplex_cross_rmsd']=float(np.mean(xr))
print(f"\n  DNA:DNA  vs  2'-OMe:DNA duplex (all 15x15 pairs):  mean {np.mean(xr):.2f} A   range {np.min(xr):.2f}-{np.max(xr):.2f}")

# ---------------- sugar pucker ----------------
print("\n"+"="*100); print("C) SUGAR PUCKER  pseudorotation P per strand (median, IQR) and % in C3'-endo / C2'-endo families"); print("="*100)
def fam(P):
    P=np.asarray(P); north=np.mean(((P+18)%360)<72)      # C3'-endo + C4'-exo  (-18..54)   -> 'N' / A-like
    south=np.mean(((P-126)%360)<72)                       # C2'-endo + C3'-exo (126..198)   -> 'S' / B-like
    return 100*north,100*south
for sysn in su.SYSTEMS:
    OUT[sysn]['pucker']={}
    for s in sorted(su.load(by[sysn][0])[0]):
        P=np.concatenate([su.puckers(su.load(f)[0],s) for f in by[sysn]])
        chem=su.load(by[sysn][0])[1][s]
        n,so=fam(P); q=np.percentile(P,[25,50,75])
        OUT[sysn]['pucker'][s]=dict(P=P.tolist(),north=n,south=so,median=float(q[1]))
        print(f"{su.LABEL[sysn]:36s} {s} ({chem:6s})  P median {q[1]:6.1f}  IQR {q[0]:6.1f}-{q[2]:6.1f}   N(A-like) {n:5.1f}%   S(B-like) {so:5.1f}%")

# ---------------- duplex helical geometry ----------------
print("\n"+"="*100); print("D) DUPLEX HELICAL GEOMETRY  (mean over 15 models x 24 steps)"); print("="*100)
from helixutil import bp_frames, helical
def xdisp_and_grooves(D):
    """x-displacement = distance of bp origin from local helix axis; minor-groove width =
    min P(i, CAP) .. P(j, SXT) across the groove minus 5.8 A (El Hassan & Calladine convention)."""
    tw,hr,bd,pts,dirs=helical(D); d=dirs.mean(0); d/=np.linalg.norm(d); c=pts.mean(0)
    fr=bp_frames(D)
    xd=[np.linalg.norm((o-c)-np.dot(o-c,d)*d) for o,_ in fr]
    Pc={i:D['CAP'][i]['atoms']['P'] for i in D['CAP'] if 'P' in D['CAP'][i]['atoms']}
    Ps={j:D['SXT'][j]['atoms']['P'] for j in D['SXT'] if 'P' in D['SXT'][j]['atoms']}
    # minor groove: P(i) on CAP vs P(j) on SXT with j = 26-i+3 (El Hassan: i+3 offset) ; major: j=26-i-4
    minor=[np.linalg.norm(Pc[i]-Ps[26-i+3]) for i in Pc if 26-i+3 in Ps]
    major=[np.linalg.norm(Pc[i]-Ps[26-i-4]) for i in Pc if 26-i-4 in Ps]
    # hollow-core radius: min distance of any base ring atom from the axis
    B=np.array([D[s][i]['atoms'][a] for s in D for i in D[s] for a in su.RING[su.CANON[D[s][i]['comp']]] if a in D[s][i]['atoms']])
    w=B-c; core=np.linalg.norm(w-np.outer(w@d,d),axis=1).min()
    return np.mean(xd[3:-3]),np.mean(minor)-5.8,np.mean(major)-5.8,core
print(f"{'duplex':36s}{'twist':>8s}{'bp/turn':>9s}{'rise':>7s}{'bend':>7s}{'x-disp':>8s}{'minor gr':>10s}{'major gr':>10s}{'core r':>8s}")
for sysn in su.SYSTEMS[3:]:
    T=[];H=[];Bd=[];X=[];Mi=[];Ma=[];C=[]
    for f in by[sysn]:
        D,_=su.load(f); tw,hr,bd,_,_=helical(D); T.append(tw);H.append(hr);Bd.append(bd)
        x,mi,ma,c=xdisp_and_grooves(D); X.append(x);Mi.append(mi);Ma.append(ma);C.append(c)
    T=np.array(T);H=np.array(H)
    OUT[sysn]['helix']=dict(twist=float(T.mean()),rise=float(H.mean()),bend=float(np.mean(Bd)),xdisp=float(np.mean(X)),
                            minor=float(np.mean(Mi)),major=float(np.mean(Ma)),core=float(np.mean(C)),
                            twist_sd=float(T.mean(1).std()),rise_sd=float(H.mean(1).std()),
                            rise_step=H.mean(0).tolist(),twist_step=T.mean(0).tolist())
    print(f"{su.LABEL[sysn]:36s}{T.mean():8.1f}{360/T.mean():9.1f}{H.mean():7.2f}{np.mean(Bd):7.1f}{np.mean(X):8.2f}{np.mean(Mi):10.1f}{np.mean(Ma):10.1f}{np.mean(C):8.2f}")
print(f"{'canonical B-DNA (fibre)':36s}{36.0:8.1f}{10.0:9.1f}{3.38:7.2f}{'':7s}{0.0:8.2f}{5.7:10.1f}{11.7:10.1f}")
print(f"{'canonical A-RNA / A-DNA (fibre)':36s}{32.7:8.1f}{11.0:9.1f}{2.81:7.2f}{'':7s}{4.5:8.2f}{11.0:10.1f}{2.7:10.1f}")

# ---------------- 2'-OMe chemistry audit ----------------
print("\n"+"="*100); print("E) 2'-OMe CHEMISTRY AUDIT (all modified residues, 15 models)"); print("="*100)
METHYL={'CM2',"CM'"}; FR=["C1'","C2'","C3'","C4'","O4'","C5'"]
for sysn in ('ss_capture_mon','duplex_capture_mon_sxta4'):
    n=0;no2=0;nme=0;b1=[];b2=[];inv=0
    for f in by[sysn]:
        D,chem=su.load(f); R=D['CAP']
        def frame(i):
            a=R[i]['atoms']; bn='N9' if 'N9' in a else 'N1'; return np.array([a[x] for x in FR]+[a[bn]]),a["O2'"]
        Pref,O2ref=frame(2)
        for i in R:
            a=R[i]['atoms']; n+=1
            if "O2'" in a: no2+=1
            m=[k for k in a if k in METHYL]
            if m: nme+=1; b1.append(np.linalg.norm(a["C2'"]-a["O2'"])); b2.append(np.linalg.norm(a["O2'"]-a[m[0]]))
            P,O2=frame(i); Rm,t,_=kabsch(P,Pref)
            if np.linalg.norm(O2@Rm.T+t-O2ref)>1.5: inv+=1
    OUT[sysn]['chem']=dict(n=n,o2=no2,me=nme,inverted=inv,c2o2=float(np.mean(b1)),o2me=float(np.mean(b2)))
    print(f"{su.LABEL[sysn]:36s} residues {n}  2'-O {no2}/{n}  2'-OCH3 {nme}/{n}  C2'-O2' {np.mean(b1):.3f}+/-{np.std(b1):.3f}  O2'-CH3 {np.mean(b2):.3f}+/-{np.std(b2):.3f}  inverted C2' {inv}")

# ---------------- single-strand compactness ----------------
print("\n"+"="*100); print("F) SINGLE STRANDS  radius of gyration (P atoms), 5'-3' end-to-end distance, stacked fraction"); print("="*100)
for sysn in su.SYSTEMS[:3]:
    rg=[];ee=[];st=[]
    for f in by[sysn]:
        D,_=su.load(f); s=next(iter(D)); R=D[s]
        P=np.array([R[i]['atoms']['P'] for i in sorted(R) if 'P' in R[i]['atoms']]); rg.append(np.sqrt(((P-P.mean(0))**2).sum(1).mean()))
        ks=sorted(R); ee.append(np.linalg.norm(R[ks[0]]['atoms']["C1'"]-R[ks[-1]]['atoms']["C1'"]))
        # stacked if consecutive base centroids within 4.5 A along the normal and <2.5 A lateral offset... use simple centroid distance < 5 A
        cs=[su.base_frame(R[i]['atoms'],su.CANON[R[i]['comp']])[0] for i in ks]
        st.append(np.mean([np.linalg.norm(cs[k+1]-cs[k])<5.0 for k in range(len(cs)-1)]))
    OUT[sysn]['rg']=float(np.mean(rg)); OUT[sysn]['ee']=float(np.mean(ee)); OUT[sysn]['stacked']=float(np.mean(st))
    print(f"{su.LABEL[sysn]:36s} Rg {np.mean(rg):5.1f}+/-{np.std(rg):4.1f} A   end-to-end {np.mean(ee):5.1f}+/-{np.std(ee):4.1f} A   stacked steps {100*np.mean(st):4.0f}%")
# reference: a fully extended / stacked 25-mer would have end-to-end ~ 24*3.4 = 82 A (B) or 24*2.8 = 67 A (A)

json.dump(OUT,open('_results.json','w'),indent=1,default=float)
print("\nwrote _results.json")
