import numpy as np, glob, os, json, collections, re
import duplexutil as du
from cifutil import residues, pseudorotation
from kabsch import kabsch

SC=['DNA-DNA','XNA-DNA','DNA-XNA','XNA-XNA']
files=sorted(glob.glob('../structures/*.cif'))
bysc=collections.defaultdict(list)
for f in files: bysc[du.scenario(f)].append(f)

# ---------- confidence ----------
def conf(f):
    b=os.path.basename(f)
    sc,seed,mdl=re.match(r'(.+?)_seed(\d+)_model(\d)\.cif',b).groups()
    key={'DNA-DNA':'dna_on2_dna','XNA-DNA':'xna_on2_dna','DNA-XNA':'dna_on2_xna','XNA-XNA':'xna_on2_xna'}[sc]
    sfx='' if seed=='1' else '_'+seed
    p=f'../unz/fold_duplex_on1_{key}{sfx}/fold_duplex_on1_{key}{sfx}_summary_confidences_{mdl}.json'
    return json.load(open(p)), f'../unz/fold_duplex_on1_{key}{sfx}/fold_duplex_on1_{key}{sfx}_full_data_{mdl}.json'

def d0(n): return max(1.24*(n-15)**(1/3)-1.8,0.5)
def ptm_res(fd):
    j=json.load(open(fd)); pae=np.array(j['pae']); tri=np.array(j['token_res_ids'])
    tci=np.array(j['token_chain_ids'])
    reps=[np.where((tri==r)&(tci==c))[0][0] for c in sorted(set(tci)) for r in sorted(set(tri[tci==c]))]
    sub=pae[np.ix_(reps,reps)]; D=d0(len(reps))
    return float((1.0/(1.0+(sub/D)**2)).mean(1).max()), len(reps), pae.shape[0]

print("="*104); print("A) CONFIDENCE  (5 seeds x 5 models = 25 structures per scenario)"); print("="*104)
print(f"{'scenario':26s}{'mean pLDDT':>12s}{'min':>7s}{'pTM':>8s}{'ipTM':>8s}{'tokens':>9s}{'pTM @residue':>14s}")
CONF={}
for sc in SC:
    pl=[];pt=[];ip=[];pr=[];nt=[]
    for f in bysc[sc]:
        c,fd=conf(f)
        res=residues(f)
        pl.append(np.mean([res[i]['plddt'] for i in res]))
        pt.append(c['ptm']); ip.append(c.get('iptm'))
        r,nres,ntok=ptm_res(fd); pr.append(r); nt.append(ntok)
    CONF[sc]=dict(plddt=np.array(pl),ptm=np.array(pt),iptm=np.array(ip),ptm_res=np.array(pr))
    print(f"{du.label(sc):26s}{np.mean(pl):12.1f}{np.min(pl):7.1f}{np.mean(pt):8.2f}"
          f"{np.mean(ip):8.2f}{int(np.mean(nt)):9d}{np.mean(pr):14.2f}")
print("  NOTE: pTM/ipTM as reported are NOT comparable across rows -- modified residues are tokenised")
print("  per ATOM, so the 2'-OMe jobs have far more tokens and a much larger d0. Last column fixes it.")

# ---------- duplex formation ----------
print("\n"+"="*104); print("B) DID IT FORM THE DUPLEX?  (12 expected Watson-Crick pairs, ON1 i : ON2 13-i)"); print("="*104)
POL={'A':["N1","N3","N6","N7"],'G':["N1","N2","N3","N7","O6"],'C':["N3","N4","O2"],
     'T':["N3","O2","O4"],'U':["N3","O2","O4"]}
WC={('G','C'):[("N1","N3"),("N2","O2"),("O6","N4")],('A','T'):[("N1","N3"),("N6","O4")],
    ('A','U'):[("N1","N3"),("N6","O4")]}
def npairs(D):
    n=0; per=[]
    for i,j in du.PAIRS:
        A=D['ON1'][i]; B=D['ON2'][j]
        bA=du.CANON[A['comp']]; bB=du.CANON[B['comp']]
        key=(bA,bB) if (bA,bB) in WC else ((bB,bA) if (bB,bA) in WC else None)
        if key is None: per.append(0); continue
        got=0
        for x,y in WC[key]:
            p,q=(x,y) if (bA,bB)==key else (y,x)
            if p in A['atoms'] and q in B['atoms'] and np.linalg.norm(A['atoms'][p]-B['atoms'][q])<3.4: got+=1
        ok=got>=2; n+=ok; per.append(int(ok))
    return n,per
print(f"{'scenario':26s}{'mean WC pairs / 12':>20s}{'all 12 formed':>16s}   per-position formation rate (5'->3' of ON1)")
FORM={}
for sc in SC:
    cnt=[];pers=[]
    for f in bysc[sc]:
        D,_=du.load(f); n,per=npairs(D); cnt.append(n); pers.append(per)
    pers=np.array(pers); FORM[sc]=(np.array(cnt),pers)
    bar=''.join('#' if v>=0.95 else ('+' if v>=0.6 else '.') for v in pers.mean(0))
    print(f"{du.label(sc):26s}{np.mean(cnt):20.2f}{100*np.mean(np.array(cnt)==12):15.0f}%   {bar}")
print("   '#' >=95% of models   '+' 60-95%   '.' <60%")

# ---------- pucker, per strand ----------
print("\n"+"="*104); print("C) SUGAR PUCKER, RESOLVED BY STRAND  (median pseudorotation P, and % North)"); print("="*104)
print(f"{'scenario':26s}{'ON1 chem':>10s}{'ON1 P':>9s}{'ON1 %N':>9s}   {'ON2 chem':>10s}{'ON2 P':>9s}{'ON2 %N':>9s}")
PUCK={}
for sc in SC:
    acc={'ON1':[],'ON2':[]}; chem=None
    for f in bysc[sc]:
        D,chem=du.load(f)
        for s in ('ON1','ON2'): acc[s].append(du.puckers(D,s))
    PUCK[sc]={s:np.concatenate(acc[s]) for s in acc}
    row=f"{du.label(sc):26s}"
    for s in ('ON1','ON2'):
        P=PUCK[sc][s]
        med=np.degrees(np.angle(np.mean(np.exp(1j*np.radians(P)))))%360
        pn=100*np.mean((P<90)|(P>270))
        row+=f"{chem[s]:>10s}{med:9.1f}{pn:8.0f}%"+("   " if s=='ON1' else "")
    print(row)
print("   reference: A-form C3'-endo P~18 deg (North) | B-form C2'-endo P~162 deg (South)")

# ---------- helical parameters ----------
print("\n"+"="*104); print("D) HELICAL PARAMETERS  (11 base-pair steps per model, 25 models per scenario)"); print("="*104)
print(f"{'scenario':26s}{'twist':>10s}{'helical rise':>14s}{'step rise':>12s}{'bend':>9s}{'b/turn':>9s}")
HEL={}
for sc in SC:
    T=[];H=[];S=[];B=[]
    for f in bysc[sc]:
        D,_=du.load(f); tw,hr,sr,bd=du.helical(D)
        T.append(tw);H.append(hr);S.append(sr);B.append(bd)
    T,H,S,B=[np.concatenate(x) for x in (T,H,S,B)]
    HEL[sc]=dict(twist=T,hrise=H,srise=S,bend=B)
    print(f"{du.label(sc):26s}{T.mean():8.1f}°{H.mean():12.2f} Å{S.mean():10.2f} Å{B.mean():7.1f}°{360/T.mean():9.1f}")
print("   A-form: twist ~32°, helical rise ~2.6 Å | B-form: twist ~36°, helical rise ~3.4 Å")

np.save('_cache.npy',{'CONF':CONF,'FORM':FORM,'PUCK':PUCK,'HEL':HEL},allow_pickle=True)
