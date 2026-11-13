"""Sequence-based thermodynamics for the capture-probe systems. NOT from the AF3 structures:
AF3 has no energy function. Two independent sources:

  (1) ViennaRNA 2.7  -- intramolecular folding of each single strand (MFE + partition function).
      DNA strands: Mathews 2004 DNA parameters.  2'-OMe strand: Turner 2004 RNA parameters as a
      proxy (2'-OMe duplexes are, if anything, MORE stable than RNA, so this is a floor).
      Salt 150 mM Na+, 25 C and 37 C.
  (2) Nearest-neighbour duplex stability, reusing ../../af3_duplex_jobs/analysis/thermo.py:
      DNA:DNA   SantaLucia 1998 + Owczarzy 2004 salt  [trusted]
      2'-OMe:DNA  Sugimoto 1995 RNA:DNA hybrid + per-residue 2'-OMe and T->U increments [estimate]

Then the competition: the target (sxtA4) and the probe both have to unfold before they can
hybridise, so  dG_eff = dG_duplex - dG_fold(target) - dG_fold(probe).
"""
import sys, math, json, numpy as np, RNA
sys.path.insert(0,'../../af3_duplex_jobs/analysis'); import thermo as T

CAP='ACGCCGTCGCACACGTAGGTGATGT'; mCAP=CAP.replace('T','U'); SXT='ACATCACCTACGTGTGCGACGGCGT'
NA=0.150; CT=1e-6
AF3={'ss_capture_on':'........(((((((..))))).))','ss_capture_mon':'.(((((.((....)).)))))....',
     'ss_sxta4':'(((([.[[.[)[))).]]].]]...'}
OUT={}

def fold(seq, dna, Tc):
    md=RNA.md(); md.temperature=Tc; md.salt=NA
    if dna: RNA.params_load_DNA_Mathews2004()
    else:   RNA.params_load_RNA_Turner2004()
    fc=RNA.fold_compound(seq, md)
    ss,mfe=fc.mfe(); fc.exp_params_rescale(mfe); _,ens=fc.pf()
    bpp=fc.bpp(); cen,_=fc.centroid()
    return ss,mfe,ens,cen,bpp

print("="*100); print("1) INTRAMOLECULAR FOLDING (ViennaRNA, 150 mM Na+)"); print("="*100)
for key,seq,dna,lab in (('ss_capture_on',CAP,True,'Capture ON  (DNA params)'),
                        ('ss_capture_mon',mCAP,False,"Capture mON (RNA params, proxy for 2'-OMe)"),
                        ('ss_sxta4',SXT,True,'sxtA4       (DNA params)')):
    OUT[key]={}
    print(f"\n{lab}\n   5'-{seq}-3'")
    for Tc in (25,37):
        ss,mfe,ens,cen,bpp=fold(seq,dna,Tc)
        # probability mass on the AF3 consensus pairs
        af=AF3[key]; st=[];pairs=[]
        for i,c in enumerate(af,1):
            if c in '([': st.append((c,i))
            elif c in ')]':
                for k in range(len(st)-1,-1,-1):
                    if (st[k][0]=='(' and c==')') or (st[k][0]=='[' and c==']'): pairs.append((st.pop(k)[1],i)); break
        paf=[bpp[i][j] for i,j in pairs]
        OUT[key][Tc]=dict(mfe_ss=ss,mfe=mfe,ens=ens,centroid=cen,af3_pair_probs=paf)
        print(f"   {Tc} C  MFE {mfe:6.2f} kcal/mol  {ss}   ensemble dG {ens:6.2f}")
        print(f"        centroid                    {cen}")
        if Tc==25: print(f"        AF3 consensus               {af}   P(AF3 pairs) = "+" ".join(f"{p:.2f}" for p in paf))

print("\n"+"="*100); print(f"2) DUPLEX STABILITY, nearest-neighbour, [Na+]={NA*1000:.0f} mM, C_T={CT*1e6:g} uM (solution-phase reference)"); print("="*100)
def duplex(key, band='best', Tc=25.0):
    idx={'low':0,'best':1,'high':2}[band]
    if key=='DNA':
        dH,dS=T.nn_sum(CAP,T.DNA_NN,T.DNA_INIT); d_tm=0.0
    else:
        dH,dS=T.nn_sum(mCAP,T.HYB_NN,T.HYB_INIT)
        d_tm=25*T.OME_DTM['vs_DNA'][idx]+CAP.count('T')*T.T2U_DTM[idx]
    tm1=T.tm_from(dH,dS,CT)+d_tm; dS1=T.dS_from_tm(dH,tm1,CT)
    if key=='DNA':
        tm=T.owczarzy_tm(tm1,sum(c in 'GC' for c in CAP)/25,25,NA); dSs=T.dS_from_tm(dH,tm,CT)
    else:
        dSs=T.salt_dS(dS1,25,NA); tm=T.tm_from(dH,dSs,CT)
    Tk=Tc+273.15
    return dict(dH=dH,dS=dSs,tm=tm-273.15,dG37=T.dG(dH,dSs,310.15),dG=T.dG(dH,dSs,Tk),Kd=math.exp(T.dG(dH,dSs,Tk)/(T.R*Tk)))
print(f"{'duplex':22s}{'dH':>8s}{'dS':>9s}{'dG25':>8s}{'dG37':>8s}{'Tm/C':>8s}{'Kd(25C)':>12s}  note")
for key,lab in (('DNA','Capture ON : sxtA4'),('OME','Capture mON : sxtA4')):
    r=duplex(key); lo=duplex(key,'low')['tm']; hi=duplex(key,'high')['tm']; OUT['duplex_'+key]=r
    note='SantaLucia98 [solid]' if key=='DNA' else f'hybrid estimate, Tm range {lo:.0f}-{hi:.0f} C'
    print(f"{lab:22s}{r['dH']:8.1f}{r['dS']:9.1f}{r['dG']:8.2f}{r['dG37']:8.2f}{r['tm']:8.1f}{T.fmt_Kd(r['Kd']):>12s}  {note}")

print("\n"+"="*100); print("3) COMPETITION: both strands must unfold first.  dG_eff = dG_duplex - dG_fold(target) - dG_fold(probe)"); print("="*100)
for Tc in (25,37):
    Tk=Tc+273.15
    gT=OUT['ss_sxta4'][Tc]['ens']; gON=OUT['ss_capture_on'][Tc]['ens']; gmON=OUT['ss_capture_mon'][Tc]['ens']
    for key,lab,gP in (('DNA','Capture ON : sxtA4',gON),('OME','Capture mON : sxtA4',gmON)):
        r=duplex(key,Tc=Tc); geff=r['dG']-min(gT,0)-min(gP,0)
        OUT.setdefault('competition',{})[f'{key}_{Tc}']=dict(dG_duplex=r['dG'],dG_target=gT,dG_probe=gP,dG_eff=geff,Kd=math.exp(r['dG']/(T.R*Tk)),Kd_eff=math.exp(geff/(T.R*Tk)))
        print(f"  {Tc} C  {lab:22s} dG_duplex {r['dG']:7.2f}  - target fold ({gT:6.2f})  - probe fold ({gP:6.2f})  =  dG_eff {geff:7.2f} kcal/mol"
              f"   Kd {T.fmt_Kd(math.exp(r['dG']/(T.R*Tk))):>9s} -> {T.fmt_Kd(math.exp(geff/(T.R*Tk))):>9s}  ({math.exp((geff-r['dG'])/(T.R*Tk)):.0f}x weaker)")
json.dump(OUT,open('_thermo.json','w'),indent=1,default=float)
print("\nwrote _thermo.json")
