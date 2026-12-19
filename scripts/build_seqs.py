#!/usr/bin/env python3
"""GD-66: local-clock / recombination check + rooted family trees for 8 Denisovan-looking stretches. UNTESTED HYPOTHESIS WORK."""
import sys, csv, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin")
import analyze_denisovan_origin as AD
G="/workspace/ghost-dna/"; O=G+"catalog/denisovan_origin/"; SC=O+"scratch/step34/"; A=G+"catalog/ape_check/"
LOCI=["chr13_105866000","chr10_66426000","chr6_127044000","chr3_143410000","chr8_101694000","chr14_41646000","chr3_22870000","chr6_94378000"]
ids={k[16:]:k for k in AD.apc}
lab=json.load(open(SC+"sample_labels.json")); POP=np.array([l[2] for l in lab for _ in (0,1)]); REG=np.array([l[1] for l in lab for _ in (0,1)])
OCN=REG=="OCEANIA"
BASES=np.array([65,67,71,84])
PUR={65,71}

def build(st):
    nm=ids[st]
    w=dict(np.load(O+"windows/%s.npz"%nm)); z=dict(np.load(A+"epo/%s.npz"%nm))
    b,e=int(w["b38"]),int(w["e38"]); L=e-b+1; b0=int(w["b0"])
    assert int(z["b38"])==b
    S={}
    Hs=z["H"].astype(np.int16).copy(); S["ref"]=Hs
    anc=AD.anc_consensus(z).astype(np.int16); cg=np.where(z["C"]>0,z["C"],z["G"]).astype(np.int16)
    S["ape_anc"]=anc; S["chimp_gor"]=cg
    for k in "CBGO": S["ape_"+k]=z[k].astype(np.int16)
    # modern haplotypes
    Hall=np.unpackbits(w["H"],axis=1)[:,:len(POP)].astype(np.int8)
    pos=w["pos"]; idx=pos-b
    inr=(idx>=0)&(idx<L)
    ref=np.array([AD.CODE.get(str(x),0) for x in w["ref"]]); alt=np.array([AD.CODE.get(str(x),0) for x in w["alt"]])
    AL=np.where(Hall==1,alt[:,None],ref[:,None]).astype(np.int16)
    core=w_core=(w["pos"]>=b)&(w["pos"]<=e)
    c=dict(np.load(SC+"core_%s.npz"%nm))
    blk=c["blk_full"]; ordf=c["ord_full"]; afr=c["afr_h"]
    def cons(mask):
        s=Hs.copy(); f=(AL[:,mask]==alt[:,None]).mean(1)
        ii=idx[inr]; s[ii]=np.where(f[inr]>=0.5,alt[inr],ref[inr]); return s
    S["afr_deep"]=cons(blk); S["afr_ord"]=cons(ordf)
    S["afr_all"]=cons(afr)
    # papuan carriers by step3 rule on diagnostic sites
    d=c["diag"]; Hd=np.unpackbits(c["Hall"],axis=1)[:,:len(POP)][d]
    Ad=np.where(Hd==1,c["alt"][d][:,None],c["ref"][d][:,None])
    mbh=(Ad==c["blk_al"][d][:,None]).mean(0); moh=(Ad==c["ord_al"][d][:,None]).mean(0)
    car=(mbh>=0.7)&(mbh>moh)
    pc=car&OCN
    S["papuan_deep"]=cons(pc) if pc.sum()>=1 else None
    npap=int(pc.sum())
    # denisovan
    d1f,d2f,gqf=AD.den_arrays(w,int(w["e0"])-b0+1,b0); off=b-b0
    d1=d1f[off:off+L].astype(np.int16); d2=d2f[off:off+L].astype(np.int16)
    cb=S["afr_deep"]
    called=(d1>0)
    n1=int((called&(d1!=cb)&(cb>0)).sum()); n2=int((called&(d2!=cb)&(cb>0)).sum())
    dc=np.where(d1>0,d1,0); 
    if n2<n1: dc=np.where(d2>0,d2,0)
    dc=dc.astype(np.int16); dc[gqf[off:off+L]<0]=dc[gqf[off:off+L]<0]
    S["denisovan"]=dc; S["den_other"]=np.where(d2>0,d2,0).astype(np.int16) if n2>=n1 else np.where(d1>0,d1,0).astype(np.int16)
    den_het=int((called&(d1!=d2)).sum())
    # neanderthals vindija / altai
    nea=dict(np.load(SC+"nea_%s.npz"%nm))
    def arch_full(p19,gt,gq):
        p38=AD.map19to38(p19,w["blocks19"]); out=np.zeros(L,np.int16); qq=np.full(L,-1,np.float32)
        ok=(p38>=b)&(p38<=e); ii=p38[ok]-b
        g=gt[ok]; q=gq[ok]
        # take allele closer to afr deep if het, else first
        a1=g[:,0].astype(np.int16); a2=g[:,1].astype(np.int16)
        pick=a1.copy()
        het=(a1!=a2)&(a1>0)&(a2>0)
        # if one allele missing?
        pick[(a1==0)&(a2>0)]=a2[(a1==0)&(a2>0)]
        pick[het&(a2==cb[ii])]=a2[het&(a2==cb[ii])]
        pick[q<20]=0
        out[ii]=pick; qq[ii]=q
        return out
    S["vindija"]=arch_full(nea["vin_pos19"],nea["vin_gt"],nea["vin_gq"])
    S["altai_nea"]=arch_full(nea["altnea_pos19"],nea["altnea_gt"],nea["altnea_gq"])
    # read-based: chagyrskaya, ballito -- stored at modern variant sites in core
    p38v=c["pos"]
    for tag,key in (("chagyrskaya","chag"),("ballito","ballito")):
        cnt=c[key+"_cnt"].astype(float); dep=cnt.sum(1)
        s=Hs.copy().astype(np.int16)  # assume reference at non-variant sites
        mj=BASES[cnt.argmax(1)].astype(np.int16); frac=cnt.max(1)/np.maximum(dep,1)
        good=(dep>=4)&(frac>=0.7)
        ii=p38v-b; ok=(ii>=0)&(ii<L)
        s[ii[ok]]=np.where(good[ok],mj[ok],0)
        S[tag]=s; S[tag+"_depth"]=float(np.median(dep))
    return dict(nm=nm,S=S,L=L,b=b,e=e,den_het=den_het,npap=npap,nblk=int(blk.sum()),nord=int(ordf.sum()),c=c,w=w,z=z)

if __name__=="__main__":
    for st in LOCI:
        R=build(st); S=R["S"]
        print("==",st,"L",R["L"],"pap",R["npap"],"blk",R["nblk"],"den het",R["den_het"])
        names=[k for k in S if not k.endswith("depth") and S[k] is not None and not k.startswith("ape_C") ]
        base=(S["ref"]>0)&(S["ape_anc"]>0)
        for k in names:
            x=S[k]; m=base&(x>0)
            def dd(y):
                mm=m&(y>0); return round(10000*float((x[mm]!=y[mm]).sum())/max(mm.sum(),1),2), int(mm.sum())
            print("   %-12s called %.3f  vs deep %s  vs ord %s  vs ape %s"%(k,m.sum()/base.sum(),dd(S["afr_deep"]),dd(S["afr_ord"]),dd(S["ape_anc"])))
