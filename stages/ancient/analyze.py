# Hypothesis 2 (UNTESTED): do Ballito Bay A (and an Iron Age farmer) carry the African-specific derived alleles found in
# West-African archaic-candidate tracts at the same rate as frequency-matched alleles elsewhere in the genome?
import sys,json,glob,os
import numpy as np
A="/workspace/ghost-dna/ancient/"; SC=A+"scratch/"
sets=json.load(open("/workspace/ghost-dna/checkpoint4/sets_hg19.json"))
SETN={"S_TRACE_shared":"S","W_DS_westafr_ge10pct":"W","T_TRACE_YRIonly_2pct":"T","R_random_rest":"R"}
iv={}
for k,L in sets.items():
    for c,a,b in L: iv.setdefault(c.replace("chr",""),[]).append((a,b,SETN[k]))
for c in iv: iv[c].sort()
cols={k:[] for k in ("chr","pos","der","anc","AFR","EUR","EAS","SAS","AMR","n_baa001_dr","n_mfo001_dr")}
for fn in glob.glob(SC+"reg/*.npz"):
    try:
        d=np.load(fn); _=d["pos"]
    except Exception: print("bad npz",fn); continue
    if "n_baa001_dr" not in d.files or len(d["pos"])==0: continue
    c=os.path.basename(fn).split("_")[0]
    cols["chr"].append(np.full(len(d["pos"]),int(c)))
    for k in cols:
        if k!="chr": cols[k].append(d[k])
D={k:np.concatenate(v) for k,v in cols.items()}
n=len(D["pos"]); print("candidate transversion sites with 1000G AA:",n)
# set label per site
lab=np.array([""]*n,dtype="<U1")
for c in np.unique(D["chr"]):
    m=np.where(D["chr"]==c)[0]; L=iv[str(c)]; starts=np.array([a for a,b,s in L]); ends=np.array([b for a,b,s in L]); S=np.array([s for a,b,s in L])
    j=np.searchsorted(starts,D["pos"][m],side="right")-1
    ok=(j>=0)&(D["pos"][m]<ends[np.clip(j,0,None)])
    lab[m[ok]]=S[j[ok]]
nonafr=np.maximum(np.maximum(D["EUR"],D["EAS"]),D["SAS"])
CLASSES={"afr_specific":(D["AFR"]>=0.05)&(nonafr==0),        # primary: derived, >=5% in 1000G Africans, absent in EUR/EAS/SAS
         "afr_specific_ge20":(D["AFR"]>=0.20)&(nonafr==0),
         "all_common":(D["AFR"]>=0.05)&(D["AFR"]<=0.95)}
BINS=np.array([0.05,0.10,0.20,0.40,1.01])
block=D["chr"]*1000+D["pos"]//5_000_000
ub,binv=np.unique(block,return_inverse=True); NB=len(ub)
rng=np.random.default_rng(20261216)
B=2000; W=rng.multinomial(NB,np.ones(NB)/NB,size=B)  # block bootstrap weights, shared by all stats (paired)
res={"n_sites_total":int(n),"blocks":int(NB),"samples":{}}
SAMPLES={"n_baa001_dr":"Ballito Bay A (baa001-dr, ~2,000 yr, South Africa)","n_mfo001_dr":"Iron Age farmer Mfongosi (mfo001-dr, South Africa)"}
plotdata={}
for sk,sname in SAMPLES.items():
    X=D[sk]; idx=np.arange(n); nd=X[idx,D["der"]]; na=X[idx,D["anc"]]; cov=(nd+na)>0
    draw=np.where(cov,(rng.random(n)<nd/np.maximum(nd+na,1)).astype(float),np.nan)  # pseudo-haploid: one random read
    out={"mean_depth_at_sites":float((nd+na).mean()),"frac_covered":float(cov.mean())}
    for cl,cm in CLASSES.items():
        o={}
        base=cov&cm
        bi=np.clip(np.searchsorted(BINS,D["AFR"],side="right")-1,0,len(BINS)-2)
        # per-block sums for each set x freq bin: count, derived draws, sum AFR freq
        def agg(mask):
            cnt=np.zeros((NB,4)); der=np.zeros((NB,4)); fr=np.zeros((NB,4))
            np.add.at(cnt,(binv[mask],bi[mask]),1); np.add.at(der,(binv[mask],bi[mask]),draw[mask]); np.add.at(fr,(binv[mask],bi[mask]),D["AFR"][mask])
            return cnt,der,fr
        A_={s:agg(base&(lab==s)) for s in "SWTR"}
        def stats(w):
            r={}
            Rc=w@A_["R"][0]; Rd=w@A_["R"][1]; rateR=Rd/np.maximum(Rc,1e-9)
            for s in "SWTR":
                c=w@A_[s][0]; d=w@A_[s][1]; f=w@A_[s][2]
                O=d.sum(-1)/c.sum(-1); E=f.sum(-1)/c.sum(-1)
                expR=(c*rateR).sum(-1)/c.sum(-1)   # what frequency-matched rest-of-genome sites predict
                r[s]=(O,E,O/E,O/expR)
            return r
        point=stats(np.ones(NB)); boot=stats(W.astype(float))
        for s in "SWTR":
            ns=int(A_[s][0].sum())
            def ci(i): q=np.nanpercentile(boot[s][i],[2.5,97.5]); return [float(q[0]),float(q[1])]
            rr=boot[s][3]; p=float(2*min((rr>=1).mean(),(rr<=1).mean())) if s!="R" else None
            o[s]={"n_sites":ns,"carry_rate":float(point[s][0]),"carry_rate_CI":ci(0),"mean_AFR_freq":float(point[s][1]),
                  "obs_over_AFRfreq":float(point[s][2]),"obs_over_AFRfreq_CI":ci(2),
                  "ratio_vs_matched_rest":float(point[s][3]),"ratio_CI":ci(3),"p_vs_rest":p}
        out[cl]=o
        if cl=="afr_specific":
            bins={}
            for s in "SWTR":
                c,d_,f=A_[s]; bins[s]=(d_.sum(0)/np.maximum(c.sum(0),1)).tolist()
            plotdata[sk]={"bins":bins,"ratios":{s:(o[s]["ratio_vs_matched_rest"],o[s]["ratio_CI"]) for s in "SWT"},
                          "oe":{s:(o[s]["obs_over_AFRfreq"],o[s]["obs_over_AFRfreq_CI"]) for s in "SWTR"}}
    res["samples"][sname]=out
json.dump(res,open(A+"results.json","w"),indent=1); json.dump(plotdata,open(A+"plotdata.json","w"))
for sname,out in res["samples"].items():
    print("==",sname,"depth %.1f covered %.3f"%(out["mean_depth_at_sites"],out["frac_covered"]))
    for cl in CLASSES:
        print(" ",cl)
        for s,o in out[cl].items():
            print("    %s n=%6d carry=%.4f [%.4f-%.4f] meanAFR=%.3f O/E=%.3f [%.3f-%.3f] vsRest=%.3f [%.3f-%.3f] p=%s"%(s,o["n_sites"],o["carry_rate"],*o["carry_rate_CI"],o["mean_AFR_freq"],o["obs_over_AFRfreq"],*o["obs_over_AFRfreq_CI"],o["ratio_vs_matched_rest"],*o["ratio_CI"],o["p_vs_rest"]))
