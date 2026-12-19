# Checkpoint 4 stage 1: per-set CSFS (D&S 2020 definition, Vindija-conditioned, weight 1 hom-derived / 0.5 het),
# projected to 100 chromosomes, high-frequency excess with block-bootstrap CIs, and site counts per bin (power).
# Same statistic definitions as ../reproduce/csfs.py (checkpoint 2). UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, glob, os, pickle
from scipy.special import gammaln
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C="/workspace/ghost-dna/checkpoint4/"; SC=C+"scratch/"
sets=json.load(open(C+"sets_hg19.json")); raw=pickle.load(open(SC+"sets_raw.pkl","rb"))
sets["S2_TRACE_shared_2pct"]=raw["TRACE_shared_2pct"]   # subset of S (sensitivity)
sizes=json.load(open(C+"pop_sizes.json")); POPS=list(sizes)
def ivdict(m):
    d={}
    for c,s,e in m: d.setdefault(c[3:] if c.startswith("chr") else c,[]).append((s,e))
    return {c:(np.array([a for a,b in sorted(v)]),np.array([b for a,b in sorted(v)])) for c,v in d.items()}
IV={k:ivdict(v) for k,v in sets.items()}
def inset(ch,pos0,iv):
    if ch not in iv: return np.zeros(len(pos0),bool)
    s,e=iv[ch]; i=np.searchsorted(s,pos0,side="right")-1
    ok=i>=0; r=np.zeros(len(pos0),bool); r[ok]=pos0[ok]<e[i[ok]]; return r
def hyper(n,m):
    k=np.arange(n+1)[:,None]; j=np.arange(m+1)[None,:]
    with np.errstate(invalid="ignore",over="ignore"):
        lp=gammaln(k+1)-gammaln(j+1)-gammaln(k-j+1)+gammaln(n-k+1)-gammaln(m-j+1)-gammaln(n-k-m+j+1)-(gammaln(n+1)-gammaln(m+1)-gammaln(n-m+1))
    P=np.exp(lp); P[(j>k)|(m-j>n-k)]=0; return np.nan_to_num(P)
P100={p:hyper(2*sizes[p],100) for p in POPS}
NAMES=["S_TRACE_shared","S2_TRACE_shared_2pct","W_DS_westafr_ge10pct","T_TRACE_YRIonly_2pct","R_random_rest"]
blocks={k:{p:[] for p in POPS} for k in NAMES}; blocks_u={k:[] for k in NAMES}; nsite={k:0 for k in NAMES}; bpcov={k:0 for k in NAMES}
files=sorted(glob.glob(SC+"reg/*.npz")); nfiles=0
for f in files:
    d=np.load(f)
    if len(d["pos"])==0: continue
    nfiles+=1; ch=os.path.basename(f).split("_")[0]; pos0=d["pos"]-1; A=d["arch"]
    w=np.where(A==2,1.0,np.where(A==1,0.5,0.0))
    for k in NAMES:
        m=inset(ch,pos0,IV[k])
        if not m.any(): continue
        nsite[k]+=int(m.sum())
        for p in POPS:
            n=2*sizes[p]; kk=d["dc_"+p]; ok=m&(kk>0)&(kk<n)
            blocks[k][p].append(np.bincount(kk[ok],weights=w[ok],minlength=n+1)[:n+1])
        n=2*sizes["YRI"]; kk=d["dc_YRI"]; ok=m&(kk>0)&(kk<n)&(w>0)
        blocks_u[k].append(np.bincount(kk[ok],minlength=n+1)[:n+1])   # unweighted count of Vindija-derived sites (power)
def stats(c):
    n=len(c)-1; x=np.arange(n+1)/n; c=c.copy(); c[0]=c[n]=0
    mid=(x>=0.2)&(x<=0.8); hi=(x>0.8)&(x<1); lo=(x>0)&(x<0.2)
    return c[hi].mean()/c[mid].mean(), c[lo].mean()/c[mid].mean(), c[mid].mean()
rng=np.random.default_rng(20261216); NB=1000
out={"files_with_snps":nfiles,"bootstrap_reps":NB,"sets":{}}
boot_hi={}; proj={}
for k in NAMES:
    o={"segments":len(sets[k]),"bp":int(sum(e-s for c,s,e in sets[k])),"vindija_called_sites":nsite[k],"blocks":len(blocks[k]["YRI"]),"pops":{}}
    for p in POPS:
        X=np.array(blocks[k][p]); 
        if len(X)==0: continue
        P=P100[p]; tot=X.sum(0)@P; h,l,mm=stats(tot)
        idx=rng.integers(0,len(X),(NB,len(X)))
        bs=np.array([stats(X[i].sum(0)@P) for i in idx])
        o["pops"][p]={"hi_over_mid":round(h,3),"hi_CI95":[round(float(np.percentile(bs[:,0],2.5)),3),round(float(np.percentile(bs[:,0],97.5)),3)],"hi_SE":round(float(bs[:,0].std()),3),
                      "lo_over_mid":round(l,3),"lo_CI95":[round(float(np.percentile(bs[:,1],2.5)),3),round(float(np.percentile(bs[:,1],97.5)),3)],
                      "mid_mean_weighted_count_per_bin":round(mm,1)}
        if p=="YRI":
            boot_hi[k]=bs[:,0]; proj[k]=(tot, np.array([X[i].sum(0)@P for i in idx[:200]]))
    U=np.array(blocks_u[k]).sum(0)@P100["YRI"]; x=np.arange(101)/100
    o["power_YRI_proj100_unweighted_sites"]={"mid_20_80_mean_per_bin":round(float(U[(x>=0.2)&(x<=0.8)].mean()),1),"hi_gt80_mean_per_bin":round(float(U[(x>0.8)&(x<1)].mean()),1),
        "lo_lt20_mean_per_bin":round(float(U[(x>0)&(x<0.2)].mean()),1),"total_sites_k1_99":round(float(U[1:100].sum()),0),
        "sites_per_Mb":round(float(U[1:100].sum())/(o["bp"]/1e6),1)}
    out["sets"][k]=o
diff={}
for k in NAMES[:-1]:
    dd=boot_hi[k]-boot_hi["R_random_rest"]
    pt=out["sets"][k]["pops"]["YRI"]["hi_over_mid"]-out["sets"]["R_random_rest"]["pops"]["YRI"]["hi_over_mid"]
    diff[k+"_minus_R"]={"diff":round(pt,3),"CI95":[round(float(np.percentile(dd,2.5)),3),round(float(np.percentile(dd,97.5)),3)],"frac_boot_le0":round(float((dd<=0).mean()),3)}
dd=boot_hi["W_DS_westafr_ge10pct"]-boot_hi["S_TRACE_shared"]
diff["W_minus_S"]={"diff":round(out["sets"]["W_DS_westafr_ge10pct"]["pops"]["YRI"]["hi_over_mid"]-out["sets"]["S_TRACE_shared"]["pops"]["YRI"]["hi_over_mid"],3),"CI95":[round(float(np.percentile(dd,2.5)),3),round(float(np.percentile(dd,97.5)),3)]}
out["YRI_hi_excess_differences"]=diff
json.dump(out,open(C+"stage1_summary.json","w"),indent=1)
# per-bin table
import csv
with open(C+"stage1_csfs_YRI_proj100.csv","w",newline="") as fh:
    wr=csv.writer(fh); wr.writerow(["k"]+[f"{k}_{t}" for k in NAMES for t in ("count","prop","boot_lo","boot_hi")])
    for j in range(1,100):
        row=[j]
        for k in NAMES:
            t,b=proj[k]; s=t[1:100].sum(); pb=b[:,j]/b[:,1:100].sum(1)
            row+= [round(t[j],2),round(t[j]/s,6),round(float(np.percentile(pb,2.5)),6),round(float(np.percentile(pb,97.5)),6)]
        wr.writerow(row)
# plot
fig,ax=plt.subplots(1,2,figsize=(14,5.2),gridspec_kw={"width_ratios":[2.2,1]})
cols={"S_TRACE_shared":"goldenrod","S2_TRACE_shared_2pct":"orange","W_DS_westafr_ge10pct":"teal","T_TRACE_YRIonly_2pct":"slateblue","R_random_rest":"k"}
lab={"S_TRACE_shared":"TRACE shared by all 6 pops (24.8 Mb)","S2_TRACE_shared_2pct":"TRACE shared, >=2% in all (5.3 Mb)","W_DS_westafr_ge10pct":"D&S West-African archaic windows >=10%, minus shared (44.4 Mb)","T_TRACE_YRIonly_2pct":"TRACE Yoruba-only ghost >=2% (55.1 Mb)","R_random_rest":"Random rest of genome (47.8 Mb)"}
xk=np.arange(1,100)
for k in NAMES:
    if k=="S2_TRACE_shared_2pct": continue
    t,b=proj[k]; x=np.arange(101)/100; mid=(x>=0.2)&(x<=0.8)
    y=t[1:100]/t[mid].mean(); yb=b[:,1:100]/b[:,mid].mean(1)[:,None]
    ax[0].plot(xk,y,color=cols[k],lw=1.3,label=lab[k]); ax[0].fill_between(xk,np.percentile(yb,2.5,0),np.percentile(yb,97.5,0),color=cols[k],alpha=.15)
ax[0].axhline(1,color="gray",ls=":"); ax[0].set_ylim(0,6); ax[0].set_xlabel("derived allele count in Yoruba (projected to 100 chromosomes)")
ax[0].set_ylabel("count / mean of 20-80% bins (1 = flat)"); ax[0].legend(fontsize=7.5); ax[0].set_title("Vindija-conditioned CSFS by segment set (95% block-bootstrap bands)",fontsize=10)
ks=NAMES; v=[out["sets"][k]["pops"]["YRI"]["hi_over_mid"] for k in ks]; ci=np.array([out["sets"][k]["pops"]["YRI"]["hi_CI95"] for k in ks])
ax[1].bar(range(len(ks)),v,color=[cols[k] for k in ks],yerr=[np.array(v)-ci[:,0],ci[:,1]-np.array(v)],capsize=4)
ax[1].axhline(1.48,color="r",ls="--",lw=1,label="checkpoint 2 genome sample 1.48"); ax[1].axhline(1,color="gray",ls=":")
ax[1].set_xticks(range(len(ks))); ax[1].set_xticklabels(["shared","shared\n>=2%","D&S W.Afr","TRACE\nYRI-only","rest"],fontsize=8)
ax[1].set_ylabel("high-frequency excess (>80% / 20-80%)"); ax[1].legend(fontsize=7.5); ax[1].set_title("Yoruba high-frequency excess, 95% CI",fontsize=10)
fig.suptitle("Checkpoint 4 stage 1 (UNTESTED HYPOTHESIS): does the ghost-like CSFS excess sit in TRACE's all-human ghost tracts or in West-African-only tracts?",fontsize=10)
fig.tight_layout(); fig.savefig(C+"stage1_csfs_by_set.png",dpi=130)
print(json.dumps(out,indent=1))
