# Steps 3-4: D&S (ArchIE) vs TRACE agreement and subtraction. UNTESTED-HYPOTHESIS PROXY ANALYSIS.
import pandas as pd, numpy as np, json
from scipy import stats
D="/workspace/ghost-dna/"; O=D+"subtract/"
rng=np.random.default_rng(20261216)
NSHIFT=1000
w=pd.read_csv(O+"ds_windows_hg19_hg38.tsv.gz",sep="\t")
w["keep"]=w.lift_status.str.startswith("ok")&(w.c38==w.c)
lift=w.lift_status.value_counts().to_dict(); lift["ok_but_other_chrom"]=int((w.lift_status.str.startswith("ok")&(w.c38!=w.c)).sum())
w=w[w.keep].copy(); w["s38"]=w.s38.astype(int); w["e38"]=w.e38.astype(int); w["L"]=w.e38-w.s38
w=w.sort_values(["c","s"]).reset_index(drop=True)
chroms=["chr%d"%i for i in range(1,23)]
sizes=dict(l.split()[:2] for l in open(D+"overlap/meta/trace_zenodo__data__metadata__hg38.chrom.sizes"))
B=1000; nb={c:int(sizes[c])//B+1 for c in chroms}
# TRACE YRI ghost counts per 1 kb bin (same code/definitions as overlap/trace_sets.py)
t=pd.read_csv(D+"overlap/trace_filtered/trace_t15000_wafr.tsv.gz",sep="\t")
NY=t.ID.nunique()
g=t[t.assign_label=="Ghost"]
cnt={c:np.zeros(nb[c]+1,dtype=np.int64) for c in chroms}
for c,gg in g.groupby("chromosome"):
    if c in cnt:
        np.add.at(cnt[c],gg.start.values//B,1); np.add.at(cnt[c],gg.end.values//B,-1)
for c in chroms: cnt[c]=np.cumsum(cnt[c])[:nb[c]]
ex=pd.read_csv(D+"overlap/meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed",sep="\t",header=None,comment="#")
call={c:np.ones(nb[c],dtype=bool) for c in chroms}
for c,s,e in ex.iloc[:,:3].itertuples(index=False):
    if c in call: call[c][int(s)//B:int(np.ceil(int(e)/B))]=False
def cs(a): return np.concatenate([[0],np.cumsum(a)])
ccall={c:cs(call[c].astype(np.int64)) for c in chroms}
cfreq={c:cs(np.where(call[c],cnt[c],0)) for c in chroms}
def winsum(cum,c,s,e):
    a=s//B; b=-(-e//B); return cum[c][min(b,len(cum[c])-1)]-cum[c][min(a,len(cum[c])-1)]
tr=[];cf=[]
for c,s,e in w[["c","s38","e38"]].itertuples(index=False):
    nc=winsum(ccall,c,s,e); nbins=-(-e//B)-s//B
    cf.append(nc/nbins); tr.append(winsum(cfreq,c,s,e)/nc/NY if nc>0 else np.nan)
w["trace_YRI"]=tr; w["callable_frac"]=cf
w.loc[w.callable_frac<0.5,"trace_YRI"]=np.nan
# set overlap fractions
def load_mask(fn):
    b=pd.read_csv(fn,sep="\t",header=None,names=["c","s","e"])
    m={c:np.zeros(nb[c],dtype=np.int64) for c in chroms}
    for c,s,e in b.itertuples(index=False): m[c][s//B:e//B]=1
    return {c:cs(m[c]) for c in chroms}, int((b.e-b.s).sum())
sets={}
for st in ["shared_all6","yri_only_absent_outside_YRI_LWK","yri_only_absent_outside_YRI"]:
    for th in ["any1hap","2pct","5pct","10pct"]:
        cm,bp=load_mask(D+"overlap/results/bed_%s_%s.bed.gz"%(st,th))
        w["ov_%s_%s"%(st,th)]=[winsum(cm,c,s,e)*B/(-(-e//B)*B-(s//B)*B) for c,s,e in w[["c","s38","e38"]].itertuples(index=False)]
        sets[(st,th)]=bp
# shift machinery: circular shift within chromosome over the analysed-window order
def make_shifts(idx_by_chrom,n):
    perms=[]
    for _ in range(NSHIFT):
        p=np.empty(n,dtype=np.int64)
        for ix in idx_by_chrom:
            k=rng.integers(1,len(ix)) if len(ix)>1 else 0
            p[ix]=np.roll(ix,k)
        perms.append(p)
    return perms
def topmask(v,q):
    k=int(np.ceil(q*len(v))); o=np.lexsort((rng.random(len(v)),-v)); m=np.zeros(len(v),bool); m[o[:k]]=True; return m,k
res={"lift":lift,"trace_YRI_haplotypes":NY,"agreement":[],"subtraction":[],"remainder_dist":[]}
tracks=[("fs","recomputed strict P>=0.9999, mask>=0.7"),("f9","P>=0.9, mask>=0.7"),("fm","released freq map (note 1-window offset)")]
for pop in ["YRI","MSL"]:
    for tk,desc in tracks:
        col="%s_%s"%(tk,pop)
        d=w[w[col].notna()&w.trace_YRI.notna()].reset_index(drop=True)
        x=d[col].values; y=d.trace_YRI.values; n=len(d)
        idx=[np.where(d.c.values==c)[0] for c in chroms]; perms=make_shifts(idx,n)
        rx=stats.rankdata(x); ry=stats.rankdata(y)
        rho=np.corrcoef(rx,ry)[0,1]
        nul=np.array([np.corrcoef(rx[p],ry)[0,1] for p in perms])
        row={"pop":pop,"track":tk,"desc":desc,"n_windows":n,"spearman":round(rho,4),"null_mean":round(nul.mean(),4),"null_sd":round(nul.std(),4),
             "p_upper":(1+(nul>=rho).sum())/(NSHIFT+1),"p_lower":(1+(nul<=rho).sum())/(NSHIFT+1)}
        for q in [0.01,0.05]:
            mx,k=topmask(x,q); my,_=topmask(y,q)
            obs=int((mx&my).sum()); nn=np.array([(mx[p]&my).sum() for p in perms])
            row.update({"top%d_k"%int(q*100):k,"top%d_overlap"%int(q*100):obs,"top%d_null_mean"%int(q*100):round(nn.mean(),2),"top%d_null_95"%int(q*100):float(np.percentile(nn,95)),"top%d_p_upper"%int(q*100):(1+(nn>=obs).sum())/(NSHIFT+1),"top%d_n_nonzero_DS"%int(q*100):int((x>0).sum())})
        res["agreement"].append(row)
        # subtraction (all windows with D&S value; ov uses hg38 lifted window)
        d2=w[w[col].notna()].reset_index(drop=True)
        f=d2[col].values; L=d2.L.values; sig=f*L
        idx2=[np.where(d2.c.values==c)[0] for c in chroms]; perms2=make_shifts(idx2,len(d2))
        for (st,th),bp in sets.items():
            ov=d2["ov_%s_%s"%(st,th)].values
            frac=(sig*ov).sum()/sig.sum(); gfrac=(L*ov).sum()/L.sum()
            nl=np.array([((f[p]*L)*ov).sum()/sig.sum() for p in perms2])
            hf={}
            for h in [0.2,0.5]:
                m=f>=h; hf["n_ge%d"%int(h*100)]=int(m.sum()); hf["n_ge%d_touch_set"%int(h*100)]=int((m&(ov>0)).sum()); hf["n_ge%d_half_in_set"%int(h*100)]=int((m&(ov>=0.5)).sum())
            res["subtraction"].append({"pop":pop,"track":tk,"set":st,"threshold":th,"set_bp_hg38":bp,"windows_genome_frac_in_set":round(gfrac,5),
                "DS_signal_frac_in_set":round(frac,5),"DS_signal_remaining":round(1-frac,5),"shift_null_mean":round(nl.mean(),5),"shift_null_95":round(float(np.percentile(nl,95)),5),
                "enrichment_obs_over_null":round(frac/nl.mean(),3) if nl.mean()>0 else None,
                "p_enriched":(1+(nl>=frac).sum())/(NSHIFT+1),"p_depleted":(1+(nl<=frac).sum())/(NSHIFT+1),**hf})
            if st=="shared_all6":
                keep=ov==0
                ks=stats.ks_2samp(f,f[keep])
                def q(v): return {"mean":round(float(v.mean()),5),"frac_nonzero":round(float((v>0).mean()),4),"p99":float(np.percentile(v,99)),"max":float(v.max()),"frac_ge20":round(float((v>=0.2).mean()),5)}
                res["remainder_dist"].append({"pop":pop,"track":tk,"threshold":th,"n_all":len(f),"n_remaining_windows(ov=0)":int(keep.sum()),"all":q(f),"remaining":q(f[keep]),"ks_D":round(ks.statistic,5),"ks_p":float(ks.pvalue)})
w.to_csv(O+"windows_with_trace.tsv.gz",sep="\t",index=False)
pd.DataFrame(res["agreement"]).to_csv(O+"agreement.csv",index=False)
pd.DataFrame(res["subtraction"]).to_csv(O+"subtraction.csv",index=False)
json.dump(res,open(O+"results.json","w"),indent=1,default=float)
print("lift",lift); print("kept windows",len(w))
pd.set_option("display.width",250); pd.set_option("display.max_columns",40)
print(pd.DataFrame(res["agreement"]).drop(columns=["desc"]).to_string())
s=pd.DataFrame(res["subtraction"])
print(s[s.track=="fs"][["pop","set","threshold","windows_genome_frac_in_set","DS_signal_frac_in_set","DS_signal_remaining","shift_null_mean","enrichment_obs_over_null","p_enriched","p_depleted","n_ge20","n_ge20_touch_set","n_ge50","n_ge50_touch_set"]].to_string())
print(s[(s.track!="fs")&(s.set=="shared_all6")][["pop","track","threshold","DS_signal_frac_in_set","shift_null_mean","enrichment_obs_over_null","p_enriched","p_depleted"]].to_string())
for r in res["remainder_dist"]:
    if r["track"]=="fs": print(r)
