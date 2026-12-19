#!/usr/bin/env python3
"""First-pass test (UNTESTED hypothesis): TRACE ghost segments vs testis-enriched genes (HPA v26.0, Ensembl 109 / GRCh38). Autosomes only."""
import pandas as pd, numpy as np, gzip, json, sys, time
O="/workspace/ghost-dna/overlap/"; T="/workspace/ghost-dna/testis/"
K=int(sys.argv[1]) if len(sys.argv)>1 else 1000
NPERM=10000
B=1000
rng=np.random.default_rng(20261216)
chroms=["chr%d"%i for i in range(1,23)]
sizes=pd.read_csv(O+"meta/trace_zenodo__data__metadata__hg38.chrom.sizes",sep="\t",header=None,names=["c","n"]); size=dict(zip(sizes.c,sizes.n))
nb={c:size[c]//B+1 for c in chroms}
# ---- callable mask (same as overlap/trace_sets.py)
ex=pd.read_csv(O+"meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed",sep="\t",header=None,comment="#")
call={c:np.ones(nb[c],dtype=bool) for c in chroms}
for c,s,e in ex.iloc[:,:3].itertuples(index=False):
    if c in call: call[c][int(s)//B:int(np.ceil(int(e)/B))]=False
callcs={c:np.concatenate([[0],np.cumsum(call[c].astype(np.int64))]) for c in chroms}
# ---- genes (HPA v26.0)
d=pd.read_csv(T+"scratch/proteinatlas.tsv",sep="\t",low_memory=False)
d=d[d.Chromosome.isin([str(i) for i in range(1,23)])].copy()
d["chrom"]="chr"+d.Chromosome
p=d.Position.str.split("-",expand=True).astype(int); d["start"]=p[0]; d["end"]=p[1]
d["testis"]=(d["RNA tissue specificity"]=="Tissue enriched")&d["RNA tissue specific nTPM"].str.startswith("testis:",na=False)
d=d[["Gene","Ensembl","chrom","start","end","testis"]].reset_index(drop=True)
d["len"]=d.end-d.start+1
# eligibility + window callable fraction
def win(row_s,row_e,c,fl):
    s=np.maximum(0,(row_s-1-fl)//B); e=np.minimum(nb[c],-(-(row_e+fl)//B)); e=np.maximum(e,s+1); return s,e
for fl in (0,50000): d["ws%d"%fl]=0; d["we%d"%fl]=0
d["callfrac50"]=0.0
for c in chroms:
    m=(d.chrom==c).values
    for fl in (0,50000):
        s,e=win(d.start.values[m],d.end.values[m],c,fl); d.loc[m,"ws%d"%fl]=s; d.loc[m,"we%d"%fl]=e
        if fl==50000: d.loc[m,"callfrac50"]=(callcs[c][e]-callcs[c][s])/(e-s)
n0=len(d); d=d[d.callfrac50>=0.5].reset_index(drop=True)
print("autosomal HPA protein-coding genes",n0,"eligible (>=50% callable in +-50kb window)",len(d),"testis-enriched",int(d.testis.sum()))
# local gene density: protein-coding genes (all HPA autosomal, pre-filter) with midpoint within +-500kb
d["mid"]=(d.start+d.end)//2
dens=np.zeros(len(d))
for c in chroms:
    m=(d.chrom==c).values; mids=np.sort(d.mid.values[m])
    dens[m]=np.searchsorted(mids,d.mid.values[m]+500000,side="right")-np.searchsorted(mids,d.mid.values[m]-500000,side="left")-1
d["density"]=dens; d["loglen"]=np.log10(d.len)
# ---- matched control: 5 nearest non-testis genes (no replacement) on log length, local density, callable fraction
feat=d[["loglen","density","callfrac50"]].values; z=(feat-feat.mean(0))/feat.std(0)
ti=np.where(d.testis)[0]; ci=np.where(~d.testis)[0]; avail=np.ones(len(d),bool); avail[ti]=False
matched=[]
for i in rng.permutation(ti):
    dist=((z[ci]-z[i])**2).sum(1); dist[~avail[ci]]=np.inf
    nn=ci[np.argsort(dist)[:5]]; avail[nn]=False; matched+=list(nn)
d["matched"]=False; d.loc[matched,"matched"]=True
bal=[]
for g,mask in (("testis",d.testis),("control_all(non-testis-enriched)",~d.testis),("matched_control",d.matched)):
    bal.append({"group":g,"n":int(mask.sum()),"median_len_bp":float(d.len[mask].median()),"mean_log10len":float(d.loglen[mask].mean()),"mean_local_density_1Mb":float(d.density[mask].mean()),"mean_callable_frac_win50":float(d.callfrac50[mask].mean())})
bal=pd.DataFrame(bal); bal.to_csv(T+"results/gene_groups_balance.csv",index=False); print(bal.to_string())
d.drop(columns=["mid"]).to_csv(T+"results/genes_used.csv.gz",index=False)
# gene group weights
W=np.stack([d.testis.values,(~d.testis).values,d.matched.values],1).astype(float)
ng=W.sum(0); GN=["testis","control_all","matched"]
gidx={c:np.where((d.chrom==c).values)[0] for c in chroms}
# ---- segment sets as per-chrom boolean tracks (callable-masked)
def from_bed(fn):
    b=pd.read_csv(fn,sep="\t",header=None,names=["c","s","e"]); tr={c:np.zeros(nb[c],bool) for c in chroms}
    for c,s,e in b.itertuples(index=False): tr[c][s//B:e//B]=True
    return tr,b
sets={}; beds={}
for nm,fn in (("shared_all6_2pct","shared_all6_2pct"),("shared_all6_5pct","shared_all6_5pct"),
 ("yri_only_notOutsideYRI+LWK_2pct","yri_only_absent_outside_YRI_LWK_2pct"),("yri_only_notOutsideYRI+LWK_5pct","yri_only_absent_outside_YRI_LWK_5pct"),
 ("yri_only_notOutsideYRI_2pct","yri_only_absent_outside_YRI_2pct"),("yri_only_notOutsideYRI_5pct","yri_only_absent_outside_YRI_5pct")):
    sets[nm],beds[nm]=from_bed(O+"results/bed_%s.bed.gz"%fn)
# YRI baselines (all YRI ghost bins): >=1 hap and >=2% of haplotypes
t=pd.read_csv(O+"trace_filtered/trace_t15000_wafr.tsv.gz",sep="\t"); NY=t.ID.nunique(); g=t[(t.assign_label=="Ghost")&t.chromosome.isin(chroms)]
cnt={c:np.zeros(nb[c]+1,dtype=np.int32) for c in chroms}
for c,gg in g.groupby("chromosome"):
    np.add.at(cnt[c],gg.start.values//B,1); np.add.at(cnt[c],gg.end.values//B,-1)
for c in chroms: cnt[c]=np.cumsum(cnt[c])[:nb[c]]
sets["all_YRI_ghost_any1hap"]={c:(cnt[c]>=1)&call[c] for c in chroms}
sets["all_YRI_ghost_2pct"]={c:(cnt[c]/NY>=0.02)&call[c] for c in chroms}
SN=list(sets)
cov={n:sum(int(sets[n][c].sum()) for c in chroms)*B for n in SN}
callable_bp=sum(int(call[c].sum()) for c in chroms)*B
print({n:round(100*v/callable_bp,2) for n,v in cov.items()})
# ---- statistics
FL=(0,50000)
def stats_for(trk,shift_rng=None):
    """returns array [flank, metric(cover,overlap), group] sums"""
    out=np.zeros((2,2,3))
    for c in chroms:
        x=trk[c]
        if shift_rng is not None: x=np.roll(x,int(shift_rng.integers(0,nb[c])))
        x=x&call[c]
        cs=np.concatenate([[0],np.cumsum(x,dtype=np.int64)]); ii=gidx[c]
        for k,fl in enumerate(FL):
            s=d["ws%d"%fl].values[ii]; e=d["we%d"%fl].values[ii]
            cb=callcs[c][e]-callcs[c][s]; cv=(cs[e]-cs[s]); frac=np.where(cb>0,cv/np.maximum(cb,1),0.0)
            out[k,0]+=frac@W[ii]; out[k,1]+=(cv>0).astype(float)@W[ii]
    return out
def ratios(S):
    """S [...,flank,metric,group] sums -> smoothed log ratios testis/matched and testis/control_all (pseudocount 0.5 gene)"""
    m=(S+0.5)/ng   # smoothed mean per gene
    return np.log(m[...,0]/m[...,2]), np.log(m[...,0]/m[...,1]), S/ng
res=[]; null={}
t0=time.time()
for n in SN:
    obs=stats_for(sets[n]); nl=np.zeros((K,2,2,3)); r2=np.random.default_rng(abs(hash(n))%2**32 if False else 7+SN.index(n))
    for k in range(K): nl[k]=stats_for(sets[n],r2)
    null[n]=nl; print(n,"done",round(time.time()-t0),"s",flush=True)
    lm,la,mean=ratios(obs); nlm,nla,_=ratios(nl)
    for fi,fl in enumerate(FL):
        for mi,mt in enumerate(("cover_frac","gene_overlap_frac")):
            row={"set":n,"flank_bp":fl,"metric":mt,"set_bp":cov[n],"set_pct_callable_genome":round(100*cov[n]/callable_bp,3),
              "testis_mean":mean[fi,mi,0],"control_all_mean":mean[fi,mi,1],"matched_mean":mean[fi,mi,2]}
            for nm,o,nn in (("matched",lm,nlm),("control_all",la,nla)):
                ov=o[fi,mi]; nv=nn[:,fi,mi]
                row["ratio_vs_%s"%nm]=float(np.exp(ov)); row["null_ratio_mean_%s"%nm]=float(np.exp(nv).mean())
                row["null_ratio_2.5_%s"%nm]=float(np.exp(np.quantile(nv,.025))); row["null_ratio_97.5_%s"%nm]=float(np.exp(np.quantile(nv,.975)))
                pd_=(1+(nv<=ov).sum())/(K+1); pe=(1+(nv>=ov).sum())/(K+1)
                row["p_depletion_%s"%nm]=pd_; row["p_enrichment_%s"%nm]=pe; row["p_two_sided_%s"%nm]=min(1,2*min(pd_,pe))
            row["n_shifts"]=K; res.append(row)
R=pd.DataFrame(res); R.to_csv(T+"results/enrichment_by_set.csv",index=False)
# ---- shared vs YRI-only direct comparison
cmp_rows=[]
def logr(S): 
    lm,la,_=ratios(S); return lm,la
pairs=[("shared_all6_2pct","yri_only_notOutsideYRI+LWK_2pct"),("shared_all6_2pct","yri_only_notOutsideYRI_2pct"),("shared_all6_5pct","yri_only_notOutsideYRI+LWK_5pct"),("shared_all6_5pct","yri_only_notOutsideYRI_5pct")]
# per-segment contributions (cover metric) for label-permutation test
def seg_contrib(bed,fl):
    out=np.zeros((len(bed),3))
    for c,gg in bed.reset_index(drop=True).groupby("c"):
        ii=gidx[c]; s=d["ws%d"%fl].values[ii]; e=d["we%d"%fl].values[ii]
        cb=callcs[c][e]-callcs[c][s]; a=(gg.s.values//B)[:,None]; b=(gg.e.values//B)[:,None]
        ov=np.maximum(0,np.minimum(b,e[None,:])-np.maximum(a,s[None,:]))
        out[gg.index.values]=(ov/np.maximum(cb,1)[None,:])@W[ii]
    return out
for a,b in pairs:
    for fi,fl in enumerate(FL):
        oa=stats_for(sets[a]); ob=stats_for(sets[b])
        la_,aa_=logr(oa); lb_,ab_=logr(ob)
        for mi,mt in enumerate(("cover_frac","gene_overlap_frac")):
            # shift-null difference of log ratios (independent shifts per set)
            na,_=logr(null[a]); nb_,_=logr(null[b])
            diff=la_[fi,mi]-lb_[fi,mi]; nd=na[:,fi,mi]-nb_[:,fi,mi]
            row={"shared_set":a,"yri_only_set":b,"flank_bp":fl,"metric":mt,"ratio_shared_vs_matched":float(np.exp(la_[fi,mi])),"ratio_yri_only_vs_matched":float(np.exp(lb_[fi,mi])),
                 "log_ratio_diff":float(diff),"ratio_of_ratios":float(np.exp(diff)),
                 "p_shift_null_two_sided":float((1+(np.abs(nd)>=abs(diff)).sum())/(K+1)),"shift_null_diff_2.5":float(np.quantile(nd,.025)),"shift_null_diff_97.5":float(np.quantile(nd,.975))}
            if mt=="cover_frac":
                pool=pd.concat([beds[a],beds[b]]).reset_index(drop=True); sc=seg_contrib(pool,fl); na_=len(beds[a])
                def lr(sub): 
                    m=(sub.sum(0)+0.5)/ng; return np.log(m[0]/m[2])
                tot=sc.sum(0)
                dd=[]
                for _ in range(NPERM):
                    idx=rng.choice(len(pool),na_,replace=False); sa=sc[idx].sum(0); sb=tot-sa
                    dd.append(lr(sa[None])-lr(sb[None]))
                dd=np.array(dd); od=lr(sc[:na_])-lr(sc[na_:])
                row["log_ratio_diff_segment_level"]=float(od); row["p_label_permutation_two_sided"]=float((1+(np.abs(dd)>=abs(od)).sum())/(NPERM+1))
            cmp_rows.append(row)
C=pd.DataFrame(cmp_rows); C.to_csv(T+"results/shared_vs_yri_only.csv",index=False)
# expected hit counts for power context
pw=[]
for n in SN:
    o=stats_for(sets[n])
    pw.append({"set":n,"testis_genes_overlapped_body":o[0,1,0],"testis_genes_overlapped_pm50kb":o[1,1,0],"n_testis_genes":ng[0],
      "null_sd_log_ratio_matched_cover_pm50kb":float(np.std(ratios(null[n])[0][:,1,0])),"null_sd_log_ratio_matched_overlap_pm50kb":float(np.std(ratios(null[n])[0][:,1,1]))})
pd.DataFrame(pw).to_csv(T+"results/power_context.csv",index=False)
json.dump({"K":K,"NPERM":NPERM,"n_genes_eligible":len(d),"n_testis":int(ng[0]),"n_control_all":int(ng[1]),"n_matched":int(ng[2]),"callable_bp":callable_bp},open(T+"results/run_meta.json","w"))
print("DONE",round(time.time()-t0),"s")
