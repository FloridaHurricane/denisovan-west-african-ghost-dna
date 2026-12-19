import pandas as pd, numpy as np, os, json
d="/workspace/ghost-dna/overlap/"
os.makedirs(d+"results",exist_ok=True)
sizes=pd.read_csv(d+"meta/trace_zenodo__data__metadata__hg38.chrom.sizes",sep="\t",header=None,names=["c","n"])
chroms=["chr%d"%i for i in range(1,23)]
size=dict(zip(sizes.c,sizes.n))
B=1000
nb={c:size[c]//B+1 for c in chroms}
pops={"EUR":"eur","EAS":"eas","SAS":"sas","OCN":"ocn","LWK":"eafr","YRI":"wafr"}
cnt={p:{c:np.zeros(nb[c]+1,dtype=np.int32) for c in chroms} for p in pops}
N={}
for p,k in pops.items():
    t=pd.read_csv(d+"trace_filtered/trace_t15000_%s.tsv.gz"%k,sep="\t")
    N[p]=t.ID.nunique()
    g=t[t.assign_label=="Ghost"]
    for c,gg in g.groupby("chromosome"):
        if c not in cnt[p]: continue
        s=(gg.start.values//B); e=(gg.end.values//B)  # bins [s,e)
        np.add.at(cnt[p][c],s,1); np.add.at(cnt[p][c],e,-1)
    for c in chroms: cnt[p][c]=np.cumsum(cnt[p][c])[:nb[c]]
print("haplotypes",N)
# callable mask: exclude TRACE/SINGER exclude regions
ex=pd.read_csv(d+"meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed",sep="\t",header=None,comment="#")
call={c:np.ones(nb[c],dtype=bool) for c in chroms}
for c,s,e in ex.iloc[:,:3].itertuples(index=False):
    if c in call: call[c][int(s)//B:int(np.ceil(int(e)/B))]=False
tot_call=sum(int(call[c].sum()) for c in chroms)*B
print("excluded rows",len(ex),"callable autosomal bp",tot_call, "autosome bp",sum(size[c] for c in chroms))
# sanity: ghost bins in excluded
print("ghost bins in excluded:",sum(int(((cnt['YRI'][c]>0)&~call[c]).sum()) for c in chroms))
thr={"any1hap":None,"2pct":0.02,"5pct":0.05,"10pct":0.10}
def pass_(p,c,t):
    return cnt[p][c]>=1 if t is None else (cnt[p][c]/N[p]>=t)
rows=[];cov=[]
def intervals(mask):
    m=np.concatenate([[0],mask.astype(np.int8),[0]]); dd=np.diff(m)
    return np.where(dd==1)[0],np.where(dd==-1)[0]
beds={}
for tn,t in thr.items():
    # per-pop coverage at threshold
    cf={p:sum(int((pass_(p,c,t)&call[c]).sum()) for c in chroms)*B/tot_call for p in pops}
    cov.append({"threshold":tn,**{p:round(v,4) for p,v in cf.items()}})
    exp_shared=np.prod(list(cf.values()))
    defs={
     "shared_all6": lambda c: np.logical_and.reduce([pass_(p,c,t) for p in pops]),
     "shared_all_nonAfr4+LWK+YRI_same":None,
    }
    sets={}
    sets["shared_all6"]=lambda c: np.logical_and.reduce([pass_(p,c,t) for p in pops])
    nonAfr=["EUR","EAS","SAS","OCN"]
    sets["yri_only_absent_outside_YRI_LWK"]=lambda c: pass_("YRI",c,t)&np.logical_and.reduce([cnt[p][c]==0 for p in nonAfr])
    sets["yri_only_absent_outside_YRI"]=lambda c: pass_("YRI",c,t)&np.logical_and.reduce([cnt[p][c]==0 for p in nonAfr+["LWK"]])
    for sn,fn in sets.items():
        per=[];allb=[]
        for c in chroms:
            m=fn(c)&call[c]
            s,e=intervals(m)
            per.append((c,len(s),int(m.sum())*B))
            for a,b in zip(s,e): allb.append((c,int(a)*B,int(b)*B))
        bed=pd.DataFrame(allb,columns=["chrom","start","end"])
        beds[(sn,tn)]=bed
        bed.to_csv(d+"results/bed_%s_%s.bed.gz"%(sn,tn),sep="\t",header=False,index=False)
        pc=pd.DataFrame(per,columns=["chrom","n_segments","bp"]); pc["set"]=sn; pc["threshold"]=tn
        rows.append(pc)
        print("%-34s %-8s segs %6d bp %12d (%.2f%% of callable autosome)"%(sn,tn,len(bed),int(pc.bp.sum()),100*pc.bp.sum()/tot_call), ("expected_if_independent %.0f bp  obs/exp %.2f"%(exp_shared*tot_call, pc.bp.sum()/(exp_shared*tot_call)) if sn=="shared_all6" else ""))
pd.concat(rows).to_csv(d+"results/trace_sets_per_chrom.csv",index=False)
pd.DataFrame(cov).to_csv(d+"results/trace_ghost_coverage_by_pop.csv",index=False)
print(pd.DataFrame(cov).to_string())
tab=pd.concat(rows).groupby(["set","threshold"]).agg(n_segments=("n_segments","sum"),bp=("bp","sum")).reset_index()
bl=pd.concat([b.assign(set=k[0],threshold=k[1]) for k,b in beds.items()])
bl["len"]=bl.end-bl.start
st=bl.groupby(["set","threshold"]).len.agg(median_len="median",mean_len="mean",max_len="max").reset_index()
tab=tab.merge(st); tab["pct_callable_autosome"]=(100*tab.bp/tot_call).round(3)
tab.to_csv(d+"results/trace_sets_summary.csv",index=False)
print(tab.to_string())
# chromosome breakdown for 5pct
pcall=pd.concat(rows)
print(pcall[pcall.threshold=="2pct"].pivot(index="chrom",columns="set",values="bp").loc[chroms].to_string())
json.dump({"N":N,"callable_autosome_bp":tot_call},open(d+"results/meta.json","w"))
