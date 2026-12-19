import pandas as pd, numpy as np, json
d="/workspace/ghost-dna/overlap/"
sizes=pd.read_csv(d+"meta/trace_zenodo__data__metadata__hg38.chrom.sizes",sep="\t",header=None,names=["c","n"]); size=dict(zip(sizes.c,sizes.n))
chroms=["chr%d"%i for i in range(1,23)]; B=1000; nb={c:size[c]//B+1 for c in chroms}
pops={"EUR":"eur","EAS":"eas","SAS":"sas","OCN":"ocn","LWK":"eafr","YRI":"wafr"}
cnt={p:{c:np.zeros(nb[c]+1,dtype=np.int32) for c in chroms} for p in pops}; N={}; segs={}
for p,k in pops.items():
    t=pd.read_csv(d+"trace_filtered/trace_t15000_%s.tsv.gz"%k,sep="\t"); N[p]=t.ID.nunique()
    g=t[(t.assign_label=="Ghost")&t.chromosome.isin(chroms)].copy(); segs[p]=g
    for c,gg in g.groupby("chromosome"):
        np.add.at(cnt[p][c],gg.start.values//B,1); np.add.at(cnt[p][c],gg.end.values//B,-1)
    for c in chroms: cnt[p][c]=np.cumsum(cnt[p][c])[:nb[c]]
ex=pd.read_csv(d+"meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed",sep="\t",header=None,comment="#")
call={c:np.ones(nb[c],dtype=bool) for c in chroms}
for c,s,e in ex.iloc[:,:3].itertuples(index=False):
    if c in call: call[c][int(s)//B:int(np.ceil(int(e)/B))]=False
thr={"any1hap":None,"2pct":0.02,"5pct":0.05}
def pas(p,c,t,arr=None):
    a=cnt[p][c] if arr is None else arr
    return a>=1 if t is None else a/N[p]>=t
rng=np.random.default_rng(1)
out=[]
for tn,t in thr.items():
    obs=0; shared={}
    for c in chroms:
        shared[c]=np.logical_and.reduce([pas(p,c,t) for p in pops])&call[c]; obs+=int(shared[c].sum())*B
    # fraction of YRI/LWK/EUR ghost haplotype-bp inside shared set
    fr={}
    for p in ["YRI","LWK","EUR","EAS","SAS","OCN"]:
        g=segs[p]; inbp=0;tot=0;any1=0;half=0
        for c,gg in g.groupby("chromosome"):
            cs=np.concatenate([[0],np.cumsum(shared[c].astype(np.int64))]); s=gg.start.values//B; e=gg.end.values//B
            o=(cs[e]-cs[s])*B; L=(gg.end.values-gg.start.values)
            inbp+=int(o.sum()); tot+=int(L.sum()); any1+=int((o>0).sum()); half+=int((o>=0.5*L).sum())
        fr[p]=(inbp/tot, any1/len(g), half/len(g))
    # circular-shift null: shift each pop independently per chromosome
    nulls=[]
    for it in range(100):
        tot=0
        for c in chroms:
            arrs=[]
            for p in pops:
                sh=int(rng.integers(0,nb[c])); arrs.append(pas(p,c,t,np.roll(cnt[p][c],sh)))
            tot+=int((np.logical_and.reduce(arrs)&call[c]).sum())*B
        nulls.append(tot)
    nulls=np.array(nulls)
    out.append({"threshold":tn,"shared_bp_obs":obs,"null_mean_bp":float(nulls.mean()),"null_sd":float(nulls.std()),"null_max":int(nulls.max()),"emp_p_ge_obs":float((1+(nulls>=obs).sum())/101),**{"hapbp_frac_in_shared_%s"%p:round(v[0],4) for p,v in fr.items()},**{"segs_ge1bp_in_shared_%s"%p:round(v[1],4) for p,v in fr.items()},**{"segs_ge50pct_in_shared_%s"%p:round(v[2],4) for p,v in fr.items()}})
    print(tn, out[-1])
pd.DataFrame(out).to_csv(d+"results/trace_shared_null_and_fractions.csv",index=False)
