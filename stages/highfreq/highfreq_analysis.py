# Ghost DNA / highfreq: YRI-specific high-frequency TRACE ghost regions. UNTESTED HYPOTHESIS.
import pandas as pd, numpy as np, json, os
from collections import Counter
O="/workspace/ghost-dna/overlap/"; H="/workspace/ghost-dna/highfreq/"; S=H+"scratch/"; R=H+"results/"
os.makedirs(R,exist_ok=True); rng=np.random.default_rng(20261216)
sizes=pd.read_csv(O+"meta/trace_zenodo__data__metadata__hg38.chrom.sizes",sep="\t",header=None,names=["c","n"]); size=dict(zip(sizes.c,sizes.n))
chroms=["chr%d"%i for i in range(1,23)]; B=1000; nb={c:size[c]//B+1 for c in chroms}
pops={"EUR":"eur","EAS":"eas","SAS":"sas","OCN":"ocn","LWK":"eafr","YRI":"wafr"}; NONAFR=["EUR","EAS","SAS","OCN"]
cnt={};N={}
for p,k in pops.items():
    t=pd.read_csv(O+"trace_filtered/trace_t15000_%s.tsv.gz"%k,sep="\t"); N[p]=t.ID.nunique()
    g=t[t.assign_label=="Ghost"]; cnt[p]={}
    for c in chroms:
        a=np.zeros(nb[c]+1,np.int32); gg=g[g.chromosome==c]
        np.add.at(a,gg.start.values//B,1); np.add.at(a,gg.end.values//B,-1); cnt[p][c]=np.cumsum(a)[:nb[c]]
ex=pd.read_csv(O+"meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed",sep="\t",header=None,comment="#")
call={c:np.ones(nb[c],bool) for c in chroms}
for c,s,e in ex.iloc[:,:3].itertuples(index=False):
    if c in call: call[c][int(s)//B:int(np.ceil(int(e)/B))]=False
f={p:{c:cnt[p][c]/N[p] for c in chroms} for p in pops}
mxna={c:np.max([f[p][c] for p in NONAFR],axis=0) for c in chroms}
ok={c:(mxna[c]<=0.01)&call[c] for c in chroms}          # <=1% in every non-African population
CAT=lambda d,m=None: np.concatenate([d[c][call[c]] if m is None else d[c][m[c]] for c in chroms])
fyall=CAT(f["YRI"]); TOT=len(fyall)
pct={("all_callable_bins",q):float(np.percentile(fyall,q)) for q in (99,99.9)}
pct.update({("ghost_bins_fYRI>0",q):float(np.percentile(fyall[fyall>0],q)) for q in (99,99.9)})
fyok=CAT(f["YRI"],ok); pct.update({("nonAfr<=1%_bins",q):float(np.percentile(fyok,q)) for q in (99,99.9)})
pd.DataFrame([{"bin_set":k[0],"percentile":k[1],"YRI_freq":v} for k,v in pct.items()]).to_csv(R+"yri_freq_percentiles.csv",index=False)
print("percentiles",pct, "max YRI freq",fyall.max())
# ---- genetic map (Beagle PLINK GRCh38, HapMap-II derived) ----
gm={}
for i in range(1,23):
    m=pd.read_csv(S+"no_chr_in_chrom_field/plink.chr%d.GRCh38.map"%i,sep=r"\s+",header=None,names=["c","id","cM","bp"]).sort_values("bp")
    gm["chr%d"%i]=(m.bp.values,m.cM.values)
def rrate(c,s,e):
    mid=(s+e)/2; w=max(e-s,100000)/2; a,b=mid-w,mid+w; bp,g=gm[c]
    if a<bp[0] or b>bp[-1]: return np.nan
    return (np.interp(b,bp,g)-np.interp(a,bp,g))/((b-a)/1e6)
gw_rate=np.mean([ (gm[c][1][-1]-gm[c][1][0])/((gm[c][0][-1]-gm[c][0][0])/1e6) for c in chroms])
# ---- genes (HPA v26.0, protein-coding) ----
hp=pd.read_csv(S+"proteinatlas.tsv",sep="\t",low_memory=False)
hp=hp[hp.Chromosome.isin([str(i) for i in range(1,23)])].copy(); hp["chrom"]="chr"+hp.Chromosome
p=hp.Position.str.split("-",expand=True).astype(int); hp["start"]=p[0]; hp["end"]=p[1]
hp=hp.reset_index(drop=True); hp["glen"]=hp.end-hp.start
cats={}
for col,pre in [("Protein class","PC:"),("Biological process","BP:")]:
    for i,v in hp[col].fillna("").items():
        for x in [y.strip() for y in v.split(",") if y.strip()]: cats.setdefault(pre+x,set()).add(i)
IMM=["BP:Immunity","BP:Innate immunity","BP:Adaptive immunity","BP:Inflammatory response","BP:Antiviral defense","PC:Immunoglobulin genes","PC:T-cell receptor genes","PC:CD markers"]
cats["PRESPEC:immune_union"]=set().union(*[cats.get(k,set()) for k in IMM])
catn=sorted(cats); CM=np.zeros((len(hp),len(catn)),bool)
for j,k in enumerate(catn): CM[list(cats[k]),j]=True
gidx={c:hp.index[hp.chrom==c].values for c in chroms}
FL=50000
def genes_near(c,s,e):
    ii=gidx[c]; return ii[(hp.start.values[ii]<=e+FL)&(hp.end.values[ii]>=s-FL)]
# ---- regions ----
GAP=10   # merge passing bins separated by <=10 kb
def runs(mask):
    m=np.concatenate([[0],mask.astype(np.int8),[0]]); d=np.diff(m); s=np.where(d==1)[0]; e=np.where(d==-1)[0]
    if len(s)==0: return s,e
    keep=np.concatenate([[True],(s[1:]-e[:-1])>GAP]); S_=s[keep]; E_=np.concatenate([e[:-1][keep[1:]],[e[-1]]]); return S_,E_
def nregions(fyd,T):
    return sum(len(runs((fyd[c]>=T)&ok[c])[0]) for c in chroms)
THR=[0.10,0.20,0.25,0.30]
rows=[]
for T in THR[:3]:
    for c in chroms:
        s_,e_=runs((f["YRI"][c]>=T)&ok[c])
        for a,b in zip(s_,e_):
            sl=slice(a,b); fy=f["YRI"][c][sl]; pk=int(np.argmax(fy)); s,e=int(a*B),int(b*B)
            gi=genes_near(c,s,e); ov=[hp.Gene[i] for i in gi if hp.start[i]<=e and hp.end[i]>=s]
            near=[hp.Gene[i] for i in gi if hp.Gene[i] not in ov]
            lw=f["LWK"][c][sl]
            rows.append(dict(threshold=T,chrom=c,start=s,end=e,length_bp=e-s,n_pass_bins=int(((f["YRI"][c][sl]>=T)&ok[c][sl]).sum()),
              peak_YRI_freq=round(float(fy.max()),4),peak_pos=s+pk*B,LWK_freq_at_peak=round(float(lw[pk]),4),max_LWK_freq=round(float(lw.max()),4),
              max_nonAfr_freq=round(float(mxna[c][sl].max()),4),
              LWK_class=("YRI+LWK" if lw.max()>=0.05 else ("YRI-only" if lw.max()<=0.01 else "YRI, low LWK")),
              genes_overlapping=";".join(ov),genes_within_50kb=";".join(near),n_genes=len(gi),
              recomb_cM_per_Mb=round(rrate(c,s,e),3),gene_idx=list(map(int,gi))))
reg=pd.DataFrame(rows)
# rank of each region peak among all YRI-specific ghost regions (fYRI>0 & nonAfr<=1%)
allpk=[]
for c in chroms:
    s_,e_=runs((f["YRI"][c]>0)&ok[c]); allpk+= [f["YRI"][c][a:b].max() for a,b in zip(s_,e_)]
allpk=np.array(allpk)
reg["pctile_among_bins_genomewide"]=[round(100*(fyall<x).mean(),3) for x in reg.peak_YRI_freq]
reg["pctile_among_YRIspecific_regions"]=[round(100*(allpk<x).mean(),3) for x in reg.peak_YRI_freq]
reg["genome_wide_mean_recomb_cM_per_Mb"]=round(gw_rate,3)
reg.drop(columns="gene_idx").to_csv(R+"candidate_regions_all_thresholds.csv",index=False)
main=reg[reg.threshold==0.20].sort_values(["peak_YRI_freq","length_bp"],ascending=False)
main.drop(columns="gene_idx").to_csv(H+"candidate_regions.csv",index=False)
# ---- circular-shift null: shift YRI track per chromosome, non-African tracks fixed ----
NS=1000; obs={T:nregions(f["YRI"],T) for T in THR}
nullc={T:[] for T in THR}
for it in range(NS):
    sh={c:np.roll(f["YRI"][c],rng.integers(1,nb[c])) for c in chroms}
    for T in THR: nullc[T].append(nregions(sh,T))
nr=[]
for T in THR:
    a=np.array(nullc[T]); nr.append(dict(threshold=T,observed_regions=obs[T],null_mean=a.mean(),null_sd=a.std(),null_95pct=np.percentile(a,95),null_max=a.max(),
        p_upper=(1+(a>=obs[T]).sum())/(1+NS),obs_over_null=obs[T]/a.mean() if a.mean()>0 else np.nan, n_YRI_bins_ge_T=int((fyall>=T).sum()), n_bins_ge_T_and_nonAfr_le1pct=int((fyok>=T).sum())))
nr=pd.DataFrame(nr); nr.to_csv(R+"null_circular_shift.csv",index=False); print(nr.to_string())
# ---- observed YRI-specific spectrum, for the msprime calibration ----
spec=dict(per_hap_YRIspecific_coverage=float(fyok.sum()/TOT), frac_callable_bins_ge={str(t):float((fyok>=t).sum()/TOT) for t in (0.02,0.05,0.10,0.20,0.25)},
  regions_per_callable_Mb={str(T):obs[T]/(TOT/1000) for T in THR}, callable_Mb=TOT/1000, N=N)
json.dump(spec,open(R+"observed_spectrum.json","w"),indent=1); print(spec)
# ---- gene-category enrichment ----
def enrich(df,label,NP=2000):
    obsg=sorted(set(i for l in df.gene_idx for i in l))
    if len(obsg)==0: return None
    o=CM[obsg].sum(0)
    # (a) random placement of the same regions (same lengths) in the callable genome
    clen=np.array([call[c].sum() for c in chroms],float); pc=clen/clen.sum()
    lens=((df.end-df.start)//B).values; P=np.zeros((NP,len(catn)),np.int32)
    for it in range(NP):
        gs=set()
        for L in lens:
            while True:
                c=chroms[rng.choice(22,p=pc)]; a=rng.integers(0,nb[c]-L)
                if call[c][a] and call[c][a+L-1]: break
            gs.update(genes_near(c,a*B,(a+L)*B).tolist())
        if gs: P[it]=CM[sorted(gs)].sum(0)
    # (b) gene-length-decile matched control genes
    dec=pd.qcut(hp.glen,10,labels=False).values; bydec={d:np.where(dec==d)[0] for d in range(10)}
    Q=np.zeros((10000,len(catn)),np.int32); od=dec[obsg]
    samp=np.column_stack([rng.choice(bydec[d],10000) for d in od])
    for j in range(len(catn)): Q[:,j]=CM[samp,j].sum(1)
    out=[]
    for j,k in enumerate(catn):
        if o[j]<2 and not k.startswith("PRESPEC") and k not in IMM: continue
        out.append(dict(set=label,category=k,obs_genes=int(o[j]),n_candidate_genes=len(obsg),
          exp_region_perm=P[:,j].mean(),p_region_perm=(1+(P[:,j]>=o[j]).sum())/(1+NP),
          exp_length_matched=Q[:,j].mean(),p_length_matched=(1+(Q[:,j]>=o[j]).sum())/(1+10000),
          genes=";".join(sorted(hp.Gene[i] for i in obsg if CM[i,j]))))
    out=pd.DataFrame(out)
    for col in ["p_region_perm","p_length_matched"]:
        pv=out[col].values; n=len(pv); o_=np.argsort(pv); q=np.empty(n); q[o_]=np.minimum.accumulate((pv[o_]*n/np.arange(1,n+1))[::-1])[::-1]; out[col.replace("p_","BH_q_")]=np.minimum(q,1)
    return out.sort_values("p_region_perm")
en=pd.concat([x for x in [enrich(reg[reg.threshold==0.20],"T20"),enrich(reg[reg.threshold==0.10],"T10",NP=1000)] if x is not None])
en.to_csv(R+"gene_category_enrichment.csv",index=False)
print(en[en.obs_genes>=2].head(25)[["set","category","obs_genes","exp_region_perm","p_region_perm","BH_q_region_perm","p_length_matched","BH_q_length_matched"]].to_string())
print(en[en.category.isin(IMM+["PRESPEC:immune_union"])][["set","category","obs_genes","exp_region_perm","p_region_perm","p_length_matched"]].to_string())
# genes table
gt=[]
for _,r in main.iterrows():
    for i in r.gene_idx: gt.append(dict(region="%s:%d-%d"%(r.chrom,r.start,r.end),gene=hp.Gene[i],ensembl=hp.Ensembl[i],uniprot=hp.Uniprot[i],description=hp["Gene description"][i],protein_class=hp["Protein class"][i],biological_process=hp["Biological process"][i],peak_YRI_freq=r.peak_YRI_freq))
pd.DataFrame(gt).to_csv(R+"candidate_genes_T20.csv",index=False)
# ---- plot ----
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(16,5)); off=0; ticks=[]
for k,c in enumerate(chroms):
    y=np.where(call[c],f["YRI"][c],-1.0); n10=len(y)//10*10; y10=y[:n10].reshape(-1,10).max(1); y10=np.where(y10<0,np.nan,y10)
    x=off+np.arange(len(y10))*10*B
    ax.scatter(x/1e6,y10,s=1,c=("#9aa4b1" if k%2 else "#4a5563"),rasterized=True,lw=0)
    ys=np.where(ok[c][:n10],f["YRI"][c][:n10],np.nan); ys10=np.nanmax(np.where(np.isnan(ys),-1,ys).reshape(-1,10),axis=1); m=ys10>=0.05
    ax.scatter(x[m]/1e6,ys10[m],s=3,c="#e08a2c",rasterized=True,lw=0)
    for _,r in main[main.chrom==c].iterrows(): ax.scatter((off+r.peak_pos)/1e6,r.peak_YRI_freq+0.02,marker="v",s=30,c="#c0392b",zorder=5)
    ticks.append(off+size[c]/2); off+=size[c]
for _,r in main.head(10).iterrows():
    k=chroms.index(r.chrom); o_=sum(size[c] for c in chroms[:k]); g=(r.genes_overlapping or r.genes_within_50kb or "no gene").split(";")[0]
    ax.annotate(g,((o_+r.peak_pos)/1e6,r.peak_YRI_freq+0.035),fontsize=7,rotation=60,color="#c0392b")
for t,ls in [(0.10,":"),(0.20,"--"),(0.25,"-.")]: ax.axhline(t,ls=ls,c="k",lw=0.7)
ax.set_xticks(np.array(ticks)/1e6); ax.set_xticklabels([c[3:] for c in chroms],fontsize=8); ax.set_xlim(0,off/1e6)
ax.set_ylabel("ghost haplotype frequency in YRI (TRACE, 10 kb max)"); ax.set_xlabel("chromosome (hg38)")
ax.set_title("TRACE ghost segments in Yoruba: grey = all bins, orange = bins with <=1% in every non-African group (YRI>=5%), red = candidate regions (YRI>=20%). UNTESTED HYPOTHESIS",fontsize=9)
plt.tight_layout(); plt.savefig(H+"yri_ghost_frequency_manhattan.png",dpi=130)
print("regions per T", reg.groupby("threshold").size().to_dict()); print(main.drop(columns="gene_idx").head(15).to_string())
