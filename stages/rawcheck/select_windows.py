# Choose A (disputed), B (agreement), C (controls) windows on the hg19 D&S per-haplotype track. UNTESTED HYPOTHESIS.
import pandas as pd, numpy as np, zipfile, io, json
R="/workspace/ghost-dna/rawcheck/"; S="/workspace/ghost-dna/subtract/"
rng=np.random.default_rng(7)
w=pd.read_csv(S+"windows_with_trace.tsv.gz",sep="\t")
w=w[w.fs_YRI.notna()&w.trace_YRI.notna()].copy()
# recombination rate (cM/Mb) in hg19 window from Beagle GRCh37 PLINK map (HapMap II, Auton)
z=zipfile.ZipFile(R+"scratch/plink.GRCh37.map.zip")
rate=np.full(len(w),np.nan)
for c in [str(i) for i in range(1,23)]:
    nm=[n for n in z.namelist() if n.endswith("chr%s.GRCh37.map"%c)][0]
    m=pd.read_csv(z.open(nm),sep=r"\s+",header=None,names=["c","id","cm","bp"])
    ix=np.where(w.c.values=="chr"+c)[0]
    s=w.s.values[ix]; e=w.e.values[ix]
    a=np.interp(s,m.bp,m.cm); b=np.interp(e,m.bp,m.cm)
    inside=(s>=m.bp.min())&(e<=m.bp.max())
    rate[ix]=np.where(inside,(b-a)/((e-s)/1e6),np.nan)
w["rec_cM_Mb"]=rate
w=w[w.rec_cM_Mb.notna()]
n=len(w)
w["r_fs"]=w.fs_YRI.rank(pct=True); w["r_tr"]=w.trace_YRI.rank(pct=True)
A=w[(w.fs_YRI>=0.30)&(w.trace_YRI<=0.02)].sort_values("fs_YRI",ascending=False).head(30).assign(set="A")
# top-5% by each (k=5% of windows), both in -> agreement; rank by min percentile
k=int(np.ceil(0.05*n))
top_fs=set(w.sort_values("fs_YRI",ascending=False).index[:k]); top_tr=set(w.sort_values("trace_YRI",ascending=False).index[:k])
Bc=w.loc[sorted(top_fs&top_tr)].copy(); Bc["minr"]=np.minimum(Bc.r_fs,Bc.r_tr)
B=Bc.sort_values("minr",ascending=False).head(25).assign(set="B")
pool=w[(w.fs_YRI==0)&(w.f9_YRI==0)&(w.mask_YRI>=0.7)].copy()
pool=pool.drop(index=[i for i in pool.index if i in A.index or i in B.index])
# match each A/B window to 2 controls on log rec rate and mask (nearest, without replacement)
X=np.c_[np.log(pool.rec_cM_Mb.clip(0.01)),pool.mask_YRI*5]
used=set(); C=[]
for _,r in pd.concat([A,B]).iterrows():
    q=np.array([np.log(max(r.rec_cM_Mb,0.01)),r.mask_YRI*5])
    d=((X-q)**2).sum(1); order=np.argsort(d)
    got=0
    for j in order:
        ii=pool.index[j]
        if ii in used: continue
        # avoid same-chrom neighbours of each other within 500 kb
        used.add(ii); C.append(ii); got+=1
        if got==2: break
C=pool.loc[C].assign(set="C")
# top up to 100 with random rate-weighted controls if needed
if len(C)<100:
    extra=pool.drop(index=list(used)).sample(100-len(C),random_state=3).assign(set="C"); C=pd.concat([C,extra])
sel=pd.concat([A,B,C])[["set","c","s","e","fs_YRI","f9_YRI","fm_YRI","trace_YRI","mask_YRI","rec_cM_Mb","c38","s38","e38"]]
sel.to_csv(R+"windows_selected.csv",index=False)
print(sel.groupby("set").agg(n=("s","size"),fs=("fs_YRI","median"),f9=("f9_YRI","median"),tr=("trace_YRI","median"),rec=("rec_cM_Mb","median"),mask=("mask_YRI","median")))
print("A candidates total:",int(((w.fs_YRI>=0.30)&(w.trace_YRI<=0.02)).sum()),"| B candidates:",len(Bc),"| C pool",len(pool),"| top5% k",k)
print(A[["c","s","fs_YRI","trace_YRI"]].head(8).to_string())
