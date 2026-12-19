import json, numpy as np, sys
sys.path.insert(0,".")
from loci_maps import LOCI, load
F4="/workspace/ghost-dna/catalog/followup4/"; L=5_000_000; WIN=34000; STEP=17000
segs=json.load(open(F4+"results/segments.json"))["segments"]
ends={}
for s in segs: ends[s["chr"]]=max(ends.get(s["chr"],0), s["start"]+L)
out=[]
for Lo in LOCI:
    ch=Lo["chr"]; a=np.loadtxt(F4+f"maps/genetic_map_Hg38_chr{ch}.txt",skiprows=1,usecols=(1,2)); p=a[:,0].astype(np.int64); r=a[:,1]
    s0=Lo["mid"]-L//2; pe_=int(load("pyrho_yri",ch)[1][-1]); s0=max(0,s0); s0=min(s0,pe_-L)
    fr=[]
    for s in range(s0,s0+L-WIN,STEP):
        m=(p>=s)&(p<=s+WIN)
        if m.sum(): fr.append(r[m].mean()<=0.05)
    src="decode2010"
    if len(fr)<0.5*((L-WIN)//STEP):
        ps_,pe2,pr_=load("pyrho_yri",ch); fr=[]
        for s in range(s0,s0+L-WIN,STEP):
            m=(ps_<s+WIN)&(pe2>s)
            if m.any():
                ov=np.minimum(pe2[m],s+WIN)-np.maximum(ps_[m],s); fr.append((pr_[m]*ov).sum()/ov.sum()*1e8<=0.05)
        src="pyrho_yri"
    cf=float(np.mean(fr)); st=0 if cf<0.26 else (1 if cf<0.36 else (2 if cf<0.46 else 3))
    ps,pe,pr=load("pyrho_yri",ch); m=(pe>s0)&(ps<s0+L); ov=np.minimum(pe[m],s0+L)-np.maximum(ps[m],s0)
    out.append(dict(chr=ch,start=int(s0),stratum=st,cold_frac=cf,locus=Lo["locus"],locus_n=Lo["n"],ultra=Lo["ultra"],
        tract_offset=[Lo["tstart"]-int(s0),Lo["tend"]-int(s0)],pyrho_mean_cM_Mb=float((pr[m]*ov).sum()/ov.sum()*1e8),cold_src=src,shifted=bool(s0!=Lo["mid"]-L//2)))
json.dump(out,open("locus_segments.json","w"),indent=1)
import collections
print(collections.Counter(x["stratum"] for x in out))
for x in out: print(x["locus"],x["start"],x["stratum"],round(x["cold_frac"],3),x["tract_offset"],round(x["pyrho_mean_cM_Mb"],3),x["shifted"])
print("median seg rate",np.median([x["pyrho_mean_cM_Mb"] for x in out]))
