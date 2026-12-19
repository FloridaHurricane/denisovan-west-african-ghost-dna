# Step 1-2: per-window D&S frequencies (hg19) and liftover to hg38. UNTESTED-HYPOTHESIS WORK.
import pandas as pd, numpy as np, json
from pyliftover import LiftOver
D="/workspace/ghost-dna/"
lo=LiftOver(D+"subtract/scratch/hg19ToHg38.over.chain.gz")
out={}
wins=None
for pop in ["YRI","MSL"]:
    t=pd.read_csv(D+"ds2020/afr_archaic_maps_release/%s.bed.gz"%pop,sep="\t",header=None,usecols=[0,1,2,3,5],names=["c","s","e","p","m"],dtype={"c":"category","s":np.int64,"e":np.int64,"p":np.float64,"m":np.float64})
    g=t.groupby(["c","s","e"],observed=True)
    w=g.agg(nhap=("p","size"),mask=("m","first"),mask_sd=("m","std"),
            n9999=("p",lambda x:(x>=0.9999).sum()),n09=("p",lambda x:(x>=0.9).sum())).reset_index()
    w["f_strict"]=np.where(w["mask"]>=0.7,w.n9999/w.nhap,np.nan)
    w["f_p09"]=np.where(w["mask"]>=0.7,w.n09/w.nhap,np.nan)
    # check vs released freq map
    fm=pd.read_csv(D+"ds2020/afr_archaic_maps_release/%s-freq-map.bed"%pop,sep="\t",header=None,names=["c","s","e","freq"])
    mm=w.merge(fm,on=["c","s","e"],how="inner")
    out[pop]={"windows":len(w),"nhap_values":sorted(w.nhap.unique().tolist()),"max_mask_sd":float(w.mask_sd.max()),
              "mask>=0.7":int((w["mask"]>=0.7).sum()),"freqmap_rows":len(fm),"matched":len(mm),
              "max_abs_diff_vs_freqmap":float((mm.f_strict-mm.freq).abs().max()),"corr_vs_freqmap":float(mm[["f_strict","freq"]].corr().iloc[0,1])}
    w=w.merge(fm.rename(columns={"freq":"fm"}),on=["c","s","e"],how="left")
    w=w[["c","s","e","mask","f_strict","f_p09","fm"]].rename(columns={"mask":"mask_"+pop,"f_strict":"fs_"+pop,"f_p09":"f9_"+pop,"fm":"fm_"+pop})
    wins=w if wins is None else wins.merge(w,on=["c","s","e"],how="outer")
    del t,g
wins["c"]=wins.c.astype(str)
# liftover: probe start, every 5 kb, and end-1
rec=[]
for c,s,e in wins[["c","s","e"]].itertuples(index=False):
    pts=sorted(set(list(range(s,e,5000))+[e-1]))
    res=[lo.convert_coordinate(c,int(p)) for p in pts]
    ok=[r[0] for r in res if r]
    status="ok"; nc=None; ns=ne=-1
    if not res[0] or not res[-1]: status="failed_end"
    if ok:
        chs={(r[0],r[2]) for r in ok}
        pos=[r[1] for r in ok]
        if len(chs)>1: status="split_chrom_or_strand"
        else:
            d=np.diff(pos)
            if not (np.all(d>0) or np.all(d<0)): status="split_nonmonotone"
        nc=ok[0][0]; ns=min(pos); ne=max(pos)+1
        if status=="ok":
            L=ne-ns; L0=e-s
            if abs(L-L0)/L0>0.10: status="len_change_gt10pct"
            elif len(ok)<len(pts): status="ok_internal_gap"
            if ok[0][2]=="-" and status.startswith("ok"): status+="_inverted"
    else: status="failed_all"
    rec.append((nc,ns,ne,status))
r=pd.DataFrame(rec,columns=["c38","s38","e38","lift_status"])
wins=pd.concat([wins.reset_index(drop=True),r],axis=1)
wins.to_csv(D+"subtract/ds_windows_hg19_hg38.tsv.gz",sep="\t",index=False)
out["lift_status_counts"]=wins.lift_status.value_counts().to_dict()
out["lift_wrongchrom"]=int(((wins.c38!=wins.c)&wins.c38.notna()).sum())
json.dump(out,open(D+"subtract/prep_summary.json","w"),indent=1,default=str)
print(json.dumps(out,indent=1,default=str))
