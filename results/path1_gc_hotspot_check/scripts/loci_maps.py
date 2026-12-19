#!/usr/bin/env python3
"""Empirical recombination profiles around the 34 Denisovan-matching stretches (+-200 kb flanks), and
5-Mb simulation segments centred on each stretch. Maps already on disk: pyrho YRI (Spence & Song 2019),
deCODE 2010 sex-averaged lifted to hg38, deCODE 2019 average (Halldorsson 2019). UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np, pyBigWig
C="/workspace/ghost-dna/catalog/"; F5=C+"followup5/"; F4=C+"followup4/"
rows=list(csv.DictReader(open(C+"longread_and_freq_check/longread_lengths_34.tsv"),delimiter="\t"))
BW=pyBigWig.open(F5+"maps/decode2019_recombAvg_hg38.bw")
_c={}
def load(mapname,ch):
    k=(mapname,ch)
    if k in _c: return _c[k]
    if mapname=="pyrho_yri":
        a=np.loadtxt(F5+"maps/hg38/YRI/YRI_recombination_map_hg38_chr_%s.bed"%ch,skiprows=1,usecols=(1,2,3))
        s=a[:,0].astype(np.int64); e=a[:,1].astype(np.int64); r=a[:,2]
    elif mapname=="decode2010":
        a=np.loadtxt(F4+"maps/genetic_map_Hg38_chr%s.txt"%ch,skiprows=1,usecols=(1,2))
        p=a[:,0].astype(np.int64); s=p[:-1]; e=p[1:]; r=a[:-1,1]*1e-8
    elif mapname=="decode2019":
        iv=BW.intervals("chr"+ch); s=np.array([x[0] for x in iv],np.int64); e=np.array([x[1] for x in iv],np.int64); r=np.array([x[2] for x in iv])*1e-8
    _c[k]=(s,e,r); return _c[k]
def mean_rate(mapname,ch,a,b):
    """bp-weighted mean rate per bp over [a,b); NaN if <50% covered"""
    s,e,r=load(mapname,ch); m=(e>a)&(s<b)
    if not m.any(): return np.nan
    ov=np.minimum(e[m],b)-np.maximum(s[m],a); cov=ov.sum()
    return float((r[m]*ov).sum()/cov) if cov>=0.5*(b-a) else np.nan
LOCI=[]
for x in rows:
    ch=x["locus"].split("_")[0][3:]
    ts_,te_=int(x["shortread_tract_start_hg38"]),int(x["shortread_tract_end_hg38"])
    LOCI.append(dict(n=int(x["n"]),locus=x["locus"],chr=ch,tstart=ts_,tend=te_,mid=(ts_+te_)//2,
        ultra=x["ultra_deep_ge34_15"]=="True",band=x["in_10_15pct_band"]=="True",
        shortread_kb=float(x["shortread_length_kb"]),longread_kb=float(x["longread_length_kb_same_people_same_labels"])))
if __name__=="__main__":
    out={"maps":{},"loci":[]}
    prof={}
    for mp in ("pyrho_yri","decode2010","decode2019"):
        recs=[]
        for L in LOCI:
            ch=L["chr"]; a,b=L["tstart"],L["tend"]
            core=mean_rate(mp,ch,a,b)
            fl_l=mean_rate(mp,ch,a-200000,a); fl_r=mean_rate(mp,ch,b,b+200000)
            near_l=mean_rate(mp,ch,a-50000,a); near_r=mean_rate(mp,ch,b,b+50000)
            flank=np.nanmean([fl_l,fl_r]); near=np.nanmean([near_l,near_r])
            seg=mean_rate(mp,ch,L["mid"]-2500000,L["mid"]+2500000)
            # 10-kb bins from -200kb-tract to +200kb for profile (relative to tract edges: use midpoint)
            bins=[]
            for k in range(-20,20):
                c=L["mid"]+k*10000; bins.append(mean_rate(mp,ch,c,c+10000))
            # hotspot: 10kb bin with rate >= 5x core? record max flank bin
            fb=[mean_rate(mp,ch,a-200000+k*10000,a-190000+k*10000) for k in range(20)]+[mean_rate(mp,ch,b+k*10000,b+10000+k*10000) for k in range(20)]
            recs.append(dict(locus=L["locus"],ultra=L["ultra"],core_cM_Mb=core*1e8,flank200_cM_Mb=flank*1e8,flank50_cM_Mb=near*1e8,
                seg5Mb_cM_Mb=seg*1e8,max_flank10kb_cM_Mb=float(np.nanmax(fb))*1e8,profile_cM_Mb=[None if np.isnan(v) else round(v*1e8,4) for v in bins]))
        A=lambda key,sub=None: np.array([q[key] for q in recs if sub is None or q["ultra"]],float)
        summ={}
        for key in ("core_cM_Mb","flank200_cM_Mb","flank50_cM_Mb","seg5Mb_cM_Mb","max_flank10kb_cM_Mb"):
            summ[key+"_median_all34"]=round(float(np.nanmedian(A(key))),3)
            summ[key+"_median_ultra12"]=round(float(np.nanmedian(A(key,True))),3)
        summ["n_loci_flank200_gt_core"]=int(np.sum(A("flank200_cM_Mb")>A("core_cM_Mb")))
        summ["n_loci_flank50_gt_core"]=int(np.sum(A("flank50_cM_Mb")>A("core_cM_Mb")))
        summ["median_ratio_flank200_over_core"]=round(float(np.nanmedian(A("flank200_cM_Mb")/A("core_cM_Mb"))),3)
        P=np.array([[np.nan if v is None else v for v in q["profile_cM_Mb"]] for q in recs],float)
        summ["median_profile_10kb_bins_centred_on_tract_midpoint_minus200_to_plus200kb"]=[round(float(v),3) for v in np.nanmedian(P,0)]
        out["maps"][mp]=summ
        out["per_locus_"+mp]=[{k:v for k,v in q.items() if k!="profile_cM_Mb"} for q in recs]
    json.dump(out,open("empirical_flank_maps.json","w"),indent=1,default=float)
    for mp,s in out["maps"].items():
        print(mp,{k:v for k,v in s.items() if not k.startswith("median_profile")})
        print("  profile:",s["median_profile_10kb_bins_centred_on_tract_midpoint_minus200_to_plus200kb"])
