#!/usr/bin/env python3
# UNTESTED HYPOTHESIS test: does Yoruba-only TRACE ghost DNA come in longer (more recent) segments than ghost DNA shared by all six TRACE populations?
import pandas as pd, numpy as np, os, json, gzip
from scipy import stats
rng=np.random.default_rng(20261216)
O="/workspace/ghost-dna/overlap/"; D="/workspace/ghost-dna/lengths/"; MAP=D+"scratch/no_chr_in_chrom_field/plink.chr%d.GRCh38.map"
os.makedirs(D+"results",exist_ok=True)
B=1000; chroms=["chr%d"%i for i in range(1,23)]
sizes=pd.read_csv(O+"meta/trace_zenodo__data__metadata__hg38.chrom.sizes",sep="\t",header=None,names=["c","n"])
size=dict(zip(sizes.c,sizes.n)); nb={c:size[c]//B+1 for c in chroms}
pops={"EUR":"eur","EAS":"eas","SAS":"sas","OCN":"ocn","LWK":"eafr","YRI":"wafr"}
NONAFR=["EUR","EAS","SAS","OCN"]
# ---- genetic map (Beagle/Auton HapMap-II-derived, lifted to GRCh38) ----
gm={}
for i in range(1,23):
    m=pd.read_csv(MAP%i,sep=r"\s+",header=None,names=["c","id","cM","bp"])
    m=m.sort_values("bp"); gm["chr%d"%i]=(m.bp.values.astype(float),m.cM.values.astype(float))
def cm(c,x):
    bp,g=gm[c]; return np.interp(x,bp,g)  # clamps outside map range
# ---- callable mask ----
ex=pd.read_csv(O+"meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed",sep="\t",header=None,comment="#")
call={c:np.ones(nb[c],dtype=bool) for c in chroms}
for c,s,e in ex.iloc[:,:3].itertuples(index=False):
    if c in call: call[c][int(s)//B:int(np.ceil(int(e)/B))]=False
# ---- segments + per-pop haplotype counts ----
seg={}; cnt={}; N={}
for p,k in pops.items():
    t=pd.read_csv(O+"trace_filtered/trace_t15000_%s.tsv.gz"%k,sep="\t")
    N[p]=t.ID.nunique()
    g=t[(t.assign_label=="Ghost")&t.chromosome.isin(chroms)].copy(); g["pop"]=p
    seg[p]=g
    cnt[p]={}
    for c in chroms:
        a=np.zeros(nb[c]+1,dtype=np.int32); gg=g[g.chromosome==c]
        np.add.at(a,gg.start.values//B,1); np.add.at(a,gg.end.values//B,-1)
        cnt[p][c]=np.cumsum(a)[:nb[c]]
def bedmask(name):
    b=pd.read_csv(O+"results/bed_%s.bed.gz"%name,sep="\t",header=None,names=["c","s","e"])
    m={c:np.zeros(nb[c],dtype=bool) for c in chroms}
    for c,s,e in b.itertuples(index=False): m[c][s//B:e//B]=True
    return m
SETS={"shared2":"shared_all6_2pct","shared5":"shared_all6_5pct",
      "yonlyYL":"yri_only_absent_outside_YRI_LWK_any1hap","yonlyY":"yri_only_absent_outside_YRI_any1hap",
      "yonlyYL2":"yri_only_absent_outside_YRI_LWK_2pct"}
masks={k:bedmask(v) for k,v in SETS.items()}
cs={k:{c:np.concatenate([[0],np.cumsum(m[c])]) for c in chroms} for k,m in masks.items()}
def annotate(df,p):
    df=df.copy(); s=(df.start.values//B); e=(df.end.values//B); mid=((df.start.values+df.end.values)//2)//B
    out={k:np.zeros(len(df)) for k in masks}; midin={k:np.zeros(len(df),bool) for k in masks}
    freq=np.zeros(len(df)); rate=np.zeros(len(df)); callf=np.zeros(len(df)); cmL=np.zeros(len(df))
    for c in chroms:
        ix=np.where(df.chromosome.values==c)[0]
        if len(ix)==0: continue
        for k in masks:
            out[k][ix]=(cs[k][c][e[ix]]-cs[k][c][s[ix]])/(e[ix]-s[ix])
            midin[k][ix]=masks[k][c][np.minimum(mid[ix],nb[c]-1)]
        cc=np.concatenate([[0],np.cumsum(cnt[p][c])]); freq[ix]=(cc[e[ix]]-cc[s[ix]])/(e[ix]-s[ix])/N[p]
        cmL[ix]=cm(c,df.end.values[ix])-cm(c,df.start.values[ix])
        mbp=(df.start.values[ix]+df.end.values[ix])/2
        lo=np.maximum(mbp-5e5,0); hi=mbp+5e5
        rate[ix]=(cm(c,hi)-cm(c,lo))/((hi-lo)/1e6)   # cM/Mb in 1-Mb window around midpoint
        ca=np.concatenate([[0],np.cumsum(call[c])]); lb=(lo//B).astype(int); hb=np.minimum((hi//B).astype(int),nb[c])
        callf[ix]=(ca[hb]-ca[lb])/(hb-lb)
    for k in masks: df["ov_"+k]=out[k]; df["mid_"+k]=midin[k]
    df["freq_own"]=freq; df["cM"]=cmL; df["bp"]=df.end-df.start; df["rate_1Mb"]=rate; df["callable_1Mb"]=callf
    df["block"]=df.chromosome+":"+(((df.start+df.end)//2)//5_000_000).astype(str)
    return df
Y=annotate(seg["YRI"],"YRI")
NA=pd.concat([annotate(seg[p],p) for p in NONAFR])
# classes (>=50% overlap); plus midpoint-based versions as a length-bias check
cls={}
cls["YRI_shared2"]=Y[Y.ov_shared2>=0.5]; cls["YRI_shared5"]=Y[Y.ov_shared5>=0.5]
cls["YRI_only_noOOA"]=Y[Y.ov_yonlyYL>=0.5]; cls["YRI_only_strict"]=Y[Y.ov_yonlyY>=0.5]
cls["YRI_only_noOOA_2pct"]=Y[Y.ov_yonlyYL2>=0.5]
cls["YRI_other"]=Y[(Y.ov_shared2<0.5)&(Y.ov_yonlyYL<0.5)]
cls["YRI_all"]=Y
cls["nonAfr_shared2"]=NA[NA.ov_shared2>=0.5]; cls["nonAfr_shared5"]=NA[NA.ov_shared5>=0.5]; cls["nonAfr_all"]=NA
mid={"YRI_shared2_mid":Y[Y.mid_shared2],"YRI_shared5_mid":Y[Y.mid_shared5],"YRI_only_noOOA_mid":Y[Y.mid_yonlyYL],"YRI_only_strict_mid":Y[Y.mid_yonlyY]}
allc={**cls,**mid}
CUT=0.05
def tfit(x):  # truncated exponential MLE on cM>CUT; returns generations (tract length ~ Exp(t per Morgan))
    x=x[x>CUT]; return 100.0/(x.mean()-CUT) if len(x)>1 else np.nan
rows=[]
for k,d in allc.items():
    x=d.cM.values
    rows.append(dict(cls=k,n=len(d),n_hap=d.ID.nunique() if "ID" in d else np.nan,n_blocks=d.block.nunique(),
      median_bp=np.median(d.bp),mean_bp=d.bp.mean(),median_cM=np.median(x),mean_cM=x.mean(),
      frac_gt0p5cM=(x>0.5).mean(),frac_gt1cM=(x>1).mean(),frac_lt_cut=(x<=CUT).mean(),
      mean_rate_cM_per_Mb=d.rate_1Mb.mean(),mean_callable=d.callable_1Mb.mean(),median_freq_YRIorOwn=np.median(d.freq_own),
      t_gen=tfit(x),t_years=tfit(x)*29))
stats_df=pd.DataFrame(rows); stats_df.to_csv(D+"results/length_stats_by_class.csv",index=False)
# ---- block bootstrap (5 Mb blocks, same draws for both classes), vectorised via per-block sums ----
blocks=np.array(sorted(set(Y.block)|set(NA.block))); NBOOT=1000; bi={b:i for i,b in enumerate(blocks)}
W=np.stack([np.bincount(rng.choice(len(blocks),len(blocks),replace=True),minlength=len(blocks)) for _ in range(NBOOT)])  # NBOOT x nblocks multiplicities
def agg(d):
    i=d.block.map(bi).values; x=d.cM.values; g=x>CUT
    return np.bincount(i,minlength=len(blocks)),np.bincount(i,x,len(blocks)),np.bincount(i[g],minlength=len(blocks)),np.bincount(i[g],x[g]-CUT,len(blocks))
def bstats(d):
    n,sx,ng,sg=agg(d); n,sx,ng,sg=W@n,W@sx,W@ng,W@sg
    with np.errstate(all="ignore"):
        return np.where(n>0,sx/n,np.nan), np.where(ng>2,100.0*ng/sg,np.nan)
def ci(v): return np.nanpercentile(v,2.5),np.nanpercentile(v,97.5),np.isnan(v).mean()
comps=[("YRI_only_noOOA","YRI_shared2"),("YRI_only_strict","YRI_shared2"),("YRI_only_noOOA","YRI_shared5"),("YRI_only_strict","YRI_shared5"),
       ("YRI_only_noOOA_2pct","YRI_shared2"),("YRI_only_noOOA","YRI_other"),("YRI_shared2","nonAfr_shared2"),("YRI_shared5","nonAfr_shared5"),
       ("YRI_only_noOOA","nonAfr_shared2"),("YRI_all","nonAfr_all"),
       ("YRI_only_noOOA_mid","YRI_shared2_mid"),("YRI_only_strict_mid","YRI_shared2_mid"),("YRI_only_noOOA_mid","YRI_shared5_mid")]
cr=[]
for a,b in comps:
    A=allc[a]; Bd=allc[b]
    ks=stats.ks_2samp(A.cM,Bd.cM); mw=stats.mannwhitneyu(A.cM,Bd.cM,alternative="two-sided")
    mA,tA=bstats(A); mB,tB=bstats(Bd)
    lo,hi,nf=ci(mA-mB); tlo,thi,_=ci(tA-tB)
    cr.append(dict(A=a,B=b,nA=len(A),nB=len(Bd),mean_cM_A=A.cM.mean(),mean_cM_B=Bd.cM.mean(),diff_mean_cM=A.cM.mean()-Bd.cM.mean(),
      boot95_lo=lo,boot95_hi=hi,boot_fail_frac=nf,median_cM_A=A.cM.median(),median_cM_B=Bd.cM.median(),
      KS_D=ks.statistic,KS_p=ks.pvalue,MWU_p=mw.pvalue,MWU_AUC_A_gt_B=mw.statistic/(len(A)*len(Bd)),
      t_gen_A=tfit(A.cM.values),t_gen_B=tfit(Bd.cM.values),diff_t_gen=tfit(A.cM.values)-tfit(Bd.cM.values),diff_t_lo=tlo,diff_t_hi=thi))
comp_df=pd.DataFrame(cr); comp_df.to_csv(D+"results/comparisons.csv",index=False)
# per-class CI on t (years)
tci=[]
for k in ["YRI_shared2","YRI_shared5","YRI_only_noOOA","YRI_only_strict","YRI_only_noOOA_2pct","YRI_other","YRI_all","nonAfr_shared2","nonAfr_shared5","nonAfr_all"]:
    d=allc[k]; mm,tt=bstats(d); lo,hi,nf=ci(tt); mlo,mhi,_=ci(mm)
    tci.append(dict(cls=k,n_gt_cut=int((d.cM>CUT).sum()),mean_cM=d.cM.mean(),mean_cM_lo=mlo,mean_cM_hi=mhi,t_gen=tfit(d.cM.values),t_gen_lo=lo,t_gen_hi=hi,
       t_kyr=tfit(d.cM.values)*29/1000,t_kyr_lo=lo*29/1000,t_kyr_hi=hi*29/1000))
tci_df=pd.DataFrame(tci); tci_df.to_csv(D+"results/implied_admixture_time.csv",index=False)
# ---- confounder: local recombination rate matching ----
from scipy.spatial import cKDTree
def nnvals(T,P,cov,k=5):
    Xp=np.column_stack([P[c].values for c in cov]); Xt=np.column_stack([T[c].values for c in cov])
    sd=Xp.std(0); sd[sd==0]=1
    _,idx=cKDTree(Xp/sd).query(Xt/sd,k=k)
    return P.cM.values[idx].mean(1), P.bp.values[idx].mean(1)
Y["lograte"]=np.log(Y.rate_1Mb.clip(lower=0.01)); NA["lograte"]=np.log(NA.rate_1Mb.clip(lower=0.01))
mrows=[]
for T in ["YRI_shared2","YRI_shared5"]:
  for P in ["YRI_only_noOOA","YRI_only_strict","YRI_other"]:
    for cov in (["lograte"],["lograte","callable_1Mb"],["lograte","freq_own"],["lograte","callable_1Mb","freq_own"]):
        Td=allc[T].copy(); Td["lograte"]=np.log(Td.rate_1Mb.clip(lower=0.01)); Pd=allc[P].copy(); Pd["lograte"]=np.log(Pd.rate_1Mb.clip(lower=0.01))
        pm,pbp=nnvals(Td,Pd,cov); dv=pm-Td.cM.values
        i=Td.block.map(bi).values; n=W@np.bincount(i,minlength=len(blocks)); sd_=W@np.bincount(i,dv,len(blocks))
        bs=sd_[n>0]/n[n>0]
        mrows.append(dict(target=T,pool=P,covariates="+".join(cov),n_target=len(Td),target_mean_cM=Td.cM.mean(),matched_pool_mean_cM=pm.mean(),
            target_mean_bp=Td.bp.mean(),matched_pool_mean_bp=pbp.mean(),diff_pool_minus_target=dv.mean(),boot95_lo=np.percentile(bs,2.5),boot95_hi=np.percentile(bs,97.5)))
match_df=pd.DataFrame(mrows); match_df.to_csv(D+"results/matched_recomb_rate.csv",index=False)
# ---- frequency stratification ----
fb=[0,0.01,0.02,0.05,0.10,0.20,1.01]; lab=["<1%","1-2%","2-5%","5-10%","10-20%",">=20%"]
fr=[]
for k in ["YRI_shared2","YRI_shared5","YRI_only_noOOA","YRI_only_strict","YRI_other","YRI_all"]:
    d=allc[k].copy(); d["fbin"]=pd.cut(d.freq_own,fb,labels=lab,right=False)
    g=d.groupby("fbin",observed=False).agg(n=("cM","size"),mean_cM=("cM","mean"),median_cM=("cM","median"),mean_bp=("bp","mean"),mean_rate=("rate_1Mb","mean")).reset_index()
    g.insert(0,"cls",k); fr.append(g)
freq_df=pd.concat(fr); freq_df.to_csv(D+"results/frequency_stratified.csv",index=False)
sp_all=stats.spearmanr(Y.freq_own,Y.cM); sp_yo=stats.spearmanr(allc["YRI_only_noOOA"].freq_own,allc["YRI_only_noOOA"].cM)
sp_rate=stats.spearmanr(Y.rate_1Mb,Y.cM); sp_rate_bp=stats.spearmanr(Y.rate_1Mb,Y.bp)
# within-frequency-bin comparison YRI_only vs shared2 (bins where both n>=20)
wf=[]
for k2 in ["YRI_only_noOOA","YRI_only_strict"]:
  for b in lab:
    a=freq_df[(freq_df.cls==k2)&(freq_df.fbin==b)]; s=freq_df[(freq_df.cls=="YRI_shared2")&(freq_df.fbin==b)]
    if len(a) and len(s) and a.n.iloc[0]>=20 and s.n.iloc[0]>=20:
        A=allc[k2]; A=A[(A.freq_own>=fb[lab.index(b)])&(A.freq_own<fb[lab.index(b)+1])]
        S=allc["YRI_shared2"]; S=S[(S.freq_own>=fb[lab.index(b)])&(S.freq_own<fb[lab.index(b)+1])]
        wf.append(dict(yri_only=k2,fbin=b,n_only=len(A),n_shared=len(S),mean_cM_only=A.cM.mean(),mean_cM_shared=S.cM.mean(),MWU_p=stats.mannwhitneyu(A.cM,S.cM).pvalue))
wf_df=pd.DataFrame(wf); wf_df.to_csv(D+"results/within_frequency_comparison.csv",index=False)
json.dump(dict(N_haplotypes=N,spearman_freq_cM_YRIall=[sp_all.statistic,sp_all.pvalue],spearman_freq_cM_YRIonly=[sp_yo.statistic,sp_yo.pvalue],
   spearman_rate_cM=[sp_rate.statistic,sp_rate.pvalue],spearman_rate_bp=[sp_rate_bp.statistic,sp_rate_bp.pvalue],n_blocks=len(blocks),NBOOT=NBOOT,
   segs_below_cut_ourmap_YRI=float((Y.cM<=CUT).mean())),open(D+"results/misc.json","w"),indent=1)
# ---- plot ----
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,2,figsize=(13,5))
show=[("YRI_only_noOOA","tab:red"),("YRI_only_strict","tab:orange"),("YRI_shared2","tab:blue"),("YRI_shared5","tab:cyan"),("YRI_other","tab:gray"),("nonAfr_shared2","tab:green")]
bins=np.logspace(np.log10(0.005),np.log10(5),45)
for k,col in show:
    x=np.sort(allc[k].cM.values); x=x[x>0]
    ax[0].hist(x,bins=bins,density=True,histtype="step",color=col,label="%s (n=%d)"%(k,len(allc[k])),lw=1.5)
    ax[1].plot(x,np.arange(1,len(x)+1)/len(x),color=col,label=k,lw=1.5)
for a in ax: a.set_xscale("log"); a.set_xlabel("segment length (cM, Beagle/HapMap GRCh38 map)"); a.axvline(CUT,ls=":",c="k")
ax[0].set_ylabel("density"); ax[1].set_ylabel("ECDF"); ax[1].set_xlim(0.005,5); ax[0].legend(fontsize=7); ax[0].set_title("TRACE ghost segments, per haplotype")
ax[1].set_title("ECDF (dotted = 0.05 cM TRACE cutoff)")
fig.suptitle("UNTESTED HYPOTHESIS: Yoruba-only vs shared ghost segment lengths (Zhang et al. 2026 TRACE data, CC-BY-4.0)",fontsize=10)
fig.tight_layout(); fig.savefig(D+"lengths_cM_hist_ecdf.png",dpi=130)
pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
print(stats_df.round(4).to_string()); print(comp_df.round(4).to_string()); print(tci_df.round(3).to_string()); print(match_df.round(4).to_string())
print(freq_df.round(4).to_string()); print(wf_df.round(4).to_string()); print(open(D+"results/misc.json").read())
