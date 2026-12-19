# Stage 2, real data: formal set comparison, threshold sensitivity, and refit of the checkpoint-3 models to each set's CSFS.
# YRI, Vindija-conditioned CSFS (weight 1 / 0.5), projected to 100 chromosomes (hypergeometric). Joint block bootstrap over streamed pieces
# (same resample of pieces for every set, so differences are paired). UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, glob, os, pickle, csv
from scipy.special import gammaln
from scipy import stats as sps
import build_sets_lib as L
C="/workspace/ghost-dna/checkpoint4/"; SC=C+"scratch/"
sets=json.load(open(C+"sets_hg19.json")); V=json.load(open(C+"variants_hg19.json"))
sizes=json.load(open(C+"pop_sizes.json")); N=2*sizes["YRI"]
cov=V["COV"]
band=json.load(open(C+"band_5_10_extra.json"))
S=V["S_any"]
D10m=L.subtract(V["D_10"],S)
DEF={}   # name -> intervals (hg19). Primary exclusive sets first, then threshold variants (not exclusive).
DEF["S_shared_any"]=sets["S_TRACE_shared"]; DEF["W_DS_ge10"]=sets["W_DS_westafr_ge10pct"]; DEF["T_YRIonly_2"]=sets["T_TRACE_YRIonly_2pct"]; DEF["R_rest"]=sets["R_random_rest"]
DEF["S_shared_2pct"]=V["S_2pct"]; DEF["S_shared_5pct"]=V["S_5pct"]; DEF["S_shared_10pct"]=V["S_10pct"]
DEF["D_ge20"]=L.subtract(V["D_20"],S)
DEF["D_10to20"]=L.subtract(L.subtract(V["D_10"],V["D_20"]),S)
DEF["D_5to10"]=L.subtract(L.subtract(V["D_05"],V["D_10"]),S)
DEF["D_ge5"]=L.subtract(V["D_05"],S)
DEF["T_YRIonly_5"]=L.subtract(V["T_5pct"],S); DEF["T_YRIonly_10"]=L.subtract(V["T_10pct"],S)
DEF["T_YRIonly_2_raw"]=L.subtract(V["T_2pct"],S)
NAMES=list(DEF)
def ivdict(m):
    d={}
    for c,s,e in m: d.setdefault(c[3:] if c.startswith("chr") else c,[]).append((s,e))
    return {c:(np.array([a for a,b in sorted(v)]),np.array([b for a,b in sorted(v)])) for c,v in d.items()}
IV={k:ivdict(v) for k,v in DEF.items()}

def inset(ch,pos0,iv):
    if ch not in iv: return np.zeros(len(pos0),bool)
    s,e=iv[ch]; i=np.searchsorted(s,pos0,side="right")-1
    ok=i>=0; r=np.zeros(len(pos0),bool); r[ok]=pos0[ok]<e[i[ok]]; return r
def hyper(n,m):
    k=np.arange(n+1)[:,None]; j=np.arange(m+1)[None,:]
    with np.errstate(invalid="ignore",over="ignore"):
        lp=gammaln(k+1)-gammaln(j+1)-gammaln(k-j+1)+gammaln(n-k+1)-gammaln(m-j+1)-gammaln(n-k-m+j+1)-(gammaln(n+1)-gammaln(m+1)-gammaln(n-m+1))
    P=np.exp(lp); P[(j>k)|(m-j>n-k)]=0; return np.nan_to_num(P)
P=hyper(N,100)
files=sorted(glob.glob(SC+"reg/*.npz")); rows=[]
COVACT=L.merge([["chr"+os.path.basename(f).split("_")[0],int(os.path.basename(f).split("_")[1]),int(os.path.basename(f)[:-4].split("_")[2])] for f in files])
X={k:[] for k in NAMES}; XU={k:[] for k in NAMES}
for f in files:
    d=np.load(f)
    if len(d["pos"])==0: continue
    ch=os.path.basename(f).split("_")[0]; pos0=d["pos"]-1; A=d["arch"]; w=np.where(A==2,1.0,np.where(A==1,0.5,0.0)); kk=d["dc_YRI"]; ok=(kk>0)&(kk<N)
    for k in NAMES:
        m=inset(ch,pos0,IV[k])&ok
        X[k].append(np.bincount(kk[m],weights=w[m],minlength=N+1)[:N+1]); XU[k].append(np.bincount(kk[m&(w>0)],minlength=N+1)[:N+1])
X={k:np.array(v) for k,v in X.items()}; XU={k:np.array(v) for k,v in XU.items()}
Bp=len(files); print("pieces",Bp)
NB=2000; rng=np.random.default_rng(20261217)
idx=rng.integers(0,X["R_rest"].shape[0],(NB,X["R_rest"].shape[0]))
W=np.zeros((NB,X["R_rest"].shape[0]))
for i in range(NB): W[i]=np.bincount(idx[i],minlength=W.shape[1])
x=np.arange(101)/100
def classes(c,hi_cut=0.8,mid=(0.2,0.8)):
    c=c.copy(); mm=(x>=mid[0])&(x<=mid[1])&(np.arange(101)>0)&(np.arange(101)<100)
    hi=(x>hi_cut)&(np.arange(101)<100); lo=(x<mid[0])&(np.arange(101)>0)
    return c[hi].mean()/c[mm].mean(), c[lo].mean()/c[mm].mean()
def five(c):
    m=c[20:81].mean(); return np.array([c[1:5].mean(),c[5:20].mean(),c[81:95].mean(),c[95:100].mean()])/m
out={"pieces":Bp,"bootstrap_reps":NB,"sets":{}}
SP={}; BS={}
for k in NAMES:
    tot=X[k].sum(0)@P; bt=(W@X[k])@P; SP[k]=tot; BS[k]=bt
    bp=sum(e-s for c,s,e in DEF[k]); covbp=L.bp(L.intersect(DEF[k],COVACT))
    U=XU[k].sum(0)@P; mid=U[20:81].mean()
    o={"Mb_total":round(bp/1e6,2),"Mb_streamed":round(covbp/1e6,2),"sites_vindija_derived_per_mid_bin":round(float(mid),1),"vindija_called_sites":int(XU[k].sum()) }
    for hc,mid_r in [(0.8,(0.2,0.8)),(0.7,(0.2,0.7)),(0.9,(0.2,0.8)),(0.8,(0.3,0.7))]:
        h,l=classes(tot,hc,mid_r); bs=np.array([classes(b,hc,mid_r) for b in bt])
        o["hi_gt%g_mid%g-%g"%(hc,mid_r[0],mid_r[1])]={"hi":round(float(h),3),"CI95":[round(float(np.percentile(bs[:,0],2.5)),3),round(float(np.percentile(bs[:,0],97.5)),3)],"lo":round(float(l),3)}
    out["sets"][k]=o
hi=lambda c:classes(c)[0]
Hb={k:np.array([hi(b) for b in BS[k]]) for k in NAMES}; H0={k:hi(SP[k]) for k in NAMES}
def diff(a,b):
    dd=Hb[a]-Hb[b]; pt=H0[a]-H0[b]
    # two-sided bootstrap p (percentile-inversion style: fraction of replicates on the other side of 0, doubled)
    p=2*min((dd<=0).mean(),(dd>=0).mean()); p=max(p,1.0/NB)
    return {"diff":round(float(pt),3),"CI95":[round(float(np.percentile(dd,2.5)),3),round(float(np.percentile(dd,97.5)),3)],"p_boot_two_sided":round(float(p),4)}
pairs=[("S_shared_any","R_rest"),("W_DS_ge10","R_rest"),("T_YRIonly_2","R_rest"),("W_DS_ge10","S_shared_any"),("T_YRIonly_2","S_shared_any"),("W_DS_ge10","T_YRIonly_2"),
       ("S_shared_2pct","R_rest"),("S_shared_5pct","R_rest"),("D_ge20","R_rest"),("D_10to20","R_rest"),("D_5to10","R_rest"),("D_ge5","R_rest"),("T_YRIonly_5","R_rest"),("T_YRIonly_10","R_rest"),("T_YRIonly_2_raw","R_rest")]
out["hi_excess_differences"]={a+" - "+b:diff(a,b) for a,b in pairs}
# whole-shape Wald test (4 class log-ratios to the middle), df=4, bootstrap covariance of the paired difference
def wald(a,b):
    fa=np.log(np.array([five(c) for c in BS[a]])); fb=np.log(np.array([five(c) for c in BS[b]]))
    d=np.log(five(SP[a]))-np.log(five(SP[b])); dd=fa-fb; cov_=np.cov(dd.T)
    q=float(d@np.linalg.solve(cov_,d)); return {"log_ratio_diff":[round(float(v),3) for v in d],"wald_chi2_df4":round(q,2),"p":float(sps.chi2.sf(q,4))}
out["shape_wald_test_classes(1-4,5-19,81-94,95-99 vs 20-80)"]={a+" vs "+b:wald(a,b) for a,b in pairs[:6]}
# dose-response of D&S window frequency (trend across 3 bands)
trend=[("D_5to10",0.075),("D_10to20",0.15),("D_ge20",0.25)]
sl=[]
for i in range(NB):
    yv=np.array([Hb[k][i] for k,_ in trend]); xv=np.array([v for _,v in trend]); sl.append(np.polyfit(xv,yv,1)[0])
out["DS_band_dose_response_slope_per_unit_freq"]={"slope":round(float(np.polyfit([v for _,v in trend],[H0[k] for k,_ in trend],1)[0]),3),"CI95":[round(float(np.percentile(sl,2.5)),2),round(float(np.percentile(sl,97.5)),2)]}
# ---- refit: checkpoint-3 model spectra vs each set's observed CSFS (multinomial log-likelihood on counts; bootstrap over pieces)
props=json.load(open("/workspace/ghost-dna/simulate/results/sim_props_final_e0_kmin1.json")); MN=list(props); Q={m:np.array(props[m]) for m in MN}
fam=lambda m:"ghost" if m.startswith("ghost") else ("structure" if m.startswith("struct") else "no-ghost")
def LLs(c99):
    n=c99.sum(); return {m:float((c99*np.log(Q[m])).sum()) for m in MN}
FIT={}
combos={"S_shared_any":["S_shared_any"],"W_DS_ge10":["W_DS_ge10"],"T_YRIonly_2":["T_YRIonly_2"],"R_rest":["R_rest"],
        "ALL_unmasked(S+W+T+R)":["S_shared_any","W_DS_ge10","T_YRIonly_2","R_rest"],"MASKED_S(W+T+R)":["W_DS_ge10","T_YRIonly_2","R_rest"],
        "MASKED_S_and_W(T+R)":["T_YRIonly_2","R_rest"],"MASKED_S_and_T(W+R)":["W_DS_ge10","R_rest"],"MASKED_S_W_T(R only)":["R_rest"]}
for nm,parts in combos.items():
    Xs=sum(X[p] for p in parts); tot=(Xs.sum(0)@P)[1:100]; bt=((W@Xs)@P)[:,1:100]
    ll=LLs(tot); best=max(ll,key=ll.get)
    bfam={f:max([ll[m] for m in MN if fam(m)==f]) for f in ["ghost","structure","no-ghost"]}
    d_g_s=bfam["ghost"]-bfam["structure"]; d_g_n=bfam["ghost"]-bfam["no-ghost"]
    bll=[LLs(b) for b in bt]
    bd_s=np.array([max(l[m] for m in MN if fam(m)=="ghost")-max(l[m] for m in MN if fam(m)=="structure") for l in bll])
    bd_n=np.array([max(l[m] for m in MN if fam(m)=="ghost")-max(l[m] for m in MN if fam(m)=="no-ghost") for l in bll])
    # scale: LL differences scale with the number of (weighted) sites; also report per 1,000 weighted sites
    n=tot.sum()
    hm=classes(np.r_[0,tot,0]); 
    FIT[nm]={"weighted_sites":round(float(n),0),"best_model":best,"best_ghost":max([m for m in MN if fam(m)=="ghost"],key=ll.get),
             "dLL_ghost_minus_structure":[round(d_g_s,1),[round(float(np.percentile(bd_s,2.5)),1),round(float(np.percentile(bd_s,97.5)),1)]],
             "dLL_ghost_minus_noghost":[round(d_g_n,1),[round(float(np.percentile(bd_n,2.5)),1),round(float(np.percentile(bd_n,97.5)),1)]],
             "frac_boot_ghost_best":round(float(((bd_s>0)&(bd_n>0)).mean()),3),
             "dLL_per_1000_sites_ghost_minus_structure":round(d_g_s/n*1000,3),"dLL_per_1000_sites_ghost_minus_noghost":round(d_g_n/n*1000,3),
             "observed_hi_over_mid":round(float(hm[0]),3),"model_hi_over_mid_best_ghost":round(float(classes(np.r_[0,Q[max([m for m in MN if fam(m)=='ghost'],key=ll.get)],0])[0]),3),
             "per_model_dLL_vs_best":{m:round(ll[m]-max(ll.values()),1) for m in MN}}
out["refit_checkpoint3_models"]=FIT
json.dump(out,open(C+"stage2_real_summary.json","w"),indent=1)
np.savez(C+"stage2_real_spectra.npz",**{k:SP[k] for k in NAMES},**{"boot_"+k:BS[k][:300] for k in NAMES})
with open(C+"stage2_sensitivity_table.csv","w",newline="") as fh:
    w=csv.writer(fh); w.writerow(["set","Mb_total","Mb_streamed","sites_per_mid_bin","hi(>80%/20-80%)","CI_lo","CI_hi","hi(>70%/20-70%)","hi(>90%/20-80%)","hi(>80%/30-70%)","lo(<20%/20-80%)","diff_vs_rest","diff_CI_lo","diff_CI_hi","diff_p"])
    for k in NAMES:
        o=out["sets"][k]; a=o["hi_gt0.8_mid0.2-0.8"]; dq=out["hi_excess_differences"].get(k+" - R_rest",{})
        w.writerow([k,o["Mb_total"],o["Mb_streamed"],o["sites_vindija_derived_per_mid_bin"],a["hi"],*a["CI95"],o["hi_gt0.7_mid0.2-0.7"]["hi"],o["hi_gt0.9_mid0.2-0.8"]["hi"],o["hi_gt0.8_mid0.3-0.7"]["hi"],a["lo"],dq.get("diff",""),*(dq.get("CI95",["",""])),dq.get("p_boot_two_sided","")])
print(json.dumps({k:{kk:vv for kk,vv in v.items()} for k,v in out["sets"].items()},indent=0)[:200])
for k in NAMES:
    o=out["sets"][k]; print("%-18s Mb %.1f/%.1f sites/midbin %.0f hi %s lo %.2f"%(k,o["Mb_total"],o["Mb_streamed"],o["sites_vindija_derived_per_mid_bin"],o["hi_gt0.8_mid0.2-0.8"]["hi"] ,o["hi_gt0.8_mid0.2-0.8"]["lo"]),o["hi_gt0.8_mid0.2-0.8"]["CI95"])
print(json.dumps(out["hi_excess_differences"],indent=0)); print(json.dumps(out["shape_wald_test_classes(1-4,5-19,81-94,95-99 vs 20-80)"],indent=0)); print(out["DS_band_dose_response_slope_per_unit_freq"])
for k,v in FIT.items(): print(k,{kk:vv for kk,vv in v.items() if kk!="per_model_dLL_vs_best"})
