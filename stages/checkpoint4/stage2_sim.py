# Stage 2, simulations: ghost models with ghost-ancestry tracts tagged; mask tracts 'shared by all human populations' (TRACE-style) in the
# simulated Yoruba CSFS. Compare model predictions with the real data (shared tracts vs rest). UNTESTED-HYPOTHESIS WORK.
import numpy as np, glob, os, json, csv
C="/workspace/ghost-dna/checkpoint4/"
real=json.load(open(C+"stage2_real_summary.json")); RS=np.load(C+"stage2_real_spectra.npz")
x=np.arange(101)/100
def spec(T): kk=np.arange(1,100); return 0.5*T[kk,1]+T[kk,2]     # weights as in the real CSFS
def hi_lo(c):
    c=np.r_[0,c,0]; mid=(x>=.2)&(x<=.8)&(np.arange(101)>0)&(np.arange(101)<100)
    return c[(x>.8)&(np.arange(101)<100)].mean()/c[mid].mean(), c[(x<.2)&(np.arange(101)>0)].mean()/c[mid].mean()
rng=np.random.default_rng(5); NB=1000; res={}
obs={k:RS[k][1:100] for k in ["S_shared_any","R_rest","W_DS_ge10","T_YRIonly_2"]}
obs["ALL"]=obs["S_shared_any"]+obs["R_rest"]+obs["W_DS_ge10"]+obs["T_YRIonly_2"]
def ll(c,q): return float((c*np.log(q/q.sum())).sum())
for m in sorted(os.listdir(C+"simreps")):
    fs=sorted(glob.glob(C+"simreps/%s/rep*.npz"%m)); fs=[f for f in fs if ".tmp" not in f]
    if len(fs)<20: continue
    D=[np.load(f) for f in fs]; R=len(D)
    ALL=np.array([spec(d["all"]) for d in D]); out={"reps":R}
    gy=np.array([d["ghost_yri_frac"] for d in D]); out["ghost_ancestry_in_YRI_mean_pct"]=[round(100*float(v),2) for v in gy.mean(0)]
    for dn in ["any","freq"]:
        IN=np.array([spec(d["in_"+dn]) for d in D]); bp=np.array([float(d["bp_"+dn]) for d in D]); tot=np.array([float(d["bp_all"]) for d in D])
        OUT=ALL-IN
        o={"masked_pct_of_genome":round(100*float(bp.sum()/tot.sum()),3),"masked_Mb_total":round(float(bp.sum())/1e6,1)}
        h_all=hi_lo(ALL.sum(0)); h_in=hi_lo(IN.sum(0)); h_out=hi_lo(OUT.sum(0))
        bs=[]
        for _ in range(NB):
            i=rng.integers(0,R,R); bs.append((hi_lo(ALL[i].sum(0))[0],hi_lo(IN[i].sum(0))[0],hi_lo(OUT[i].sum(0))[0]))
        bs=np.array(bs); dd=bs[:,1]-bs[:,2]
        o.update({"hi_all":round(h_all[0],3),"hi_all_CI":[round(float(np.percentile(bs[:,0],2.5)),3),round(float(np.percentile(bs[:,0],97.5)),3)],
                  "hi_inside_shared":round(h_in[0],3),"hi_inside_CI":[round(float(np.percentile(bs[:,1],2.5)),3),round(float(np.percentile(bs[:,1],97.5)),3)],
                  "hi_outside_shared":round(h_out[0],3),"inside_minus_outside":round(h_in[0]-h_out[0],3),"inside_minus_outside_CI":[round(float(np.percentile(dd,2.5)),3),round(float(np.percentile(dd,97.5)),3)],
                  "lo_all":round(h_all[1],3),"lo_inside":round(h_in[1],3),"lo_outside":round(h_out[1],3),
                  "inside_sites_weighted":round(float(IN.sum()),0)})
        if IN.sum()>0 and o["masked_pct_of_genome"]>0.01:
            o["LL_real_S_under_inside"]=round(ll(obs["S_shared_any"],IN.sum(0)),1); o["LL_real_S_under_outside"]=round(ll(obs["S_shared_any"],OUT.sum(0)),1)
            # dilution: predicted (inside-mix minus outside) contrast if only a fraction pi (by bp) of the real 'shared' set were true shared-ghost tracts
            dens_in=IN.sum(0)/bp.sum(); dens_out=OUT.sum(0)/(tot.sum()-bp.sum()); ho=hi_lo(dens_out)[0]
            o["dilution_predicted_contrast"]={str(p):round(float(hi_lo(p*dens_in+(1-p)*dens_out)[0]-ho),3) for p in (0.1,0.25,0.5,1.0)}
        o["LL_real_R_under_outside"]=round(ll(obs["R_rest"],OUT.sum(0)),1)
        out[dn]=o
    out["LL_real_ALL_under_all"]=round(ll(obs["ALL"],ALL.sum(0)),1); out["LL_real_R_under_all"]=round(ll(obs["R_rest"],ALL.sum(0)),1)
    res[m]=out
best=max(v["LL_real_ALL_under_all"] for v in res.values())
for v in res.values(): v["dLL_real_ALL_vs_best_sim_model"]=round(v["LL_real_ALL_under_all"]-best,1)
json.dump(res,open(C+"stage2_sim_summary.json","w"),indent=1)
ob=real["hi_excess_differences"]["S_shared_any - R_rest"]
print("OBSERVED: hi S %.3f  R %.3f  all %.3f  S-R %s"%(real["sets"]["S_shared_any"]["hi_gt0.8_mid0.2-0.8"]["hi"],real["sets"]["R_rest"]["hi_gt0.8_mid0.2-0.8"]["hi"],1.43,ob))
for m,v in res.items():
    a=v["any"]; f=v["freq"]
    print("%-26s n=%d ghostYRI%%=%s masked(any)=%.2f%% hi all %.2f [%.2f,%.2f] | any: in %.2f out %.2f in-out %.2f [%.2f,%.2f] | freq: masked %.2f%% in-out %.2f [%.2f,%.2f] | contrast@pi=.1/.25/.5 %s | dLL_ALL %.0f"%(m,v["reps"],v["ghost_ancestry_in_YRI_mean_pct"],a["masked_pct_of_genome"],a["hi_all"],*a["hi_all_CI"],a["hi_inside_shared"],a["hi_outside_shared"],a["inside_minus_outside"],*a["inside_minus_outside_CI"],f["masked_pct_of_genome"],f["inside_minus_outside"],*f["inside_minus_outside_CI"],tuple(f.get("dilution_predicted_contrast",{}).get(k) for k in ("0.1","0.25","0.5")),v["dLL_real_ALL_vs_best_sim_model"]))
