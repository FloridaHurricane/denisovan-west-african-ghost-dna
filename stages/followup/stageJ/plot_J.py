# Stage J plot (UNTESTED-HYPOTHESIS WORK)
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
J="/workspace/ghost-dna/followup/stageJ/results/"; d=json.load(open(J+"stageJ_hmmix.json")); v=json.load(open(J+"stageJ_vindija_check.json"))
i2=json.load(open("/workspace/ghost-dna/followup/stageI/results/stageI2_private_split.json"))
def g(x,*ks):
    for k in ks:
        if isinstance(x,dict) and k in x: return x[k]
    return None
fig,ax=plt.subplots(2,2,figsize=(13,9))
a=ax[0,0]; labs=[];vals=[]
for t in ("NA","NA_LWK"):
    for p in ("YRI","GWD"):
        r=d["real"][t][p]; labs.append(t+"\n"+p); vals.append(100*g(r,"frac_per_hap_mean","frac_mean","frac"))
for m,s in d["sims"].items(): labs.append("sim\n"+m.split("_")[0]); vals.append(100*s["frac_called"])
a.bar(range(len(vals)),vals,color=["C0","C0","C1","C1"]+["grey"]*len(d["sims"])); a.set_xticks(range(len(vals))); a.set_xticklabels(labs,fontsize=8)
a.set_ylabel("% of callable genome per haplotype"); a.set_title("hmmix archaic-like calls: real (chr15/16/20/21) vs msprime sims")
a=ax[0,1]; sets=["TRACE_shared_all6_units","stageI_scan_all","stageI_private_q50","stageI_shared_q50"]; w=0.2
for j,(t,p) in enumerate([("NA","YRI"),("NA","GWD"),("NA_LWK","YRI"),("NA_LWK","GWD")]):
    en=d["real"][t][p]["sets"]; a.bar(np.arange(len(sets))+j*w,[en[s]["enrich_mean_haps"] for s in sets],w,label=t+" "+p)
a.axhline(1,color="k",lw=.8); a.set_xticks(np.arange(len(sets))+1.5*w); a.set_xticklabels(["TRACE\nshared_all6","stage I\nall","stage I\nAfrica-private","stage I\nshared"],fontsize=8)
a.set_ylabel("mean called haplotypes vs genome (x)"); a.legend(fontsize=7); a.set_title("Enrichment of hmmix calls in candidate windows")
a=ax[1,0]; ms=list(d["sims"]); x=np.arange(len(ms))
a.bar(x-0.2,[d["sims"][m]["precision_ghost"] for m in ms],0.4,label="precision vs true ghost tracts")
a.bar(x+0.2,[d["sims"][m]["recall_ghost"] for m in ms],0.4,label="recall")
a.set_xticks(x); a.set_xticklabels([m.split("_")[0] for m in ms]); a.set_ylim(0,1); a.legend(fontsize=8); a.set_title("Calibration: hmmix on simulated West Africans (NA outgroup)")
a=ax[1,1]; labs=[m.split("_")[0] for m in ms]
a.bar(np.arange(len(ms))-0.2,[100*d["sims"][m]["vindija_share_private_in_calls"] for m in ms],0.4,label="in calls")
a.bar(np.arange(len(ms))+0.2,[100*d["sims"][m]["vindija_share_private_outside"] for m in ms],0.4,label="outside calls")
a.bar([len(ms)-0.2],[100*v["share_called"]],0.4,color="C3",label="REAL in calls (chr20+21 part)")
a.bar([len(ms)+0.2],[100*v["share_control"]],0.4,color="C3",alpha=.4,label="REAL control (n=%d only)"%v["control"][1])
a.set_xticks(range(len(ms)+1)); a.set_xticklabels(labs+["real"]); a.set_ylabel("% private variants with Vindija-derived allele"); a.legend(fontsize=7)
a.set_title("Vindija-derived allele sharing")
fig.suptitle("Stage J - hmmix (Skov et al. 2018) on 1000 Genomes YRI+GWD. UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage",fontsize=10)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageJ_hmmix.png",dpi=110)
print("ok")
