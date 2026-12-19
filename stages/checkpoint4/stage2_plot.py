import numpy as np, json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C="/workspace/ghost-dna/checkpoint4/"
R=json.load(open(C+"stage2_real_summary.json")); Sm=json.load(open(C+"stage2_sim_summary.json")); SP=np.load(C+"stage2_real_spectra.npz")
fig=plt.figure(figsize=(16,10.5)); gs=fig.add_gridspec(2,3,width_ratios=[1.25,1,1.1])
ax=fig.add_subplot(gs[0,0]); cols={"S_shared_any":"goldenrod","W_DS_ge10":"teal","T_YRIonly_2":"slateblue","R_rest":"k"}
lab={"S_shared_any":"TRACE shared by all humans (24.8 Mb)","W_DS_ge10":"D&S West-African windows >=10% (44.4 Mb)","T_YRIonly_2":"TRACE Yoruba-only (55.1 Mb)","R_rest":"Rest of genome (45.8 Mb streamed)"}
xk=np.arange(1,100)
for k,c in cols.items():
    y=SP[k]; mid=y[20:81].mean(); sm=y/mid
    ax.plot(xk,sm[1:100],color=c,lw=1.3,label=lab[k])
    b=SP["boot_"+k]; bm=b/b[:,20:81].mean(1)[:,None]; ax.fill_between(xk,np.percentile(bm[:,1:100],2.5,0),np.percentile(bm[:,1:100],97.5,0),color=c,alpha=.13)
ax.axhline(1,color="gray",ls=":"); ax.set_ylim(0,5.5); ax.set_xlabel("derived allele count in Yoruba (of 100 chromosomes)"); ax.set_ylabel("count / mean of 20-80% bins")
ax.set_title("A. Vindija-conditioned CSFS by segment set",fontsize=10); ax.legend(fontsize=7.5)
ax=fig.add_subplot(gs[0,1])
order=[("R_rest","Rest of genome"),("T_YRIonly_2","TRACE Yoruba-only >=2%"),("T_YRIonly_5","TRACE Yoruba-only >=5%"),("T_YRIonly_10","TRACE Yoruba-only >=10%"),("W_DS_ge10","D&S >=10%"),("D_ge5","D&S >=5% (partly streamed)"),("D_5to10","D&S 5-10% band"),("D_10to20","D&S 10-20% band"),("D_ge20","D&S >=20%"),("S_shared_any","TRACE shared (any hap)"),("S_shared_2pct","TRACE shared >=2%"),("S_shared_5pct","TRACE shared >=5%")]
cl={"R_rest":"k","T":"slateblue","W":"teal","D":"teal","S":"goldenrod"}
for i,(k,l) in enumerate(order[::-1]):
    o=R["sets"][k]["hi_gt0.8_mid0.2-0.8"]; c=cl.get(k[0],"gray")
    ax.errorbar(o["hi"],i,xerr=[[o["hi"]-o["CI95"][0]],[o["CI95"][1]-o["hi"]]],fmt="o",color=c,capsize=3)
ax.set_yticks(range(len(order))); ax.set_yticklabels([l for k,l in order[::-1]],fontsize=8); ax.axvline(R["sets"]["R_rest"]["hi_gt0.8_mid0.2-0.8"]["hi"],color="k",ls="--",lw=.8); ax.axvline(1,color="gray",ls=":")
ax.set_xlabel("Yoruba high-frequency excess (>80% / 20-80%), 95% CI"); ax.set_title("B. Threshold sensitivity (dashed = rest of genome)",fontsize=10)
ax=fig.add_subplot(gs[0,2])
names=[("S_shared_any","TRACE\nshared"),("W_DS_ge10","D&S\nW.Afr"),("T_YRIonly_2","TRACE\nYRI-only"),("R_rest","rest"),("MASKED_S(W+T+R)","all minus\nshared"),("ALL_unmasked(S+W+T+R)","all\nstreamed")]
F=R["refit_checkpoint3_models"]; w=0.38
for j,(key,lbl) in enumerate(names):
    f=F[key]; a=f["dLL_per_1000_sites_ghost_minus_structure"]; b=f["dLL_per_1000_sites_ghost_minus_noghost"]; n=f["weighted_sites"]/1000
    ax.bar(j-w/2,a,w,color="tab:red",yerr=[[a-f["dLL_ghost_minus_structure"][1][0]/n],[f["dLL_ghost_minus_structure"][1][1]/n-a]],capsize=2,label="ghost - deep structure" if j==0 else None)
    ax.bar(j+w/2,b,w,color="tab:blue",yerr=[[b-f["dLL_ghost_minus_noghost"][1][0]/n],[f["dLL_ghost_minus_noghost"][1][1]/n-b]],capsize=2,label="ghost - no ghost" if j==0 else None)
ax.axhline(0,color="k",lw=.8); ax.set_xticks(range(len(names))); ax.set_xticklabels([l for k,l in names],fontsize=8)
ax.set_ylabel("log-likelihood gain per 1,000 weighted sites\n(best ghost model minus best of other family; 95% bootstrap CI)",fontsize=8); ax.legend(fontsize=8)
ax.set_title("C. Refit of checkpoint-3 models to each set",fontsize=10)
ax=fig.add_subplot(gs[1,0:2])
ms=[m for m in Sm if m!="N_base" and not m.startswith("Y_")]; ms=sorted(ms)
for i,m in enumerate(ms):
    for dn,off,c in (("any",-0.2,"tab:orange"),("freq",0.2,"tab:green")):
        o=Sm[m][dn]; d=o["inside_minus_outside"]; ci=o["inside_minus_outside_CI"]
        ax.bar(i+off,d,0.38,color=c,yerr=[[d-ci[0]],[ci[1]-d]],capsize=3,label=("tracts with ghost in >=1 hap of YRI, CEU, CHB" if dn=="any" else "tracts with ghost in >=5% YRI, >=10% CEU/CHB haps") if i==0 else None)
ob=R["hi_excess_differences"]["S_shared_any - R_rest"]
ax.axhspan(ob["CI95"][0],ob["CI95"][1],color="goldenrod",alpha=.35,label="OBSERVED real TRACE-shared minus rest (95% CI)"); ax.axhline(ob["diff"],color="goldenrod",lw=2); ax.axhline(0,color="k",lw=.8)
ax.set_xticks(range(len(ms))); ax.set_xticklabels([m.replace("_","\n",1) for m in ms],fontsize=7.5)
ax.set_ylim(-1,2.3); ax.set_ylabel("high-frequency excess: shared tracts minus rest"); ax.legend(fontsize=7.5,loc="upper left")
ax.set_title("D. All-human ghost models (simulated, tagged tracts) predict MORE excess inside shared tracts; the data show LESS",fontsize=10)
ax=fig.add_subplot(gs[1,2]); ax.axis("off")
import textwrap
dT=R["hi_excess_differences"]["T_YRIonly_2 - R_rest"]["diff"]; dW=R["hi_excess_differences"]["W_DS_ge10 - R_rest"]["diff"]
paras=["VERDICT (untested hypothesis): no detectable difference (inconclusive).",
 "The Yoruba high-frequency excess is spread across the genome. It is NOT concentrated in TRACE's all-human ghost tracts: it is LOWER there (shared minus rest = %.2f, 95%% CI %.2f to %.2f), while simulated all-human-ghost models predict +0.8 to +1.8 (panel D)."%(ob["diff"],ob["CI95"][0],ob["CI95"][1]),
 "TRACE Yoruba-only tracts and D&S windows look like the rest (differences %.2f and %.2f), so a separate West-Africa-only group is neither supported nor excluded."%(dT,dW),
 "Caveat: D&S windows are chosen from the same genotypes, so their shape is circular (bands in panel B). Only ~200 informative sites per middle bin per set: CIs are about +-0.15."]
txt="\n\n".join(textwrap.fill(p,52) for p in paras)
ax.text(0,1,txt,va="top",fontsize=8.8)
fig.suptitle("Checkpoint 4, stage 2 (UNTESTED HYPOTHESIS): is the Yoruba ghost-like CSFS excess in TRACE's shared ghost tracts, or elsewhere?",fontsize=11.5)
fig.tight_layout(); fig.savefig(C+"stage2_final_plot.png",dpi=125); print("saved")
