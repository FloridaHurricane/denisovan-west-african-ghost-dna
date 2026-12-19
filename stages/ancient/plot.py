import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
A="/workspace/ghost-dna/ancient/"; R=json.load(open(A+"results.json"))
names={"S":"TRACE all-human\nghost tracts","W":"D&S West-African\narchaic windows","T":"TRACE Yoruba-only\ntracts","R":"Random rest\nof genome"}
fig,ax=plt.subplots(1,2,figsize=(13,5.2)); cols=["#c0392b","#2c7fb8"]
for k,(sname,out) in enumerate(R["samples"].items()):
    o=out["afr_specific"]; lab=sname.split(" (")[0]
    for j,s in enumerate("SWTR"):
        x=j+(k-0.5)*0.3
        v=o[s]["obs_over_AFRfreq"]; lo,hi=o[s]["obs_over_AFRfreq_CI"]
        ax[0].errorbar(x,v,yerr=[[v-lo],[hi-v]],fmt="o",color=cols[k],capsize=4,label=lab if j==0 else None)
        if s!="R":
            v=o[s]["ratio_vs_matched_rest"]; lo,hi=o[s]["ratio_CI"]
            ax[1].errorbar(x,v,yerr=[[v-lo],[hi-v]],fmt="o",color=cols[k],capsize=4,label=lab if j==0 else None)
ax[0].axhline(1,ls="--",c="gray"); ax[0].set_xticks(range(4)); ax[0].set_xticklabels([names[s] for s in "SWTR"],fontsize=8)
ax[0].set_ylabel("ancient genome's carry rate / 1000G African frequency"); ax[0].set_title("Africa-specific derived alleles (transversions)\n1 = carried as often as in modern West-African-heavy 1000G Africans",fontsize=9)
ax[1].axhline(1,ls="--",c="gray"); ax[1].set_xticks(range(3)); ax[1].set_xticklabels([names[s] for s in "SWT"],fontsize=8)
ax[1].set_ylabel("carry rate vs frequency-matched random rest"); ax[1].set_title("Is each tract set depleted in the ancient genome?\n<1 = markers missing (would suggest a later, West-Africa-only arrival)",fontsize=9)
for a in ax: a.legend(fontsize=8)
fig.suptitle("UNTESTED HYPOTHESIS 2 - ancient-DNA check: Ballito Bay A (~2,000 yr) and an Iron Age farmer. 95% CIs: 2,000 block bootstraps (5 Mb)",fontsize=10)
fig.tight_layout(); fig.savefig(A+"ancient_markers_plot.png",dpi=130)
