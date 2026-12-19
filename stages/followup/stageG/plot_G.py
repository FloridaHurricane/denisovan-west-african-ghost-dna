import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
G = "/workspace/ghost-dna/followup/"; J = json.load(open(G + "stageG/results/stageG_san_mbuti.json")); P = J["per_pop"]
pops = ["YRI", "Yoruba", "Mandenka", "Biaka", "Mbuti", "San"]; hap = J["qc"]["haplotypes"]
fig, ax = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw={"width_ratios": [2.2, 1]})
a = ax[0]
for j, (m, c) in enumerate(((12, "#2c7bb6"), (24, "#d7191c"))):
    for i, p in enumerate(pops):
        k = "%s_m%d" % (p, m)
        if k not in P: continue
        g = P[k]["gap"]; lo, hi = P[k]["ci"]; a.errorbar(i + (j - .5) * .25, g, yerr=[[g - lo], [hi - g]], fmt="o", color=c, capsize=4, label=("projected to %d haplotypes" % m) if i == 0 else None)
a.axhline(0, color="k", lw=.6); a.set_xticks(range(len(pops))); a.set_xticklabels(["%s\n(%d hap)" % (p, hap[p]) for p in pops])
a.set_ylabel("gap = excess(TRACE shared tracts) - excess(matched controls)"); a.legend(fontsize=8, loc="lower left")
a.set_title("Same 514 TRACE shared units, same controls, same Vindija-derived sites\n(gnomAD HGDP+1KG phased v2; 95% CI, paired bootstrap over units)")
a = ax[1]
s1 = J["sanity_stageE_YRI1KG_proj100"]; s2 = J["YRI_v2_proj100"]
for i, (nm, d) in enumerate((("stage E 1KG YRI\n(new matching)", s1), ("gnomAD v2 YRI", s2))):
    a.errorbar(i, d["gap"], yerr=[[d["gap"] - d["ci"][0]], [d["ci"][1] - d["gap"]]], fmt="s", color="k", capsize=4)
a.axhspan(-0.40, -0.05, color="orange", alpha=.25); a.axhline(-0.24, color="orange", label="stage E: -0.24 (-0.40, -0.05)")
a.axhline(0, color="k", lw=.6); a.set_xticks([0, 1]); a.set_xticklabels(["stage E 1KG YRI\n(new matching)", "gnomAD v2 YRI"]); a.set_xlim(-.6, 1.6); a.legend(fontsize=8)
a.set_title("Sanity check at 100 haplotypes")
fig.suptitle("Stage G (UNTESTED HYPOTHESIS): is the shared-tract depletion YRI-specific?", fontsize=12); plt.tight_layout(); plt.savefig(G + "plots/stageG_san_mbuti.png", dpi=130); print("saved")
