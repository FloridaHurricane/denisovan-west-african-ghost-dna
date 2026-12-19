import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = "/workspace/ghost-dna/followup/"; A = json.load(open(H + "stageH/results/stageH1.json")); B2 = json.load(open(H + "stageH/results/stageH2.json"))
fig, ax = plt.subplots(1, 3, figsize=(17, 5.6))
a = ax[0]; bands = list(A["a_conditional_SFS_share_ratio"])
for j, (k, c, lab) in enumerate((("a_conditional_SFS_share_ratio", "#d7191c", "Vindija-derived (conditional, YRI)"), ("b_unconditional_SFS_share_ratio", "#2c7bb6", "all derived (unconditional, 1KG AFR)"))):
    for i, b in enumerate(bands):
        d = A[k][b]; v = d["S_over_ctrl"]; lo, hi = d["ci"]; a.errorbar(i + (j - .5) * .25, v, yerr=[[v - lo], [hi - v]], fmt="o", color=c, capsize=3, label=lab if i == 0 else None)
a.axhline(1, color="k", lw=.6); a.set_xticks(range(len(bands))); a.set_xticklabels(bands); a.set_xlabel("derived-allele frequency band"); a.set_ylabel("share of SNPs in band: shared tracts / matched controls")
a.set_title("H1a/b: high-frequency deficit pairs with a\nmid-frequency excess, mostly in Vindija-derived sites"); a.legend(fontsize=8)
a = ax[1]; S = A["c_strata"]; groups = [("AFR_pi_per_kb", "heterozygosity (pi)"), ("SNP_density_per_kb", "SNP density"), ("singleton_fraction", "singleton fraction"), ("dist_centromere_Mb", "distance to centromere")]
for gi, (k, lab) in enumerate(groups):
    for j, t in enumerate(("low", "mid", "high")):
        d = S["%s_%s" % (k, t)]; g = d["gap"]; lo, hi = d["ci"]; a.errorbar(gi + (j - 1) * .22, g, yerr=[[g - lo], [hi - g]], fmt=["v", "o", "^"][j], color=["#999999", "#555555", "#000000"][j], capsize=2, label=t + " third" if gi == 0 else None)
a.axhline(0, color="k", lw=.6); a.axhline(-0.24, color="orange", ls="--", label="all units -0.24"); a.set_xticks(range(len(groups))); a.set_xticklabels([g[1] for g in groups], fontsize=8)
a.set_ylabel("gap (stage E statistic)"); a.set_title("H1c: the gap lives in high-diversity tracts\n(low-pi third +0.71; high-pi third -0.44)"); a.legend(fontsize=7)
a = ax[2]; T = B2["tiers"]; names = {"E_like_base4": "stage E-like\n(4 covariates)", "H2_new_only": "recomb, B, access,\nGC, CpG, Vindija cov.", "H2_full": "all 9", "H2_full_plus_pi": "all 9 + pi\n(sensitivity)"}
for i, (k, v) in enumerate(T.items()):
    g = v["gap"]; lo, hi = v["ci"]; a.errorbar(i, g, yerr=[[g - lo], [hi - g]], fmt="s", color="#1a9641" if "pi" not in k else "#a6611a", capsize=4)
a.axhline(0, color="k", lw=.6); a.set_xticks(range(len(T))); a.set_xticklabels([names[k] for k in T], fontsize=8); a.set_ylabel("gap, 95% CI")
a.set_title("H2: gap survives rematching on recombination,\nB, accessibility, GC/CpG, Vindija coverage")
fig.suptitle("Stage H (UNTESTED HYPOTHESIS): artifact checks of the negative shared-tract gap (TRACE shared_all6 vs matched controls)", fontsize=12)
plt.tight_layout(); plt.savefig(H + "plots/stageH_artifact_checks.png", dpi=130); print("saved")
