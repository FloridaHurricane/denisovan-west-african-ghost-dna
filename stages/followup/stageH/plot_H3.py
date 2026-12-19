import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = "/workspace/ghost-dna/followup/"; D = json.load(open(H + "stageH/results/stageH3.json")); A = json.load(open(H + "stageH/results/stageH3_argsim.json"))
fig, ax = plt.subplots(1, 3, figsize=(18, 5.8))
a = ax[0]; nm = {"pi_over_div": "pi / chimp div.", "dmax_over_div": "d_max / chimp div."}
for gi, (k, lab) in enumerate(nm.items()):
    for j, t in enumerate(("low", "mid", "high")):
        d = D["strata"]["%s|S_minus_ctrl_log|%s" % (k, t)]; g = d["gap"]; lo, hi = d["ci"]
        a.errorbar(gi + (j - 1) * .22, g, yerr=[[g - lo], [hi - g]], fmt=["v", "o", "^"][j], color=["#999999", "#555555", "#000000"][j], capsize=3, label=t + " third (tract deeper than its controls)" if gi == 0 else None)
    r = D["S_vs_ctrl_depth"][k]; a.text(gi, 0.95, "shared / ctrl = %.2f\n(%.2f-%.2f)" % (r["ratio"], r["ci"][0], r["ci"][1]), ha="center", fontsize=8)
a.axhline(0, color="k", lw=.6); a.axhline(-0.24, color="orange", ls="--", label="all units -0.24"); a.set_xticks([0, 1]); a.set_xticklabels(list(nm.values())); a.set_ylim(-1.0, 1.15)
a.set_ylabel("gap (stage E statistic), 95% CI"); a.set_title("H3 real data: gap vs normalised tract depth\n(YRI d_max and pi / human-chimp divergence)"); a.legend(fontsize=7, loc="lower left")
keys = ["true", "sm25", "sm40", "sm60", "sm90"]; labs = ["true tree", "inferred\nspan25k", "inferred\nspan40k", "inferred\nspan60k", "inferred\nspan90k"]
for pi_, (mode, title) in enumerate((("arch_LIT", "Simulated gap WITH archaic filter (Vindija-derived, LIT)"), ("unf_E0", "Simulated gap WITHOUT archaic filter (all derived)"))):
    a = ax[1 + pi_]
    for mi, (m, c) in enumerate((("C_A830_f0.01", "#2c7bb6"), ("N_base", "#888888"))):
        for i, k in enumerate(keys):
            r = A[m][k]; g = r[mode]["gap"]; lo, hi = r[mode]["ci"]
            if lo is None: continue
            a.errorbar(i + (mi - .5) * .25, g, yerr=[[g - lo], [hi - g]], fmt="o", color=c, capsize=3, label=("all-human ghost C" if m[0] == "C" else "no ghost N_base") if i == 0 else None)
            if mi == 0: a.text(i, -1.55, "%.2g%%/%.2g%%" % (A["C_A830_f0.01"][k]["shared_frac_pct"], A["N_base"][k]["shared_frac_pct"]), ha="center", fontsize=7)
    obs = -0.24 if mode == "arch_LIT" else -0.05
    a.axhline(obs, color="orange", ls="--", label="observed %.2f" % obs); a.axhline(0, color="k", lw=.6); a.set_ylim(-1.7, 2.0)
    a.set_xticks(range(len(keys))); a.set_xticklabels(labs, fontsize=8); a.set_title(title + "\n(bottom: % genome shared, C / N_base; observed 0.86%)", fontsize=10); a.legend(fontsize=7, loc="upper right")
ax[1].set_ylabel("gap, 95% CI (bootstrap over 14 reps x 80 Mb)")
fig.suptitle("Stage H3 (UNTESTED HYPOTHESIS): tract depth in real data, and the inferred-ARG (tsinfer + tsdate) simulation test", fontsize=12)
plt.tight_layout(); plt.savefig(H + "plots/stageH3_depth_and_argsim.png", dpi=130); print("saved")
