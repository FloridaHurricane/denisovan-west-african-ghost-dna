import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
Q = "/workspace/ghost-dna/followup/stageQ/"; R = json.load(open(Q + "results/stageQ_robustness.json")); Y = R["yoruba_vindija"]; S = R["san_vindija_partial"]; A = Y["_arrays"]
fig, ax = plt.subplots(2, 2, figsize=(14, 10)); a = ax[0, 0]
ks = [0] + [int(k) for k in Y["drop_top"]]; v = [Y["A"]["v"]] + [d["A"] for d in Y["drop_top"].values()]; se = [Y["A"]["se"]] + [d["se"] for d in Y["drop_top"].values()]
a.errorbar(ks, v, yerr=1.96 * np.array(se), fmt="o-", color="#d62728", capsize=3, label="Yoruba (150 windows): Vindija A, 95% CI (1-Mb jackknife)")
ks2 = [0] + [int(k) for k in S["drop_top"]]; v2 = [S["A"]["v"]] + [d["A"] for d in S["drop_top"].values()]
a.plot(ks2, v2, "s--", color="#ff7f0e", alpha=.7, label="San+Mbuti, only 16 of 87 windows saved (illustrative)")
a.axhspan(0.13, 0.55, color="#1f77b4", alpha=.12, label="Yoruba Denisova A +0.34 [+0.13, +0.55] (aggregate)"); a.axhline(0.34, color="#1f77b4", lw=1)
a.axvline(Y["breakdown_k_to_den"], color="k", ls=":", lw=1); a.text(Y["breakdown_k_to_den"] + .3, 0.75, "%d windows must go\nbefore Vindija A = Denisova A" % Y["breakdown_k_to_den"], fontsize=8)
a.set_xlabel("top-contributing windows dropped"); a.set_ylabel("Vindija polarity A (Africa-private)"); a.set_title("(a) Dropping the top contributors", fontsize=10); a.legend(fontsize=7, loc="lower left")
a = ax[0, 1]; loo = np.array(A["loo"]); a.hist(loo * 1000, bins=40, color="#999"); a.set_xlabel("leave-one-out influence on Vindija A (x 1000; + = window pushes A up)"); a.set_ylabel("windows")
a.set_title("(b) Influence distribution: largest single window %.3f of A = %.2f" % (loo.max(), Y["A"]["v"]), fontsize=10)
a = ax[1, 0]; pc = Y["per_chrom"]; cs = list(pc); x = np.arange(len(cs))
a.bar(x, [pc[c]["A"] for c in cs], color=["#d62728" if pc[c]["n"] >= 5 else "#f4a6a6" for c in cs]); a.plot(x, [pc[c]["A_without"] for c in cs], "k_", ms=14, mew=2, label="A with that chromosome left out")
for i, c in enumerate(cs): a.text(i, -0.62, "n%d" % pc[c]["n"], ha="center", fontsize=7)
a.axhline(Y["A"]["v"], color="#d62728", lw=.8, ls="--"); a.axhline(0.34, color="#1f77b4", lw=.8); a.set_xticks(x); a.set_xticklabels(cs); a.set_ylim(-0.7, 1.1); a.set_xlabel("chromosome (pale = fewer than 5 windows)"); a.set_ylabel("Vindija A")
a.set_title("(c) Per chromosome: leave-one-chromosome-out range %+.2f to %+.2f" % tuple(Y["leave_chrom_out_range"]), fontsize=10); a.legend(fontsize=7)
a = ax[1, 1]; order = sorted(range(len(A["ch"])), key=lambda i: (int(A["ch"][i]), A["s0"][i])); c = np.array(A["contrib"])[order]; chs = [A["ch"][i] for i in order]
cols = ["#555" if int(ch) % 2 else "#aaa" for ch in chs]; a.bar(range(len(c)), c, color=cols, width=1)
top = {(t["ch"], t["s0"]) for t in Y["top10"]}
for j, i in enumerate(order):
    if (A["ch"][i], A["s0"][i]) in top: a.plot(j, c[j] + .4, "v", color="#d62728", ms=5)
a.set_xlabel("windows in genome order (shades = chromosomes); red = top 10 (none flagged)"); a.set_ylabel("contribution to A numerator")
a.set_title("(d) Where the signal sits: top 10 windows hold %d%% of the positive contribution" % round(100 * Y["positive_contrib_share_top"]["10"]), fontsize=10)
fig.suptitle("Stage Q - robustness of the Neanderthal side of the excess in Africa-private windows (UNTESTED HYPOTHESIS; Denisova per-window data not saved)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, .96])
fig.savefig("/workspace/ghost-dna/followup/plots/stageQ_robustness.png", dpi=100)
