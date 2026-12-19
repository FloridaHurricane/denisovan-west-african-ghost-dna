import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/ghost-dna/followup/stageD/"; S = json.load(open(D + "results/stageD_sim.json")); M = json.load(open(D + "results/stageD_mixture.json"))
models = ["A_T830_f0.01", "A_T830_f0.01_adm120", "B_Y625f0.005_A830f0.005", "Y_T625_f0.01", "N_base"]
lab = ["all-human\n(80 ka)", "all-human\n(120 ka)", "both", "W-Africa\nonly", "no ghost"]
vars_ = ["truth", "span", "span100kb", "span_rec70", "span_lowt"]; cols = ["k", "C0", "C1", "C2", "C3"]
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
a = ax[0]
for j, v in enumerate(vars_):
    for i, m in enumerate(models):
        r = S[m][v]["LIT"]["any"]
        if "diff_matched" not in r or not np.isfinite(r["diff_matched"]): continue
        lo, hi = r["diff_matched_ci"]
        a.errorbar(i + 0.12 * (j - 2), r["diff_matched"], yerr=[[r["diff_matched"] - lo], [hi - r["diff_matched"]]], fmt="o", color=cols[j], ms=4, capsize=2, label=v if i == 0 or (v == "span" and i == 0) else None)
a.axhspan(-0.37, -0.04, color="crimson", alpha=0.15); a.axhline(-0.21, color="crimson", label="observed -0.21 (95% CI)"); a.axhline(0, color="gray", ls=":")
a.set_xticks(range(len(models))); a.set_xticklabels(lab, fontsize=8); a.set_ylabel("excess: called shared minus matched controls")
a.set_title("TRACE-like calling (1%/0.6% error)"); h, l = a.get_legend_handles_labels(); a.legend(fontsize=7, loc="upper right")
a = ax[1]; st = ["any", "f2", "f5", "f10"]
for m, c in zip(models[:3], ["C0", "C1", "C2"]):
    a.plot(range(4), [S[m]["span"]["LIT"][s]["excess_in"] for s in st], "o-", color=c, label=m + " (span proxy)")
a.errorbar(range(4), [1.18, 1.24, 0.99, 0.72], yerr=[[1.18 - 1.03, 1.24 - 0.90, 0.99 - 0.60, 0.72 - 0.33], [1.35 - 1.18, 1.69 - 1.24, 1.70 - 0.99, 2.00 - 0.72]], fmt="D-", color="crimson", capsize=3, label="observed shared set S")
a.set_xticks(range(4)); a.set_xticklabels(["any", ">=2%", ">=5%", ">=10%"]); a.set_xlabel("called frequency threshold (sim: YRI; real: all six pops)")
a.set_ylabel("high-frequency excess inside called tracts"); a.set_title("Excess falls as threshold rises in sims too"); a.legend(fontsize=7)
a = ax[2]
for k, r in M.items():
    r = np.array(r); a.plot(r[:, 0], r[:, 1], label=k.replace("+", " + FP from "))
a.axhline(-0.21, color="crimson"); a.axhline(0, color="gray", ls=":"); a.set_xlabel("fraction of called shared bp that is NOT true all-human ghost"); a.set_ylabel("called shared minus controls")
a.set_title("How much non-ghost calling is needed to reach -0.21"); a.legend(fontsize=6)
fig.suptitle("Stage D rule-out (untested hypothesis; msprime simulations, 60 replicates x 80 Mb per model)", fontsize=10)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageD_ascertainment_ruleout.png", dpi=130)
for m in models:
    print(m, "E0 diff span/truth:", [round(S[m][v]["E0"]["any"].get("diff_matched", float("nan")), 2) for v in ("span", "truth", "span_rec70")])
